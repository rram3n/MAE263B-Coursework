%% trajectory_compare_6D_fixed.m
% Compare TASK-space vs JOINT-space LSPB trajectories for a SCARA-like robot,
% including ORIENTATION (RPY) in via points.
%
% Key features:
% - Via points are 6xM: [x; y; z; roll; pitch; yaw]
% - TASK-space: LSPB parameterization per segment; pose interpolated along segment
% - JOINT-space: IK at via points (using desired yaw), then LSPB in joint coordinates
% - Special requirement: rotate +90 deg (yaw) ABOVE corner 2 (at zUp) before descending
% - Plots: position and orientation vs time for both trajectories
% - Animation: uses animateRigidBodyTree (updated to draw end-effector axes)

clear; clc; close all;

%% ===================== 1) Robot / params =====================
robot    = buildRH3FRH5515();
toolName = "tool";

% ---- Joint lock (optional) ----
lock.enable = true;
lock.idx    = 2;
lock.value  = deg2rad(90);

% Trajectory resolution
dt   = 0.007;     % [s]
minN = 30;

% Translational limits (used for segment timing)
vmax = 0.7;       % [m/s]
amax = 1.0;       % [m/s^2]

% Rotational limits (used when position is constant, i.e., rotate-in-place)
wmax = deg2rad(90);   % [rad/s]
awmax = deg2rad(360); % [rad/s^2]

% Heights
zUp   = 0.246;   % [m]
zDown = 0.002;   % [m]

% Default tool position
pDefault = [0.325; 0.255; 0.246];

% World points (z=0 only for drawing)
pF0   = [0.325,  0.225, 0];   % feeder
pPCB0 = [0.325, -0.225, 0];   % PCB center
pC1_0 = [0.370, -0.180, 0];   % corner 1
pC2_0 = [0.370, -0.270, 0];   % corner 2
pC3_0 = [0.280, -0.180, 0];   % corner 3
pC4_0 = [0.280, -0.270, 0];   % corner 4

sizes.pcb  = 0.10;
sizes.chip = 0.01;
sizes.feed = 0.01;

corners = [pC1_0; pC2_0; pC3_0; pC4_0];

%% ===================== 2) Build 6D via points (include orientation) =====================
% Orientation convention here: RPY = [roll; pitch; yaw], radians.
rpy0  = [0; 0; 0];
rpy90 = [0; 0; pi/2];

pack = @(p,rpy) [p(:); rpy(:)];

pFeeder     = [pF0(1);  pF0(2);  zDown];
pFeeder_up  = [pF0(1);  pF0(2);  zUp];

pC1_up      = [pC1_0(1); pC1_0(2); zUp];
pC1_dn      = [pC1_0(1); pC1_0(2); zDown];

pC2_up      = [pC2_0(1); pC2_0(2); zUp];
pC2_dn      = [pC2_0(1); pC2_0(2); zDown];

% --- Build segments as 6D waypoints ---
traj1 = [ pack(pDefault,   rpy0),  pack(pFeeder,    rpy0) ];

traj2 = [ pack(pFeeder_up, rpy0),  pack(pC1_up,     rpy0), pack(pC1_dn, rpy0) ];

traj3 = [ pack(pC1_up,     rpy0),  pack(pFeeder_up, rpy0), pack(pFeeder, rpy0) ];

% Requirement: rotate +90deg (yaw) ABOVE corner 2, before descending.
% feeder_up -> C2_up (yaw 0) -> rotate-in-place to yaw +90 at C2_up -> descend to C2_dn (yaw +90)
traj4 = [ pack(pFeeder_up, rpy0),  pack(pC2_up, rpy0), pack(pC2_up, rpy90), pack(pC2_dn, rpy90) ];

traj5 = [ pack(pC2_up,     rpy90), pack(pDefault, rpy0) ];

viaPts6 = [traj1, traj2, traj3, traj4, traj5];  % 6xM

%% ===================== 3) TASK-space pose trajectory (6D) =====================
[pose_task, t_task] = lspbPoseTrajectory6D(viaPts6, dt, vmax, amax, wmax, awmax, minN);

pos_task = pose_task(1:3,:);   % 3xN
rpy_task = pose_task(4:6,:);   % 3xN

%% ===================== 4) IK along TASK-space (uses desired yaw) =====================
% SCARA geometric params (match your buildRH3FRH5515 / notes)
a1 = 0.325;
a2 = 0.225;
z0 = 0.416;

elbow      = +1;
sgn_theta1 = -1;

q_task = zeros(4, size(pose_task,2));
for k = 1:size(pose_task,2)
    x = pose_task(1,k); y = pose_task(2,k); z = pose_task(3,k);
    psi_des = pose_task(6,k); % yaw
    [qk, ok] = ik_scara_analytic(x,y,z,psi_des,a1,a2,z0,elbow,sgn_theta1);
    if ~ok
        if k>1, qk = q_task(:,k-1); else, qk = [0;0;0;z0-z]; end
    end
    if lock.enable, qk(lock.idx) = lock.value; end
    q_task(:,k) = qk;
end

%% ===================== 5) JOINT-space trajectory (via points -> IK -> LSPB) =====================
M = size(viaPts6,2);
qVia = zeros(4, M);

for m = 1:M
    x = viaPts6(1,m); y = viaPts6(2,m); z = viaPts6(3,m);
    psi_des = viaPts6(6,m);
    [q, ok] = ik_scara_analytic(x,y,z,psi_des,a1,a2,z0,elbow,sgn_theta1);
    if ~ok
        error('Via point %d unreachable in IK.', m);
    end
    if lock.enable, q(lock.idx) = lock.value; end
    qVia(:,m) = q;
end

qdMax  = [1.5; 0.0; 1.5; 0.3];   % joint2 locked -> 0 limits
qddMax = [4.0; 0.0; 2.0; 1.0];

[q_joint, t_joint] = lspbJointSpaceTrajectory(qVia, dt, qdMax, qddMax, minN);

% FK to get end-effector pose for the JOINT-space trajectory
[pos_joint, yaw_joint] = fkToolPosYaw(robot, q_joint, toolName);
rpy_joint = [zeros(1,numel(t_joint)); zeros(1,numel(t_joint)); yaw_joint]; % SCARA roll/pitch ~ 0

%% ===================== 6) Plot: position + orientation vs time (both trajectories) =====================
% For TASK-space, use desired pose (pos_task + yaw from rpy_task)
yaw_task = rpy_task(3,:);

figure('Color','w');
tiledlayout(4,1,'Padding','compact','TileSpacing','compact');
sgtitle('End-effector position and yaw vs time (Task-space vs Joint-space)');

% X
nexttile; grid on; hold on;
plot(t_task,  pos_task(1,:),  'LineWidth', 1.4);
plot(t_joint, pos_joint(1,:), '--', 'LineWidth', 1.4);
ylabel('x [m]'); legend({'Task-space','Joint-space'}, 'Location','best');

% Y
nexttile; grid on; hold on;
plot(t_task,  pos_task(2,:),  'LineWidth', 1.4);
plot(t_joint, pos_joint(2,:), '--', 'LineWidth', 1.4);
ylabel('y [m]');

% Z
nexttile; grid on; hold on;
plot(t_task,  pos_task(3,:),  'LineWidth', 1.4);
plot(t_joint, pos_joint(3,:), '--', 'LineWidth', 1.4);
ylabel('z [m]');

% Yaw
nexttile; grid on; hold on;
plot(t_task,  rad2deg(unwrap(yaw_task)),  'LineWidth', 1.4);
plot(t_joint, rad2deg(unwrap(yaw_joint)), '--', 'LineWidth', 1.4);
ylabel('\psi [deg]'); xlabel('t [s]');

%% ===================== 7) Path comparison (3D) =====================
figure('Color','w'); hold on; grid on; axis equal;
xlabel('x [m]'); ylabel('y [m]'); zlabel('z [m]');
title('3D path comparison: task-space vs joint-space');
plot3(pos_task(1,:),  pos_task(2,:),  pos_task(3,:),  'LineWidth', 2);
plot3(pos_joint(1,:), pos_joint(2,:), pos_joint(3,:), '--', 'LineWidth', 2);
legend({'Task-space','Joint-space'}, 'Location','best');
view(40,30);

%% ===================== 8) Animate (choose one) =====================
axisLim = [-0.1 0.6  -0.6 0.6  0.0 0.55];
speed   = 10;
movie   = 0;
filename = "traj_6D";

% Task-space animation (shows EE axes)
% animateRigidBodyTree_updated(robot, q_task, toolName, pos_task, ...
%     pF0, pPCB0, corners, sizes, axisLim, speed, movie, filename);

% Joint-space animation
animateRigidBodyTree_updated(robot, q_joint, toolName, pos_joint, ...
    pF0, pPCB0, corners, sizes, axisLim, speed, movie, filename);

disp("done");

%% ===================== Local functions =====================

function [pose, t] = lspbPoseTrajectory6D(viaPts6, dt, vmax, amax, wmax, awmax, minN)
% lspbPoseTrajectory6D
% Generates a 6D pose trajectory through 6xM waypoints using an LSPB law per segment.
% - If the segment has translation, timing is based on translation (vmax, amax).
% - If translation is ~0 (rotate-in-place), timing is based on yaw/angle magnitude (wmax, awmax).
%
% Orientation interpolation: linear in RPY with wrap handling on yaw.

M = size(viaPts6,2);
if M < 2, error('viaPts6 must have at least 2 columns.'); end

pose = [];
t    = [];
t0   = 0;

for s = 1:(M-1)
    p0  = viaPts6(1:3,s);   p1  = viaPts6(1:3,s+1);
    rpy0 = viaPts6(4:6,s);  rpy1 = viaPts6(4:6,s+1);

    dp = p1 - p0;
    L  = norm(dp);

    % Wrap yaw difference to shortest path
    rpy1w = rpy1;
    rpy1w(3) = rpy0(3) + wrapToPi(rpy1(3) - rpy0(3));
    drpy = rpy1w - rpy0;

    % Decide segment timing source
    if L > 1e-9
        % translation-driven timing
        [sdisp, tvec] = lspbScalarProfile(L, dt, vmax, amax, minN);
        u = sdisp / L; % 0..1
        seg_p = p0 + dp .* u;
    else
        % rotate-in-place timing: use yaw magnitude as metric (conservative)
        A = abs(drpy(3));
        if A < 1e-12
            continue;
        end
        [sdisp, tvec] = lspbScalarProfile(A, dt, wmax, awmax, minN);
        u = sdisp / A;
        seg_p = repmat(p0, 1, numel(u));
    end

    % Interpolate RPY (roll/pitch/yaw) with the same u
    seg_rpy = rpy0 + drpy .* u;

    seg_pose = [seg_p; seg_rpy];

    if isempty(pose)
        pose = seg_pose;
        t    = t0 + tvec;
    else
        pose = [pose, seg_pose(:,2:end)];
        t    = [t,    t0 + tvec(2:end)];
    end
    t0 = t(end);
end
end

function [sdisp, tvec] = lspbScalarProfile(D, dt, vmax, amax, minN)
% LSPB profile from 0 to D with limits vmax/amax.
% Returns displacement s(t) and time vector tvec.

D = abs(D);
vmax = max(abs(vmax), 1e-9);
amax = max(abs(amax), 1e-9);

Lmin = vmax^2 / amax;

if D >= Lmin
    tb = vmax / amax;
    tc = (D - Lmin) / vmax;
    T  = 2*tb + tc;
    vpk = vmax;
else
    tb = sqrt(D / amax);
    tc = 0;
    T  = 2*tb;
    vpk = amax * tb;
end

N = max(minN, round(T/dt) + 1);
tvec = linspace(0, T, N);

sdisp = zeros(1, N);
for k = 1:N
    t = tvec(k);
    if t <= tb
        sdisp(k) = 0.5*amax*t^2;
    elseif t <= tb + tc
        sdisp(k) = 0.5*amax*tb^2 + vpk*(t - tb);
    else
        td = T - t;
        sdisp(k) = D - 0.5*amax*td^2;
    end
end

sdisp = max(0, min(D, sdisp));
end

function [qTraj, t] = lspbJointSpaceTrajectory(qVia, dt, qdMax, qddMax, minSamplesPerSeg)
% Joint-space LSPB interpolation through joint via points (nJ x M)

[nJ, M] = size(qVia);
if M < 2, error('qVia must have at least 2 via points.'); end
if numel(qdMax) ~= nJ || numel(qddMax) ~= nJ
    error('qdMax and qddMax must be nJx1 vectors.');
end

qTraj = [];
t     = [];
t0    = 0;

for s = 1:(M-1)
    q0 = qVia(:,s);
    q1 = qVia(:,s+1);
    dq = q1 - q0;

    if norm(dq) < 1e-10
        continue;
    end

    % choose feasible segment time per joint, then max
    Treq = zeros(nJ,1);
    for j = 1:nJ
        Dj = abs(dq(j));
        if Dj < 1e-12
            Treq(j) = 0;
            continue;
        end
        vj = max(qdMax(j), 1e-9);
        aj = max(qddMax(j), 1e-9);
        Lmin = vj^2 / aj;

        if Dj >= Lmin
            tb = vj / aj;
            tc = (Dj - Lmin)/vj;
            Treq(j) = 2*tb + tc;
        else
            tb = sqrt(Dj/aj);
            Treq(j) = 2*tb;
        end
    end

    Tseg = max([Treq; dt*minSamplesPerSeg]);
    N    = max(minSamplesPerSeg, round(Tseg/dt)+1);
    tvec = linspace(0, Tseg, N);

    qSeg = zeros(nJ, N);
    for j = 1:nJ
        qSeg(j,:) = lspbScalar(q0(j), q1(j), tvec, qdMax(j), qddMax(j));
    end

    if isempty(qTraj)
        qTraj = qSeg;
        t     = t0 + tvec;
    else
        qTraj = [qTraj, qSeg(:,2:end)];
        t     = [t,     t0 + tvec(2:end)];
    end
    t0 = t(end);
end
end

function q = lspbScalar(q0, q1, tvec, vmax, amax)
% Scalar LSPB between q0 and q1 over tvec, using vmax/amax

D = q1 - q0;
sgn = sign(D);
Dabs = abs(D);

if Dabs < 1e-12
    q = q0 * ones(size(tvec));
    return;
end

vmax = max(abs(vmax), 1e-9);
amax = max(abs(amax), 1e-9);

Lmin = vmax^2 / amax;

if Dabs >= Lmin
    tb = vmax / amax;
    tc = (Dabs - Lmin)/vmax;
    T  = 2*tb + tc;
    vpk = vmax;
else
    tb = sqrt(Dabs/amax);
    tc = 0;
    T  = 2*tb;
    vpk = amax*tb;
end

Tuse = tvec(end);
if Tuse < T - 1e-9
    % time-compress as triangular
    tb = Tuse/2;
    tc = 0;
    a  = 4*Dabs/(Tuse^2);
    vpk = a*tb;
else
    tc = tc + (Tuse - T);
end

q = zeros(size(tvec));
for k = 1:numel(tvec)
    t = tvec(k);
    if t <= tb
        s = 0.5*amax*t^2;
    elseif t <= tb + tc
        s = 0.5*amax*tb^2 + vpk*(t - tb);
    else
        td = Tuse - t;
        s = Dabs - 0.5*amax*td^2;
    end
    s = max(0, min(Dabs, s));
    q(k) = q0 + sgn*s;
end
end

function [q, ok] = ik_scara_analytic(x, y, z, psi, a1, a2, z0, elbow, sgn_theta1)
% Analytic IK for a SCARA-like RRRP model with yaw psi
ok = true;

% prismatic (matches your earlier convention; adjust constants if needed)
d = z0 - 0.17 - z;

r2 = x^2 + y^2;
c2 = (r2 - a1^2 - a2^2) / (2*a1*a2);
if abs(c2) > 1
    ok = false;
    q  = [NaN;NaN;NaN;NaN];
    return;
end
c2 = max(-1,min(1,c2));
s2 = elbow * sqrt(max(0, 1 - c2^2));

t2 = atan2(s2, c2);

k1 = a1 + a2*c2;
k2 = a2*s2;

t1 = atan2(y, x) + sgn_theta1 * atan2(k2, k1);

t3 = wrapToPi(psi - (t1 + t2));

q = [wrapToPi(t1); wrapToPi(t2); wrapToPi(t3); d];
end

function [pos, yaw] = fkToolPosYaw(robot, qTraj, toolName)
% Compute tool position and yaw from FK along a trajectory
N = size(qTraj,2);
pos = zeros(3,N);
yaw = zeros(1,N);

for k = 1:N
    Tk = getTransform(robot, qTraj(:,k), toolName, robot.BaseName);
    pos(:,k) = Tk(1:3,4);

    R = Tk(1:3,1:3);
    yaw(k) = atan2(R(2,1), R(1,1));
end
end
