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
    qVia(:,m) = q;
end
qdMax  = [1.5; 1.5; 1.5; 0.3];
qddMax = [4.0; 4.0; 2.0; 1.0];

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

% Task-space animation (shows EE axes)
% filename = "traj_6D_taskspace";
% animateRigidBodyTree_updated(robot, q_task, toolName, pos_task, ...
%     pF0, pPCB0, corners, sizes, axisLim, speed, movie, filename);

% Joint-space animation
% filename = "traj_6D_jointspace";
% animateRigidBodyTree_updated(robot, q_joint, toolName, pos_joint, ...
%     pF0, pPCB0, corners, sizes, axisLim, speed, movie, filename);

disp("done");

%% ===================== Joint kinematics: angles, velocities, accelerations =====================
% Assumes you already have:
%   q_task  (4xNt) and t_task  (1xNt or Nt x 1)
%   q_joint (4xNj) and t_joint (1xNj or Nj x 1)

% ---- make sure time vectors are row vectors ----
t_task  = t_task(:).';    % 1xNt
t_joint = t_joint(:).';   % 1xNj

% ---- velocities/accelerations via numerical differentiation ----
[qd_task,  qdd_task]  = jointDiff(q_task,  t_task);
[qd_joint, qdd_joint] = jointDiff(q_joint, t_joint);

% ---- plot task-space joint profiles ----
plotJointProfiles(t_task,  q_task,  qd_task,  qdd_task,  "Task-space (IK along Cartesian trajectory)");

% ---- plot joint-space joint profiles ----
plotJointProfiles(t_joint, q_joint, qd_joint, qdd_joint, "Joint-space (LSPB in joint coordinates)");

%% ===================== local helper functions =====================
function [qd, qdd] = jointDiff(q, t)
% q: nJ x N, t: 1 x N
    nJ = size(q,1);
    N  = size(q,2);
    qd  = zeros(nJ, N);
    qdd = zeros(nJ, N);

    for j = 1:nJ
        qd(j,:)  = gradient(q(j,:),  t);
        qdd(j,:) = gradient(qd(j,:), t);
    end
end

function plotJointProfiles(t, q, qd, qdd, figTitle)
% For RRRP: joints 1-3 revolute (rad), joint 4 prismatic (m)

    if size(q,1) < 4
        error("Expected at least 4 joints (RRRP).");
    end

    th   = rad2deg(q(1:3,:));
    thd  = rad2deg(qd(1:3,:));
    thdd = rad2deg(qdd(1:3,:));

    d   = q(4,:);
    dd  = qd(4,:);
    ddd = qdd(4,:);

    figure('Color','w');
    tiledlayout(3,1,'Padding','compact','TileSpacing','compact');
    sgtitle("Joint angles/velocities/accelerations — " + figTitle);

    % --- angles/position ---
    nexttile; grid on; hold on;
    yyaxis left;
    plot(t, th', 'LineWidth', 1.2);
    ylabel('Revolute [deg]');
    yyaxis right;
    plot(t, d, 'k', 'LineWidth', 1.2);
    ylabel('Prismatic d [m]');
    title('Joint position');
    xlabel('t [s]');
    legend({'\theta_1','\theta_2','\theta_3','d'}, 'Location','best');

    % --- velocities ---
    nexttile; grid on; hold on;
    yyaxis left;
    plot(t, thd', 'LineWidth', 1.2);
    ylabel('Revolute [deg/s]');
    yyaxis right;
    plot(t, dd, 'k', 'LineWidth', 1.2);
    ylabel('Prismatic [m/s]');
    title('Joint velocity');
    xlabel('t [s]');

    % --- accelerations ---
    nexttile; grid on; hold on;
    yyaxis left;
    plot(t, thdd', 'LineWidth', 1.2);
    ylabel('Revolute [deg/s^2]');
    yyaxis right;
    plot(t, ddd, 'k', 'LineWidth', 1.2);
    ylabel('Prismatic [m/s^2]');
    title('Joint acceleration');
    xlabel('t [s]');
end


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

function animateRigidBodyTree_updated(robot, qTraj, toolName, path, ...
    pF, pPCB, corners, sizes, axisLim, speed, movie, filename, varargin)
% animateRigidBody
% Draw loop animation (FK -> joint positions -> plot)
%
% Requirements satisfied:
% - Drawing loop
% - Inside loop: forward kinematics -> joint positions (fx,fy,fz)
% - Plot base/manip/tool using your exact plot3 structure
% - Plot feeder + pcb + corners
% - Plot dotted trail of the trajectory

% Optional name-value args:
%   'ShowEEAxes'  (default true)  : draw end-effector {x,y,z} axes triad
%   'EEAxisScale' (default 0.05)  : axis triad length [m]
p = inputParser;
p.addParameter('ShowEEAxes', true, @(x)islogical(x) && isscalar(x));
p.addParameter('EEAxisScale', 0.05, @(x)isnumeric(x) && isscalar(x) && x>0);
p.parse(varargin{:});
showEEAxes = p.Results.ShowEEAxes;
eeAxisScale = p.Results.EEAxisScale;


% Normalize corners to 4x3
if isequal(size(corners), [3 4])
    corners = corners.';
elseif ~isequal(size(corners), [4 3])
    error('corners must be 4x3 or 3x4.');
end
pC1 = corners(1,:); pC2 = corners(2,:);
pC3 = corners(3,:); pC4 = corners(4,:);

px = path(1,:); py = path(2,:); pz = path(3,:);

h = 0;  % base height

% Bodies (to extract joint positions via FK)
bodyNames = robot.BodyNames;     % cell array
nBodies   = numel(bodyNames);

% We will build joint origin list as:
% base (0), then each body origin, then tool origin
% This gives fx length = nBodies+2
nPts = nBodies + 2;

% Movie
if movie == 1
    v = VideoWriter(filename + ".mp4", "MPEG-4");
    open(v);
end

fig = figure('Color','w');

% Pre-plot dotted desired trajectory ONCE (will redraw each frame anyway after cla)
% We’ll replot it each frame to keep it simple and deterministic.
for i = 1:speed:(size(qTraj,2)-1)

    q = qTraj(:,i);

    % ---- Forward kinematics -> joint positions ----
    [fx, fy, fz] = jointPositionsFromRBT(robot, q, toolName);
    % ---- Clear frame ----
    clf(fig);
    ax = axes('Parent',fig);
    hold(ax,'on'); grid(ax,'on'); axis(ax,'equal');
    xlabel(ax,'x [m]'); ylabel(ax,'y [m]'); zlabel(ax,'z [m]');
    axis(ax, axisLim);
    view(ax,40,30);

    % ---- Dotted trail of the desired trajectory ----
    plot3(ax, px, py, pz, 'b:', 'LineWidth', 1.5);

    % ---- World: feeder + PCB + corners + rectangles ----
    drawWorld(ax, pF, pPCB, pC1,pC2,pC3,pC4, sizes);

    % ---- Robot drawing using your exact structure ----
    %% Base
    plot3(ax, [0 fx(1)], [0 fy(1)], [-h fz(1)], 'k', 'LineWidth', 8);

    %% Manipulator
    plot3(ax, fx(1:end-1), fy(1:end-1), fz(1:end-1), 'k', 'LineWidth', 4);

    %% Tool
    plot3(ax, fx(end-1:end), fy(end-1:end), fz(end-1:end), 'm-', 'LineWidth', 3);

    % Optional: mark current tool tip
    plot3(ax, fx(end), fy(end), fz(end), 'mo', 'MarkerFaceColor','m', 'MarkerSize',5);

    % ---- End-effector axes triad (tool frame) ----
    if showEEAxes
        Tt = getTransform(robot, q, toolName, robot.BaseName);
        p0 = Tt(1:3,4);
        R  = Tt(1:3,1:3);
        ex = R(:,1) * eeAxisScale;
        ey = R(:,2) * eeAxisScale;
        ez = R(:,3) * eeAxisScale;
        quiver3(ax, p0(1),p0(2),p0(3), ex(1),ex(2),ex(3), 0, 'r', 'LineWidth', 2, 'MaxHeadSize', 0.6);
        quiver3(ax, p0(1),p0(2),p0(3), ey(1),ey(2),ey(3), 0, 'g', 'LineWidth', 2, 'MaxHeadSize', 0.6);
        quiver3(ax, p0(1),p0(2),p0(3), ez(1),ez(2),ez(3), 0, 'b', 'LineWidth', 2, 'MaxHeadSize', 0.6);
    end


    drawnow;

    if movie == 1
        frame = getframe(fig);
        writeVideo(v, frame);
    end
end

if movie == 1
    close(v);
    fprintf('Video saved as %s.mp4\n', filename);
end

end

%% ===================== FK helper: get joint positions =====================
function [fx, fy, fz] = jointPositionsFromRBT(robot, q, toolName)
% Returns arrays fx,fy,fz of joint origins along kinematic chain:
% [base, link1 origin, link2 origin, ..., linkN origin, tool origin]
%
% Uses getTransform() (forward kinematics) per body.

bodyNames = robot.BodyNames;
nBodies = numel(bodyNames);

fx = zeros(1, nBodies+2);
fy = zeros(1, nBodies+2);
fz = zeros(1, nBodies+2);

% Base at origin
fx(1)=0; fy(1)=0; fz(1)=0;

% Each body origin in base frame
for k = 1:nBodies
    Tk = getTransform(robot, q, bodyNames{k}, robot.BaseName);
    pk = Tk(1:3,4);
    fx(k+1) = pk(1);
    fy(k+1) = pk(2);
    fz(k+1) = pk(3);
end

% Tool origin
Tt = getTransform(robot, q, toolName, robot.BaseName);
pt = Tt(1:3,4);
fx(end) = pt(1);
fy(end) = pt(2);
fz(end) = pt(3);

end

%% ===================== world drawing helpers =====================
function drawWorld(ax, pF, pPCB, pC1,pC2,pC3,pC4, sizes)

plot3(ax, pF(1),   pF(2),   pF(3),   'bo', 'MarkerFaceColor','b', 'MarkerSize',6);
plot3(ax, pPCB(1), pPCB(2), pPCB(3), 'ko', 'MarkerFaceColor','k', 'MarkerSize',6);
plot3(ax, pC1(1),  pC1(2),  pC1(3),  'ro', 'MarkerFaceColor','r', 'MarkerSize',6);
plot3(ax, pC2(1),  pC2(2),  pC2(3),  'ro', 'MarkerFaceColor','r', 'MarkerSize',6);
plot3(ax, pC3(1),  pC3(2),  pC3(3),  'ro', 'MarkerFaceColor','r', 'MarkerSize',6);
plot3(ax, pC4(1),  pC4(2),  pC4(3),  'ro', 'MarkerFaceColor','r', 'MarkerSize',6);

text(ax, pF(1),   pF(2),   pF(3),   '  Feeder', 'Color','b', 'FontSize',10);
text(ax, pPCB(1), pPCB(2), pPCB(3), '  PCB',    'Color','k', 'FontSize',10);

drawSquare3D(ax, pF,   sizes.feed, 'b-', 2);
drawSquare3D(ax, pPCB, sizes.pcb,  'k--', 2);
drawSquare3D(ax, pC1,  sizes.chip, 'r:', 2);
drawSquare3D(ax, pC2,  sizes.chip, 'r:', 2);
drawSquare3D(ax, pC3,  sizes.chip, 'r:', 2);
drawSquare3D(ax, pC4,  sizes.chip, 'r:', 2);

end

function drawSquare3D(ax, c, side, lineSpec, lw)
x=c(1); y=c(2); z=c(3); h=side/2;
X=[x-h x+h x+h x-h x-h];
Y=[y-h y-h y+h y+h y-h];
Z=z*ones(size(X));
plot3(ax, X,Y,Z, lineSpec, 'LineWidth',lw);
end
