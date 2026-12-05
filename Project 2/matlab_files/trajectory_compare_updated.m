%% trajectory_task_space.m
% Task-space trajectory generation (linear segments) + IK + animation
%
% Steps:
% 1) Define params, initial conditions, via points
% 2) Create Cartesian trajectory coords via linear interpolation
% 3) Solve IK along the trajectory to get joint angles
% 4) Call animateRigidBody() to animate robot + world + dotted trajectory

clear; clc; close all;

%% ===================== 1) Params / initial conditions / via points =====================
robot    = buildRH3FRH5515();
toolName = "tool";

% ---- (Optional) lock joint 2 (set lock.enable=false if you do NOT want this) ----
lock.enable = true;
lock.idx    = 2;                % joint index for theta2
lock.value  = deg2rad(90);      % theta2 lock value

% Trajectory timing / resolution
dt = 0.02;                      % [s] nominal sample time
v  = 0.25;                      % [m/s] nominal linear speed (used to decide samples)
minSamplesPerSeg = 30;          % keep segments smooth

% Heights
zUp = 0.1;                  % travel height [m]
zDown = 0.002;                  % vertical down target height [m] (edit)

% "Default tool tip" start pose (you can change this)
pDefault = [0.325;  0.255;  0.246];

% Feeder / PCB / corners (your world points at z=0 for drawing)
pF0   = [0.325,  0.225, 0];   % feeder
pPCB0 = [0.325, -0.225, 0];   % PCB center
pC1_0 = [0.370, -0.180, 0];   % corner 1
pC2_0 = [0.370, -0.270, 0];   % corner 2
pC3_0 = [0.280, -0.180, 0];   % corner 3
pC4_0 = [0.280, -0.270, 0];   % corner 4

sizes.pcb  = 0.10;
sizes.chip = 0.01;
sizes.feed = 0.01;

% Via points for THIS requested task:
pFeeder = [pF0(1); pF0(2); zDown];
pFeeder_up = [pF0(1); pF0(2); zUp];
pC1_up  = [pC1_0(1); pC1_0(2); zUp];
pC1_dn  = [pC1_0(1); pC1_0(2); zDown];
pC2_up = [pC2_0(1); pC2_0(2); zUp];
pC2_dn = [pC2_0(1); pC2_0(2); zDown];

traj1 = [pDefault, pFeeder];
traj2 = [pFeeder_up, pC1_up, pC1_dn];
traj3 = [pC1_up, pFeeder_up, pFeeder];
traj4 = [pFeeder_up, pC2_up, pC2_dn];
traj5 = [pC2_up, pDefault];

viaPts = [traj1, traj2, traj3, traj4, traj5];

%% ===================== 2-1) Create task space trajectory coordinates (linear interpolation with parabolic blend) =====================
dt   = 0.007;
vmax = 0.7;
amax = deg2rad(50);
minN = 30;

[path_task_space, t_task] = lspbTaskSpaceTrajectory(viaPts, dt, vmax, amax, minN);

%% ===================== 3) IK to compute joint trajectory for task space traj =====================

a1 = 0.325;
a2 = 0.225;
z0 = 0.416;

psi_des = 0;              % keep tool yaw constant (edit if needed)

elbow = +1;               % +1 or -1 (two solutions)
sgn_theta1 = -1;          % try -1 first; if motion is mirrored, try +1

qTraj_task_space = zeros(4, size(path_task_space,2));

for k = 1:size(path_task_space,2)
    x = path_task_space(1,k); y = path_task_space(2,k); z = path_task_space(3,k);

    [q, ok] = ik_scara_analytic(x,y,z,psi_des,a1,a2,z0,elbow,sgn_theta1);

    if ~ok
        % fallback: hold previous
        if k>1, q = qTraj_task_space(:,k-1); else q = [0;0;0;z0-z]; end
    end

    qTraj_task_space(:,k) = q;
end

%% ===================== 2-2) Create joint space trajectory coordinates (linear interpolation with parabolic blend) =====================
M = size(viaPts,2);
qVia = zeros(4, M);

for m = 1:M
    x = viaPts(1,m); y = viaPts(2,m); z = viaPts(3,m);
    [q, ok] = ik_scara_analytic(x,y,z,psi_des,a1,a2,z0,elbow,sgn_theta1);
    if ~ok
        error('Via point %d unreachable.', m);
    end

    % OPTIONAL: lock joint 2 at 90deg if required
    q(2) = deg2rad(90);

    qVia(:,m) = q;
end

% Generate joint-space LSPB
qdMax  = [1.5; 0.0; 1.5; 0.3];  % if joint2 locked, set vel/acc to 0
qddMax = [4.0; 0.0; 2; 1.0];
minN   = 30;

[qTraj_joint_space, t_joint] = lspbJointSpaceTrajectory(qVia, dt, qdMax, qddMax, minN);

N = size(qTraj_joint_space, 2);
% Preallocate EE path for joint-space trajectory
path_joint_space = zeros(3, N);

for k = 1:N
    qk = qTraj_joint_space(:,k);  % 4x1

    % Forward kinematics to tool
    Tk = getTransform(robot, qk, toolName, robot.BaseName);
    path_joint_space(:,k) = Tk(1:3,4);
end

%% ===================== 4) Compare paths =====================

figure('Color','w'); hold on; grid on; axis equal;
xlabel('x [m]'); ylabel('y [m]'); zlabel('z [m]');
title('Trajectory comparison: task-space LSPB vs joint-space LSPB');

h1 = plot3(path_task_space(1,:), path_task_space(2,:), path_task_space(3,:), ...
           'b-', 'LineWidth', 2);
h2 = plot3(path_joint_space(1,:), path_joint_space(2,:), path_joint_space(3,:), ...
           'r--', 'LineWidth', 2);

legend([h1 h2], {'Task-space LSPB', 'Joint-space LSPB'}, ...
       'Location','best');

% Optional: same axis limits you use in animation
% axis(axisLim);
view(40,30);


%% ===================== 4b) Joint profiles (angles / velocities / accelerations) =====================

% Task-space-derived joint trajectory (from IK along Cartesian path)
[qd_task, qdd_task] = finiteDiffKinematics(qTraj_task_space, t_task);

% Joint-space LSPB joint trajectory
[qd_joint, qdd_joint] = finiteDiffKinematics(qTraj_joint_space, t_joint);

plotJointKinematics(t_task,  qTraj_task_space,  qd_task,  qdd_task,  "Task-space (IK along Cartesian LSPB)");
plotJointKinematics(t_joint, qTraj_joint_space, qd_joint, qdd_joint, "Joint-space (LSPB in joint coordinates)");


%% ===================== 5) Animate =====================
axisLim = [-0.1 0.6  -0.6 0.6  0.0 0.55];

corners = [pC1_0; pC2_0; pC3_0; pC4_0];

speed = 10;          % frame skip
movie = 0;          % 1 to record
filename = "task_traj";

% animateRigidBodyTree(robot, qTraj_task_space, toolName, path_task_space, ...
%     pF0, pPCB0, corners, sizes, axisLim, speed, movie, filename);

animateRigidBodyTree(robot, qTraj_joint_space, toolName, path_joint_space, ...
    pF0, pPCB0, corners, sizes, axisLim, speed, movie, filename);

disp("done")

%% ===================== 6) Functions =====================
function [q, ok] = ik_scara_analytic(x, y, z, psi, a1, a2, z0, elbow, sgn_theta1)
%   q = [t1; t2; t3; d]  (RRRP)
%   ok = true if reachable and finite

ok = true;

% prismatic
d = z0 - 0.17 - z;

% planar reach
r2 = x^2 + y^2;
c2 = (r2 - a1^2 - a2^2) / (2*a1*a2);

% numeric safety
if abs(c2) > 1
    ok = false;
    q  = [NaN; NaN; NaN; NaN];
    return;
end
c2 = max(-1,min(1,c2));
s2 = elbow * sqrt(max(0, 1 - c2^2));

t2 = atan2(s2, c2);

k1 = a1 + a2*c2;
k2 = a2*s2;

t1 = atan2(y, x) + sgn_theta1 * atan2(k2, k1);

% theta3 from yaw
t3 = wrapToPi(psi - (t1 + t2));

q = [wrapToPi(t1); wrapToPi(t2); wrapToPi(t3); d];

end

function [path, t] = lspbTaskSpaceTrajectory(viaPts, dt, vmax, amax, minSamplesPerSeg)

M = size(viaPts,2);
if M < 2, error('viaPts must have at least 2 points.'); end

path = [];
t    = [];
t0   = 0;

for s = 1:(M-1)
    p0 = viaPts(:,s);
    p1 = viaPts(:,s+1);
    dp = (p1 - p0);
    L  = norm(dp);
    if L < 1e-9, continue; end

    dir = dp / L;

    % --- LSPB timing ---
    % Lmin = distance needed to accel+decel at vmax with accel amax
    Lmin = vmax^2 / max(amax, 1e-9);

    if L >= Lmin
        tb   = vmax / max(amax, 1e-9);       % blend time
        tc   = (L - Lmin) / vmax;            % cruise time
        Tseg = 2*tb + tc;
        vpk  = vmax;
    else
        % triangular (no cruise)
        tb   = sqrt(L / max(amax, 1e-9));
        tc   = 0;
        Tseg = 2*tb;
        vpk  = max(amax, 1e-9) * tb;
    end

    N    = max(minSamplesPerSeg, round(Tseg/dt) + 1);
    tvec = linspace(0, Tseg, N);

    % scalar displacement s(t)
    sdisp = zeros(1, N);
    for k = 1:N
        tk = tvec(k);
        if tk <= tb
            sdisp(k) = 0.5 * amax * tk^2;                          % accel
        elseif tk <= (tb + tc)
            sdisp(k) = 0.5 * amax * tb^2 + vpk * (tk - tb);        % cruise
        else
            td       = Tseg - tk;
            sdisp(k) = L - 0.5 * amax * td^2;                      % decel
        end
    end
    sdisp = max(0, min(L, sdisp));

    seg = p0 + dir * sdisp;  % 3xN

    if isempty(path)
        path = seg;
        t    = t0 + tvec;
    else
        path = [path, seg(:,2:end)];
        t    = [t,    t0 + tvec(2:end)];
    end
    t0 = t(end);
end
end

function [qTraj, t] = lspbJointSpaceTrajectory(qVia, dt, qdMax, qddMax, minSamplesPerSeg)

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

    % If segment is tiny, skip
    if norm(dq) < 1e-10
        continue;
    end

    % --- choose feasible segment time per joint, then take max ---
    Treq = zeros(nJ,1);
    for j = 1:nJ
        Dj = abs(dq(j));
        if Dj < 1e-12
            Treq(j) = 0;
            continue;
        end

        vj = max(qdMax(j), 1e-9);
        aj = max(qddMax(j), 1e-9);

        % Lmin needed to accel+decel at vj with accel aj
        Lmin = vj^2 / aj;

        if Dj >= Lmin
            tb   = vj / aj;
            tc   = (Dj - Lmin) / vj;
            Treq(j) = 2*tb + tc;
        else
            tb   = sqrt(Dj / aj);   % triangular
            Treq(j) = 2*tb;
        end
    end

    Tseg = max([Treq; dt*minSamplesPerSeg]);   % enforce minimum
    N    = max(minSamplesPerSeg, round(Tseg/dt) + 1);
    tvec = linspace(0, Tseg, N);

    % --- per-joint LSPB positions ---
    qSeg = zeros(nJ, N);
    for j = 1:nJ
        qSeg(j,:) = lspbScalar(q0(j), q1(j), tvec, qdMax(j), qddMax(j));
    end

    % stitch (avoid duplicate at boundaries)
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
    tc = (Dabs - Lmin) / vmax;
    T  = 2*tb + tc;
    vpk = vmax;
else
    tb = sqrt(Dabs / amax);
    tc = 0;
    T  = 2*tb;
    vpk = amax * tb;
end


Tgiven = tvec(end);
if Tgiven <= 0
    q = q0 * ones(size(tvec));
    return;
end

Tuse = Tgiven;

% If Tuse is shorter than feasible, fallback to time-scaled triangular profile:
if Tuse < T - 1e-9
    % minimum-energy time scaling (triangular)
    tb = Tuse/2;
    tc = 0;
    a  = 4*Dabs/(Tuse^2);
    vpk = a*tb;
else
    % keep tb/tc but extend cruise if extra time
    extra = Tuse - T;
    tc = tc + extra;
end

q = zeros(size(tvec));
for k = 1:numel(tvec)
    t = tvec(k);
    if t <= tb
        s = 0.5 * amax * t^2;                         % accel
    elseif t <= (tb + tc)
        s = 0.5 * amax * tb^2 + vpk*(t - tb);         % cruise
    else
        td = Tuse - t;
        s = Dabs - 0.5 * amax * td^2;                 % decel
    end
    s = max(0, min(Dabs, s));
    q(k) = q0 + sgn*s;
end
end

function [fx, fy, fz] = jointPositionsFromRBT(robot, q, toolName)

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


function [qd, qdd] = finiteDiffKinematics(q, t)
[nJ, N] = size(q);
qd  = zeros(nJ, N);
qdd = zeros(nJ, N);

for j = 1:nJ
    qd(j,:)  = gradient(q(j,:), t);
    qdd(j,:) = gradient(qd(j,:), t);
end
end

function plotJointKinematics(t, q, qd, qdd, figTitle)
if size(q,1) < 4
    error("Expected at least 4 joints (RRRP).");
end

theta_deg   = rad2deg(q(1:3,:));
thetaD_deg  = rad2deg(qd(1:3,:));
thetaDD_deg = rad2deg(qdd(1:3,:));

d_m   = q(4,:);
dD_m  = qd(4,:);
dDD_m = qdd(4,:);

figure('Color','w');
tiledlayout(3,1,'Padding','compact','TileSpacing','compact');
sgtitle("Joint profiles — " + figTitle);

% --- Position ---
nexttile; grid on; hold on;
yyaxis left;
plot(t, theta_deg', 'LineWidth', 1.2);
ylabel('Revolute [deg]');
yyaxis right;
plot(t, d_m', 'k', 'LineWidth', 1.2);
ylabel('Prismatic d [m]');
xlabel('t [s]');
title('Joint position');
legend({'\theta_1','\theta_2','\theta_3','d'}, 'Location','best');

% --- Velocity ---
nexttile; grid on; hold on;
yyaxis left;
plot(t, thetaD_deg', 'LineWidth', 1.2);
ylabel('Revolute [deg/s]');
yyaxis right;
plot(t, dD_m', 'k', 'LineWidth', 1.2);
ylabel('Prismatic [m/s]');
xlabel('t [s]');
title('Joint velocity');

% --- Acceleration ---
nexttile; grid on; hold on;
yyaxis left;
plot(t, thetaDD_deg', 'LineWidth', 1.2);
ylabel('Revolute [deg/s^2]');
yyaxis right;
plot(t, dDD_m', 'k', 'LineWidth', 1.2);
ylabel('Prismatic [m/s^2]');
xlabel('t [s]');
title('Joint acceleration');

end
