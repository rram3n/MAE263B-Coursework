clear; clc; close all;

%% --------- 1. Symbolic Variables & Math ----------
syms a2 a3 d1 d gh real
syms th1 th2 th3 real
syms th1d th2d th3d real
syms d4d real                 

a     = [0,   a2,   a3,    0];
alpha = [0,    0,    0,    0];
dDH   = [d1,   0,    0,   -d-gh];
theta = [th1, th2,  th3,   0];
N = length(a);  % 4

jointType = ['R','R','R','P'];
thetaDot = [th1d, th2d, th3d, 0];   
dDot     = [0,    0,    0,  d4d];   
qdot = [th1d; th2d; th3d; d4d];        

% Build Relative Transforms
A = sym(zeros(4,4,N));
R = sym(zeros(3,3,N));
p = sym(zeros(3,N));
for i = 1:N
    A(:,:,i) = simplify(TF(a(i), alpha(i), dDH(i), theta(i)));
    R(:,:,i) = A(1:3,1:3,i);
    p(:,i)   = A(1:3,4,i);
end

% Local Velocity Propagation
z = sym([0;0;1]);
w = cell(N+1,1);
v = cell(N+1,1);
w{1} = sym([0;0;0]);
v{1} = sym([0;0;0]);
for i = 0:N-1
    Rip1_i  = simplify(R(:,:,i+1).');
    p_i_ip1 = simplify(p(:,i+1));   
    if jointType(i+1) == 'R'
        thd = thetaDot(i+1); dd = sym(0);
    elseif jointType(i+1) == 'P'
        thd = sym(0); dd = dDot(i+1);
    else
        thd = sym(0); dd = sym(0);
    end
    w{i+2} = simplify( Rip1_i * w{i+1} + thd * z );
    v{i+2} = simplify( Rip1_i * ( v{i+1} + cross(w{i+1}, p_i_ip1) ) + dd * z );
end

%% --------- 2. Calculate Global Transforms for Plotting ----------
T0_i = sym(zeros(4,4,N+1));
T0_i(:,:,1) = eye(4); % Base frame
for i = 1:N
    T0_i(:,:,i+1) = simplify(T0_i(:,:,i) * A(:,:,i));
end

%% --------- 3. Numerical Substitution (The "Snapshot") ----------
% Define physical dimensions (meters)
val_params = [0.3, 0.3, 0.2, 0.1, 0.05]; % a2, a3, d1, d, gh
sym_params = [a2, a3, d1, d, gh];

% Define current state: Angles (rad), Speeds (rad/s or m/s)
val_q  = [pi/6, pi/4, -pi/3];       % th1, th2, th3
sym_q  = [th1, th2, th3];
val_qd = [1.0, 0.5, -0.5, 0.2];     % th1d, th2d, th3d, d4d
sym_qd = [th1d, th2d, th3d, d4d];

vars_all = [sym_params, sym_q, sym_qd];
vals_all = [val_params, val_q, val_qd];

% Evaluate Origins and Vectors numerically
O_num = zeros(3, N+1);
w_global_num = zeros(3, N);
v_global_num = zeros(3, N);

for i = 1:N+1
    O_num(:,i) = double(subs(T0_i(1:3, 4, i), vars_all, vals_all));
end

for i = 1:N
    % Convert local velocity to base frame for plotting: ^0v_i = ^0R_i * ^iv_i
    R0_i_num = double(subs(T0_i(1:3, 1:3, i+1), vars_all, vals_all));
    w_local_num = double(subs(w{i+1}, vars_all, vals_all));
    v_local_num = double(subs(v{i+1}, vars_all, vals_all));
    
    w_global_num(:,i) = R0_i_num * w_local_num;
    v_global_num(:,i) = R0_i_num * v_local_num;
end

%% --------- 4. Graphical Interpretation (Unified Plot) ----------
figure('Color', 'w', 'Name', 'All Velocity Vectors', 'Position', [100 100 800 600]);
hold on; grid on; axis equal; view(3);
xlabel('X_0 (m)'); ylabel('Y_0 (m)'); zlabel('Z_0 (m)');
title('Unified Velocity Vectors at Each Joint Frame');

% Draw the full robot skeleton in black
plot3(O_num(1,:), O_num(2,:), O_num(3,:), '-ok', 'LineWidth', 2, 'MarkerSize', 6, 'MarkerFaceColor', 'k');

v_scale = 0.2; % Scale down velocity arrows for visual clarity
w_scale = 0.2; % Scale down angular arrows
colors = lines(N); % Get a distinct color array for each frame

for i = 1:N
    % Origin of Frame i
    ox = O_num(1, i+1); oy = O_num(2, i+1); oz = O_num(3, i+1);
    
    % Extract base-frame numerical velocities for Frame i
    vx = v_global_num(1, i); vy = v_global_num(2, i); vz = v_global_num(3, i);
    wx = w_global_num(1, i); wy = w_global_num(2, i); wz = w_global_num(3, i);
    
    % Plot Linear Velocity (Solid Arrow)
    if norm([vx vy vz]) > 1e-6
        quiver3(ox, oy, oz, vx*v_scale, vy*v_scale, vz*v_scale, 0, 'Color', colors(i,:), 'LineWidth', 2, 'MaxHeadSize', 0.5);
        % Add text label at the tip of the arrow
        text(ox + vx*v_scale, oy + vy*v_scale, oz + vz*v_scale + 0.02, sprintf('v_%d', i), 'Color', colors(i,:), 'FontSize', 11, 'FontWeight', 'bold');
    end
    
    % Plot Angular Velocity (Dashed Arrow)
    if norm([wx wy wz]) > 1e-6
        quiver3(ox, oy, oz, wx*w_scale, wy*w_scale, wz*w_scale, 0, 'Color', colors(i,:), 'LineWidth', 2, 'LineStyle', '--', 'MaxHeadSize', 0.5);
        % Add text label at the tip of the arrow
        text(ox + wx*w_scale, oy + wy*w_scale, oz + wz*w_scale + 0.02, sprintf('\\omega_%d', i), 'Color', colors(i,:), 'FontSize', 11, 'FontWeight', 'bold');
    end
end

% Adjust axes slightly so vectors aren't cut off
xlim([-0.4 0.6]); ylim([-0.2 0.8]); zlim([-0.2 0.6]);

% Dummy plots for the legend (so we just show line types, not every single color)
plot3(NaN, NaN, NaN, '-k', 'LineWidth', 2, 'DisplayName', 'Robot Links');
quiver3(NaN, NaN, NaN, 1, 1, 1, 0, 'Color', [0.5 0.5 0.5], 'LineWidth', 2, 'DisplayName', 'Linear Vel (v)');
quiver3(NaN, NaN, NaN, 1, 1, 1, 0, 'Color', [0.5 0.5 0.5], 'LineWidth', 2, 'LineStyle', '--', 'DisplayName', 'Angular Vel (\omega)');
legend('show', 'Location', 'northeast');

%% --------- 5. Your TF Function ----------
function T = TF(a,alpha,d,theta)
T = [cos(theta)              -sin(theta)               0           a;
     sin(theta)*cos(alpha)    cos(theta)*cos(alpha)   -sin(alpha) -sin(alpha)*d;
     sin(theta)*sin(alpha)    cos(theta)*sin(alpha)    cos(alpha)  cos(alpha)*d;
     0                        0                        0           1];
end