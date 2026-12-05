%% FK_RH3FRH5515_SCARA.m
% Forward kinematics for Mitsubishi RH-3FRH5515 using YOUR TF() (Modified DH form)
% Shows each A_i (i-1 -> i) and the final T0_ee symbolically.

clear; clc;

%% ----- Declare symbolic variables -----
syms th1 th2 th3 d a2 a3 d1 gh real   % SCARA: R, R, P, R

%% ----- Numerical link parameters (meters) -----
% a2 = sym(0.325);   % first arm length
% a3 = sym(0.225);   % second arm length
% d_1 = sym(0.416); % optional base height (set to 0 if you want)
% gh = 0.17

%% ----- DH parameters (match TF form: [a, alpha, d, theta]) -----
% IMPORTANT:
% Your TF() corresponds to the Modified DH-like matrix you used in plotRobot3D:
%  - 'a' is translation along x
%  - 'd' is translation along z (implemented via -sin(alpha)*d and cos(alpha)*d terms)
%  - 'alpha' is rotation about x
%  - 'theta' is rotation about z
%
% SCARA with parallel z-axes => all alpha = 0

a     = [0,   a2,   a3,     0];
alpha = [0,    0,    0,     0];
d     = [d1, 0,  0,    -d-gh];
theta = [th1,  th2,  th3,     0];

%% ----- Initialize total transformation -----
T0_ee = sym(eye(4));
T = cell(1, numel(a));   % store each A_i

%% ----- Sequentially multiply individual link transformations -----
for i = 1:numel(a)
    fprintf('\n==============================\n');
    fprintf('A_%d (frame %d -> %d)\n', i, i-1, i);

    T{i} = TF(a(i), alpha(i), d(i), theta(i));
    disp(simplify(T{i}, 'Steps', 50));   % show each link transform

    T0_ee = simplify(T0_ee * T{i}, 'Steps', 50);
end

%% ----- Final transformation matrix -----
fprintf('\n==============================\n');
fprintf('Final T0_ee (frame 0 -> EE)\n');
T0_ee_s = simplify(T0_ee, 'Steps', 80);
disp(T0_ee_s);

%% ----- Extract Rotation + Position (optional) -----
R = T0_ee_s(1:3,1:3);
p = T0_ee_s(1:3,4);

fprintf('\nRotation R0_ee:\n'); disp(R);
fprintf('\nPosition p0_ee:\n'); disp(p);

%% ----- Modified DH transform function (your exact form) -----
function T = TF(a,alpha,d,theta)
T = [cos(theta)             -sin(theta)              0          a;
     sin(theta)*cos(alpha)   cos(theta)*cos(alpha)  -sin(alpha) -sin(alpha)*d;
     sin(theta)*sin(alpha)   cos(theta)*sin(alpha)   cos(alpha)  cos(alpha)*d;
     0                       0                       0          1];
end
