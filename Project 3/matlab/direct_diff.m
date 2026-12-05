clear; clc;

%% ----- Declare symbolic variables -----
syms th1 th2 th3 d a2 a3 d1 gh real   
q = [th1; th2; th3; d];

%% ----- DH parameters (match TF form: [a, alpha, d, theta]) -----
a     = [0,   a2,   a3,     0];
alpha = [0,    0,    0,     0];
dDH   = [d1,   0,    0,    -d-gh];
theta = [th1, th2,  th3,    0];

%% ----- Initialize total transformation -----
T0_ee = sym(eye(4));
T = cell(1, numel(a));   

%% ----- Sequentially multiply individual link transformations -----
for i = 1:numel(a)
    T{i} = TF(a(i), alpha(i), dDH(i), theta(i));
    T0_ee = simplify(T0_ee * T{i});
end

%% ----- Extract Rotation + Position -----
R = T0_ee(1:3,1:3);
p = T0_ee(1:3,4);

fprintf('==============================\n');
fprintf('Position p0_ee:\n'); disp(p);

%% ============================================================
%  Analytical Jacobian via Direct Explicit Partial Differentiation
%  We differentiate the pose vector X = [px; py; pz; phix; phiy; phiz]
%  with respect to the joint variables q.
% ============================================================

% 1. Linear Velocity Jacobian (Jv)

Jv = sym(zeros(3, length(q)));
for j = 1:length(q)
    Jv(:, j) = simplify(diff(p, q(j)));
end

% 2. Angular Velocity Jacobian (Jw)
phi_z = th1 + th2 + th3;
Orientation = [0; 0; phi_z];

Jw = sym(zeros(3, length(q)));
for j = 1:length(q)
    Jw(:, j) = simplify(diff(Orientation, q(j)));
end
% Note: You can also use MATLAB's built-in function: Jw = jacobian(Orientation, q);

% 3. Assemble the full Analytical Jacobian
J_analytical = [Jv; Jw];

fprintf('==============================\n');
fprintf('Analytical Jacobian (Explicit Partial Derivatives):\n');
disp(J_analytical);

%% ----- Modified DH transform function -----
function T = TF(a,alpha,d,theta)
T = [cos(theta)             -sin(theta)              0          a;
     sin(theta)*cos(alpha)   cos(theta)*cos(alpha)  -sin(alpha) -sin(alpha)*d;
     sin(theta)*sin(alpha)   cos(theta)*sin(alpha)   cos(alpha)  cos(alpha)*d;
     0                       0                       0          1];
end