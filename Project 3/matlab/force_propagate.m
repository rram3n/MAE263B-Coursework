clear; clc;

%% ---------------- Symbols ----------------
syms a2 a3 d1 d gh real
syms th1 th2 th3 real
syms Fx Fy Fz Mx My Mz real

%% ---------------- DH ----------------
a     = [0,   a2,   a3,    0];
alpha = [0,    0,    0,    0];
dDH   = [d1,   0,    0,   -d-gh];
theta = [th1, th2,  th3,   0];

N = length(a);  % 4
jointType = ['R','R','R','P'];

%% ---------------- Build transforms ----------------
T = sym(zeros(4,4,N));
R = sym(zeros(3,3,N));
p = sym(zeros(3,N));
Tprev = eye(4,'sym');

for i = 1:N
    Ti = TF(a(i),alpha(i),dDH(i),theta(i));
    Tprev = simplify(Tprev * Ti);
    T(:,:,i) = Tprev;
    R(:,:,i) = Ti(1:3,1:3);        % ^{i-1}R_i
    p(:,i)   = Ti(1:3,4);          % ^{i-1}p_i
end

%% ---------------- Backward force propagation ----------------
f = cell(N+1,1);
n = cell(N+1,1);

% FIX 1: Rotate the base-frame input wrench into the End-Effector 
% frame {N} so that the resulting Jacobian is expressed in the base frame.
R0_N = T(1:3,1:3,N); 
RN_0 = R0_N.';       

f{N+1} = simplify(RN_0 * [Fx; Fy; Fz]);     % ^N f_N
n{N+1} = simplify(RN_0 * [Mx; My; Mz]);     % ^N n_N

% Backward recursion
for i = N:-1:1
    Riprev_i = R(:,:,i);     % ^{i-1}R_i
    
    % Force transform
    f{i} = simplify(Riprev_i * f{i+1});
    
    % Moment transform
    n{i} = simplify( ...
        Riprev_i * n{i+1} + ...
        cross(p(:,i), f{i}) ...
    );
end

%% ---------------- Display each f_i, n_i ----------------
for i = 1:N+1
    fprintf('\n====================\n');
    fprintf('f_%d = \n', N-i+1);
    disp(simplify(f{i}));
    fprintf('n_%d = \n', N-i+1);
    disp(simplify(n{i}));
end

%% ---------------- Compute joint torques ----------------
tau = sym(zeros(N,1));
z = [0;0;1];

for i = 1:N
    % FIX 2: In Modified DH, Joint 'i' aligns with Z_i (not Z_{i-1}).
    % We must project the wrench from Frame 'i' (which is at index i+1).
    if jointType(i) == 'R'
        tau(i) = simplify(z.' * n{i+1});
    elseif jointType(i) == 'P'
        tau(i) = simplify(z.' * f{i+1});
    else
        tau(i) = sym(0);
    end
end

disp('Joint efforts tau = ');
disp(tau);

%% ---------------- Extract Jacobian ----------------
W = [Fx; Fy; Fz; Mx; My; Mz];
Jt = simplify(jacobian(tau, W));  % J^T
J_force = simplify(Jt.');

disp('Jacobian from force propagation (base frame) = ');
disp(J_force);

%% ---------------- Functions ----------------
function T = TF(a,alpha,d,theta)
T = [cos(theta)              -sin(theta)               0           a;
     sin(theta)*cos(alpha)    cos(theta)*cos(alpha)   -sin(alpha) -sin(alpha)*d;
     sin(theta)*sin(alpha)    cos(theta)*sin(alpha)    cos(alpha)  cos(alpha)*d;
     0                        0                        0           1];
end