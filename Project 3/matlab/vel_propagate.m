clear; clc;

%% --------- Symbolic Variables ----------
syms a2 a3 d1 d gh real
syms th1 th2 th3 real
syms th1d th2d th3d real
syms d4d real

%% --------- DH Parameters (Given) ----------
a     = [0,   a2,   a3,    0];
alpha = [0,    0,    0,    0];
dDH   = [d1,   0,    0,   -d-gh];
theta = [th1, th2,  th3,   0];

N = length(a);  % 5

%% --------- Joint Types ----------
jointType = ['R','R','R','P','F'];

thetaDot = [th1d, th2d, th3d, 0, 0]; 
dDot     = [0,    0,    0,  d4d, 0]; 

% Jacobian input vector must include the prismatic rate if joint 4 is actuated
qdot = [th1d; th2d; th3d; d4d]; 

%% --------- Build Relative Transforms using your TF ----------
A = sym(zeros(4,4,N));
R = sym(zeros(3,3,N));
p = sym(zeros(3,N));

for i = 1:N
    A(:,:,i) = simplify(TF(a(i), alpha(i), dDH(i), theta(i)));
    R(:,:,i) = A(1:3,1:3,i);
    p(:,i)   = A(1:3,4,i);
end

%% --------- Velocity Propagation (LOCAL FRAMES) ----------
z = sym([0;0;1]);

w = cell(N+1,1);
v = cell(N+1,1);
w{1} = sym([0;0;0]);
v{1} = sym([0;0;0]);

for i = 0:N-1
    Rip1_i  = simplify(R(:,:,i+1).');
    p_i_ip1 = simplify(p(:,i+1));   % 3x1

    if jointType(i+1) == 'R'
        thd = thetaDot(i+1);
        dd  = sym(0);
    elseif jointType(i+1) == 'P'
        thd = sym(0);
        dd  = dDot(i+1);
    else
        thd = sym(0);
        dd  = sym(0);
    end

    w{i+2} = simplify( Rip1_i * w{i+1} + thd * z );
    v{i+2} = simplify( Rip1_i * ( v{i+1} + cross(w{i+1}, p_i_ip1) ) + dd * z );
end

%% --------- Print w1,v1,... ----------
for i = 1:N
    fprintf('\n========================\n');
    fprintf('w%d =\n', i); disp(simplify(w{i+1}));
    fprintf('v%d =\n', i); disp(simplify(v{i+1}));
end

%% --------- Jacobian in BASE frame {0} ----------
T0N = eye(4,'sym');
for i = 1:N
    T0N = simplify(T0N * A(:,:,i));
end
R0N = T0N(1:3,1:3);

vN_N = simplify(v{N+1});
wN_N = simplify(w{N+1});

vN_0 = simplify(R0N * vN_N);
wN_0 = simplify(R0N * wN_N);

twist0 = simplify([vN_0; wN_0]);

J0 = simplify(jacobian(twist0, qdot));

fprintf('\n========================\n');
disp('Jacobian in base frame {0} (J0):');
disp(J0);

check = simplify(twist0 - J0*qdot);
disp('Check (twist0 - J0*qdot) should be 0:');
disp(check);

function T = TF(a,alpha,d,theta)
T = [cos(theta)              -sin(theta)               0           a;
     sin(theta)*cos(alpha)    cos(theta)*cos(alpha)   -sin(alpha) -sin(alpha)*d;
     sin(theta)*sin(alpha)    cos(theta)*sin(alpha)    cos(alpha)  cos(alpha)*d;
     0                        0                        0           1];
end