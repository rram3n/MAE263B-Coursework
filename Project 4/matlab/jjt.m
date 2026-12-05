%% Symbolic computation of J*J^T for 2R Manipulator
% MAE 163B/263B - Project 4

clc; clear; close all;

%% Define symbolic variables
syms L1 L2 theta1 theta2 real

%% Define Jacobian
J = [ -L1*sin(theta1) - L2*sin(theta1+theta2),  -L2*sin(theta1+theta2);
       L1*cos(theta1) + L2*cos(theta1+theta2),   L2*cos(theta1+theta2) ];

fprintf('=== Jacobian J ===\n');
disp(J)

%% Compute J*J^T
JJT = J * J';

fprintf('=== J*J^T (raw) ===\n');
disp(JJT)

%% Simplify using trig identities
JJT_simplified = simplify(expand(JJT));

fprintf('=== J*J^T (simplified) ===\n');
disp(JJT_simplified)

%% Extract individual elements for clarity
fprintf('=== Individual elements of J*J^T ===\n\n');

fprintf('JJT(1,1) = \n'); disp(simplify(JJT(1,1)))
fprintf('JJT(1,2) = \n'); disp(simplify(JJT(1,2)))
fprintf('JJT(2,1) = \n'); disp(simplify(JJT(2,1)))
fprintf('JJT(2,2) = \n'); disp(simplify(JJT(2,2)))

%% Pretty print
fprintf('=== Pretty Print of J*J^T ===\n');
pretty(JJT_simplified)

%% Determinant (useful for singularity analysis)
det_JJT = simplify(det(JJT));
fprintf('=== det(J*J^T) ===\n');
disp(det_JJT)
fprintf('Factored det(J*J^T) = \n');
disp(factor(det_JJT))

%% Trace (sum of eigenvalues)
trace_JJT = simplify(trace(JJT));
fprintf('=== trace(J*J^T) ===\n');
disp(trace_JJT)