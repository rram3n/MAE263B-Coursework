%% Jacobian Matrix for 2R Manipulator
% MAE 163B/263B - Project 4

function J = jacobian_2R(L1, L2, theta1, theta2)
    % Calculates the Jacobian matrix for a 2R planar manipulator
    %
    % Inputs:
    %   L1, L2   - link lengths (m)
    %   theta1   - joint 1 angle (rad)
    %   theta2   - joint 2 angle (rad)
    %
    % Output:
    %   J        - 2x2 Jacobian matrix

    J = [ -L1*sin(theta1) - L2*sin(theta1+theta2),  -L2*sin(theta1+theta2);
           L1*cos(theta1) + L2*cos(theta1+theta2),   L2*cos(theta1+theta2) ];
end


%% Inverse Kinematics for 2R Manipulator
function [theta1, theta2] = inv_kin_2R(L1, L2, x, y)
    % Returns joint angles for a desired end-effector position (x, y)
    % Uses the elbow-up solution

    cos_theta2 = (x^2 + y^2 - L1^2 - L2^2) / (2*L1*L2);

    % Clamp to [-1, 1] to avoid numerical issues with acos
    cos_theta2 = max(-1, min(1, cos_theta2));

    theta2 = -acos(cos_theta2);  % elbow-up: negative solution

    k1 = L1 + L2*cos(theta2);
    k2 = L2*sin(theta2);

    theta1 = atan2(y, x) - atan2(k2, k1);
end


%% Main Script - Compute Jacobian along X-axis for 3 configurations
clc; clear; close all;

configs = [0.25, 0.75;   % Config 1
           0.50, 0.50;   % Config 2
           0.75, 0.25];  % Config 3

x_ranges = [0.5, 1.0;
            0.0, 1.0;
            0.5, 1.0];

fprintf('%-12s %-8s %-8s %-8s %-8s | %-30s | %-14s %-14s\n', ...
    'Config','L1','L2','x','y','Jacobian J','theta1(deg)','theta2(deg)');
fprintf('%s\n', repmat('-',1,105));

for c = 1:3
    L1 = configs(c,1);
    L2 = configs(c,2);
    x_start = x_ranges(c,1);
    x_end   = x_ranges(c,2);
    x_vals  = x_start:0.05:x_end;
    y = 0;

    fprintf('\n--- Configuration %d: L1=%.2f m, L2=%.2f m ---\n', c, L1, L2);

    for x = x_vals
        % Check reachability
        r = sqrt(x^2 + y^2);
        if r > (L1+L2) || r < abs(L1-L2)
            fprintf('  x=%.2f: UNREACHABLE\n', x);
            continue;
        end

        [theta1, theta2] = inv_kin_2R(L1, L2, x, y);
        J = jacobian_2R(L1, L2, theta1, theta2);

        fprintf('Config %d | L1=%.2f L2=%.2f | x=%.2f y=%.1f | ', c, L1, L2, x, y);
        fprintf('J = [%.4f  %.4f; %.4f  %.4f] | ', J(1,1), J(1,2), J(2,1), J(2,2));
        fprintf('theta1=%.2f  theta2=%.2f\n', rad2deg(theta1), rad2deg(theta2));

        % Compute and display JJ^T and its eigenvalues
        A = J * J';
        [V, D] = eig(A);
        eigenvalues = diag(D);

        fprintf('         JJ^T eigenvalues: lambda1=%.6f, lambda2=%.6f\n', ...
            eigenvalues(1), eigenvalues(2));
    end
end