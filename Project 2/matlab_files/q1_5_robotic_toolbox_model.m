clear; clc; close all;

%% ---- Build robot model ----
robot = buildRH3FRH5515();

%% ---- Joint configuration ----
q = [ ...
    deg2rad(0);   % th1
    deg2rad(90);  % th2
    deg2rad(0);   % th3
    0           % d
];

%% ---- Visualize ----
figure;
show(robot, q, 'Frames','on', 'PreservePlot',false);
view(45,25);
axis equal;
grid on;

%% ---- Forward kinematics ----
T = getTransform(robot, q, 'tool', robot.BaseName);

p = T(1:3,4);
fprintf('EE position [m]: x=%.3f, y=%.3f, z=%.3f\n', ...
        p(1), p(2), p(3));
