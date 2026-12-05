function robot = buildRH3FRH5515()

%% ---- Parameters (meters) ----
L1 = 0.325;
L2 = 0.225;
z0 = 0.416;     % base offset
toolZ = -0.17;  % tool offset (downward)

robot = rigidBodyTree( ...
    'DataFormat','column', ...
    'MaxNumBodies',5);

%% ============================================================
%% Link 1 : Revolute (theta1)
b1 = rigidBody('link1');

j1 = rigidBodyJoint('joint1','revolute');
j1.JointAxis = [0 0 1];
setFixedTransform(j1, trvec2tform([0 0 z0]));
j1.PositionLimits = deg2rad([-360 360]);

b1.Joint = j1;
addBody(robot, b1, robot.BaseName);

%% ============================================================
%% Link 2 : Revolute (theta2)
b2 = rigidBody('link2');

j2 = rigidBodyJoint('joint2','revolute');
j2.JointAxis = [0 0 1];
setFixedTransform(j2, trvec2tform([L1 0 0]));
j2.PositionLimits = deg2rad([-145 145]);

b2.Joint = j2;
addBody(robot, b2, 'link1');

%% ============================================================
%% Link 3 : Revolute (theta3)
b3 = rigidBody('link3');

j3 = rigidBodyJoint('joint3','revolute');
j3.JointAxis = [0 0 1];
setFixedTransform(j3, trvec2tform([L2 0 0]));
j3.PositionLimits = deg2rad([-170 170]);

b3.Joint = j3;
addBody(robot, b3, 'link2');

%% ============================================================
%% Link 4 : Prismatic (d4)
b4 = rigidBody('link4');

j4 = rigidBodyJoint('joint4','prismatic');

% Vertical slide (downwards)
j4.JointAxis = [0 0 -1];
setFixedTransform(j4, eye(4));
j4.PositionLimits = [0 0.15];

b4.Joint = j4;
addBody(robot, b4, 'link3');

%% ============================================================
%% Tool frame
tool = rigidBody('tool');

jt = rigidBodyJoint('fixTool','fixed');
setFixedTransform(jt, trvec2tform([0 0 toolZ]));

tool.Joint = jt;
addBody(robot, tool, 'link4');

end