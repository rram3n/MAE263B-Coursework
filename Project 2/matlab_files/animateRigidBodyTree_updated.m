function animateRigidBodyTree_updated(robot, qTraj, toolName, path, ...
    pF, pPCB, corners, sizes, axisLim, speed, movie, filename, varargin)
% animateRigidBody
% Draw loop animation (FK -> joint positions -> plot)
%
% Requirements satisfied:
% - Drawing loop
% - Inside loop: forward kinematics -> joint positions (fx,fy,fz)
% - Plot base/manip/tool using your exact plot3 structure
% - Plot feeder + pcb + corners
% - Plot dotted trail of the trajectory

% Optional name-value args:
%   'ShowEEAxes'  (default true)  : draw end-effector {x,y,z} axes triad
%   'EEAxisScale' (default 0.05)  : axis triad length [m]
p = inputParser;
p.addParameter('ShowEEAxes', true, @(x)islogical(x) && isscalar(x));
p.addParameter('EEAxisScale', 0.05, @(x)isnumeric(x) && isscalar(x) && x>0);
p.parse(varargin{:});
showEEAxes = p.Results.ShowEEAxes;
eeAxisScale = p.Results.EEAxisScale;


% Normalize corners to 4x3
if isequal(size(corners), [3 4])
    corners = corners.';
elseif ~isequal(size(corners), [4 3])
    error('corners must be 4x3 or 3x4.');
end
pC1 = corners(1,:); pC2 = corners(2,:);
pC3 = corners(3,:); pC4 = corners(4,:);

px = path(1,:); py = path(2,:); pz = path(3,:);

h = 0;  % base height

% Bodies (to extract joint positions via FK)
bodyNames = robot.BodyNames;     % cell array
nBodies   = numel(bodyNames);

% We will build joint origin list as:
% base (0), then each body origin, then tool origin
% This gives fx length = nBodies+2
nPts = nBodies + 2;

% Movie
if movie == 1
    v = VideoWriter(filename + ".mp4", "MPEG-4");
    open(v);
end

fig = figure('Color','w');

% Pre-plot dotted desired trajectory ONCE (will redraw each frame anyway after cla)
% We’ll replot it each frame to keep it simple and deterministic.
for i = 1:speed:(size(qTraj,2)-1)

    q = qTraj(:,i);

    % ---- Forward kinematics -> joint positions ----
    [fx, fy, fz] = jointPositionsFromRBT(robot, q, toolName);
    % ---- Clear frame ----
    clf(fig);
    ax = axes('Parent',fig);
    hold(ax,'on'); grid(ax,'on'); axis(ax,'equal');
    xlabel(ax,'x [m]'); ylabel(ax,'y [m]'); zlabel(ax,'z [m]');
    axis(ax, axisLim);
    view(ax,40,30);

    % ---- Dotted trail of the desired trajectory ----
    plot3(ax, px, py, pz, 'b:', 'LineWidth', 1.5);

    % ---- World: feeder + PCB + corners + rectangles ----
    drawWorld(ax, pF, pPCB, pC1,pC2,pC3,pC4, sizes);

    % ---- Robot drawing using your exact structure ----
    %% Base
    plot3(ax, [0 fx(1)], [0 fy(1)], [-h fz(1)], 'k', 'LineWidth', 8);

    %% Manipulator
    plot3(ax, fx(1:end-1), fy(1:end-1), fz(1:end-1), 'k', 'LineWidth', 4);

    %% Tool
    plot3(ax, fx(end-1:end), fy(end-1:end), fz(end-1:end), 'm-', 'LineWidth', 3);

    % Optional: mark current tool tip
    plot3(ax, fx(end), fy(end), fz(end), 'mo', 'MarkerFaceColor','m', 'MarkerSize',5);

    % ---- End-effector axes triad (tool frame) ----
    if showEEAxes
        Tt = getTransform(robot, q, toolName, robot.BaseName);
        p0 = Tt(1:3,4);
        R  = Tt(1:3,1:3);
        ex = R(:,1) * eeAxisScale;
        ey = R(:,2) * eeAxisScale;
        ez = R(:,3) * eeAxisScale;
        quiver3(ax, p0(1),p0(2),p0(3), ex(1),ex(2),ex(3), 0, 'r', 'LineWidth', 2, 'MaxHeadSize', 0.6);
        quiver3(ax, p0(1),p0(2),p0(3), ey(1),ey(2),ey(3), 0, 'g', 'LineWidth', 2, 'MaxHeadSize', 0.6);
        quiver3(ax, p0(1),p0(2),p0(3), ez(1),ez(2),ez(3), 0, 'b', 'LineWidth', 2, 'MaxHeadSize', 0.6);
    end


    drawnow;

    if movie == 1
        frame = getframe(fig);
        writeVideo(v, frame);
    end
end

if movie == 1
    close(v);
    fprintf('Video saved as %s.mp4\n', filename);
end

end

%% ===================== FK helper: get joint positions =====================
function [fx, fy, fz] = jointPositionsFromRBT(robot, q, toolName)
% Returns arrays fx,fy,fz of joint origins along kinematic chain:
% [base, link1 origin, link2 origin, ..., linkN origin, tool origin]
%
% Uses getTransform() (forward kinematics) per body.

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

%% ===================== world drawing helpers =====================
function drawWorld(ax, pF, pPCB, pC1,pC2,pC3,pC4, sizes)

plot3(ax, pF(1),   pF(2),   pF(3),   'bo', 'MarkerFaceColor','b', 'MarkerSize',6);
plot3(ax, pPCB(1), pPCB(2), pPCB(3), 'ko', 'MarkerFaceColor','k', 'MarkerSize',6);
plot3(ax, pC1(1),  pC1(2),  pC1(3),  'ro', 'MarkerFaceColor','r', 'MarkerSize',6);
plot3(ax, pC2(1),  pC2(2),  pC2(3),  'ro', 'MarkerFaceColor','r', 'MarkerSize',6);
plot3(ax, pC3(1),  pC3(2),  pC3(3),  'ro', 'MarkerFaceColor','r', 'MarkerSize',6);
plot3(ax, pC4(1),  pC4(2),  pC4(3),  'ro', 'MarkerFaceColor','r', 'MarkerSize',6);

text(ax, pF(1),   pF(2),   pF(3),   '  Feeder', 'Color','b', 'FontSize',10);
text(ax, pPCB(1), pPCB(2), pPCB(3), '  PCB',    'Color','k', 'FontSize',10);

drawSquare3D(ax, pF,   sizes.feed, 'b-', 2);
drawSquare3D(ax, pPCB, sizes.pcb,  'k--', 2);
drawSquare3D(ax, pC1,  sizes.chip, 'r:', 2);
drawSquare3D(ax, pC2,  sizes.chip, 'r:', 2);
drawSquare3D(ax, pC3,  sizes.chip, 'r:', 2);
drawSquare3D(ax, pC4,  sizes.chip, 'r:', 2);

end

function drawSquare3D(ax, c, side, lineSpec, lw)
x=c(1); y=c(2); z=c(3); h=side/2;
X=[x-h x+h x+h x-h x-h];
Y=[y-h y-h y+h y+h y-h];
Z=z*ones(size(X));
plot3(ax, X,Y,Z, lineSpec, 'LineWidth',lw);
end
