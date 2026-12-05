%% Question 2 - Tensor of Inertia of Robotic Link
%% Geometry from Figure 2 (all dimensions in meters)

%% Body A - Hollow rectangular box (box minus cylinder)
%% Box dimensions
wA = 0.1;   % width  (x)
lA = 0.1;   % length (y)
hA = 0.1;   % height (z)

%% Cylindrical hole in Body A
rA  = 0.02; % radius of hole
hcA = hA;   % hole goes full height

%% Material (aluminum)
rho = 2710;

%% Masses
mA_box = rho * wA * lA * hA;
mA_cyl = rho * pi * rA^2 * hcA;
mA     = mA_box - mA_cyl;

%% CM of Body A at its own geometric center (frame A origin)
%% Inertia of box at its own CM
IA_box = (mA_box/12) * ...
    diag([hA^2 + lA^2, wA^2 + hA^2, lA^2 + wA^2]);

%% Inertia of cylindrical hole at its own CM
%% Cylinder axis along z
IA_cyl = diag([ (1/12)*mA_cyl*(3*rA^2 + hcA^2), ...
                (1/12)*mA_cyl*(3*rA^2 + hcA^2), ...
                (1/2)*mA_cyl*rA^2 ]);

%% Inertia of Body A at its own CM (subtraction)
IA_cm = IA_box - IA_cyl;

fprintf('=== Body A ===\n')
fprintf('Mass: %.4f kg\n', mA)
fprintf('Inertia at Body A CM:\n')
disp(IA_cm)

%% Body B - Solid cylinder along x-axis (the link shaft)
rB  = 0.02;  % radius
hB  = 0.8;   % length along x

mB = rho * pi * rB^2 * hB;

%% Cylinder axis along x, so:
%% Ixx = (1/2)*m*r^2  (axial)
%% Iyy = Izz = (1/12)*m*(3r^2 + h^2)  (transverse)
IB_cm = diag([ (1/2)*mB*rB^2, ...
               (1/12)*mB*(3*rB^2 + hB^2), ...
               (1/12)*mB*(3*rB^2 + hB^2) ]);

fprintf('=== Body B ===\n')
fprintf('Mass: %.4f kg\n', mB)
fprintf('Inertia at Body B CM:\n')
disp(IB_cm)

%% Body C - Angled hollow box (box minus cylinder), rotated 45 deg about x
wC  = 0.1;
lC  = 0.1;
hC  = 0.1;
rC  = 0.02;
hcC = hC;
alpha = 45 * pi/180;  % rotation angle about x-axis

mC_box = rho * wC * lC * hC;
mC_cyl = rho * pi * rC^2 * hcC;
mC     = mC_box - mC_cyl;

%% Inertia of Body C box at its own CM (before rotation)
IC_box = (mC_box/12) * ...
    diag([hC^2 + lC^2, wC^2 + hC^2, lC^2 + wC^2]);

%% Inertia of cylindrical hole in Body C at its own CM (before rotation)
%% Hole axis along z of body C frame
IC_cyl = diag([ (1/12)*mC_cyl*(3*rC^2 + hcC^2), ...
                (1/12)*mC_cyl*(3*rC^2 + hcC^2), ...
                (1/2)*mC_cyl*rC^2 ]);

%% Inertia of Body C at its own CM before rotation
IC_cm_local = IC_box - IC_cyl;

%% Rotation matrix about x-axis by -alpha (Body C is tilted)
Rx = [1,          0,           0; ...
      0,  cos(alpha), -sin(alpha); ...
      0,  sin(alpha),  cos(alpha)];

%% Rotate inertia tensor to link CM frame: I_A = R * I_B * R^T
IC_cm = Rx * IC_cm_local * Rx';

fprintf('=== Body C ===\n')
fprintf('Mass: %.4f kg\n', mC)
fprintf('Inertia at Body C CM (after rotation):\n')
disp(IC_cm)

%% Total mass and CM location of entire link
m_total = mA + mB + mC;

%% CM positions of each body relative to frame i origin
%% (read from Figure 2)
%% Body A: at x = 0,   y = 0,   z = 0   (at joint origin)
%% Body B: at x = 0.4, y = 0,   z = 0   (center of shaft)
%% Body C: at x = 0.8, y = 0,   z = 0   (far end, before rotation)
pA = [0;    0; 0];
pB = [0.4;  0; 0];
pC = [0.8;  0; 0];

%% CM of entire link
p_cm = (mA*pA + mB*pB + mC*pC) / m_total;

fprintf('=== Link CM ===\n')
fprintf('Total mass: %.4f kg\n', m_total)
fprintf('CM location (m): [%.4f, %.4f, %.4f]\n', p_cm(1), p_cm(2), p_cm(3))

%% Translate each body inertia to link CM using parallel axis theorem
%% A I = C I + m * [( P.P )*I3 - P x P]
%% where P is vector from body CM to link CM

dA = p_cm - pA;
dB = p_cm - pB;
dC = p_cm - pC;

IA_link = parallel_axis(IA_cm, mA, dA);
IB_link = parallel_axis(IB_cm, mB, dB);
IC_link = parallel_axis(IC_cm, mC, dC);

%% Total inertia tensor at link CM, axes parallel to frame i
I_total = IA_link + IB_link + IC_link;

fprintf('=== Total Inertia Tensor at Link CM (axes parallel to frame i) ===\n')
disp(I_total)
fprintf('Ixx = %.6f kg*m^2\n', I_total(1,1))
fprintf('Iyy = %.6f kg*m^2\n', I_total(2,2))
fprintf('Izz = %.6f kg*m^2\n', I_total(3,3))
fprintf('Ixy = %.6f kg*m^2\n', I_total(1,2))
fprintf('Ixz = %.6f kg*m^2\n', I_total(1,3))
fprintf('Iyz = %.6f kg*m^2\n', I_total(2,3))

%% Helper function
function I_new = parallel_axis(I_cm, m, d)
% Translate inertia tensor from body CM to new point
% d = vector from body CM to new point
% A I = C I + m * [( d.d )*I3 - d*d^T]
I_new = I_cm + m * (dot(d,d)*eye(3) - d*d');
end