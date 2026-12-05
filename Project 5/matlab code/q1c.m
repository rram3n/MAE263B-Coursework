%% MAE263B Project 5 - Part C
%% Link Properties
rho = 2710;
r_o = 0.05;
r_i = 0.045;
L = 0.5;
m = rho * pi * (r_o^2 - r_i^2) * L;
l = L/2;

Izz = m/12 * (3*(r_o^2 + r_i^2) + L^2);

L1 = L; L2 = L;
m1 = m; m2 = m;
l1 = l; l2 = l;
Izz1 = Izz; Izz2 = Izz;
g = 9.81;

%% External loads
f3x = -10;
f3y = 0;
n3z = 10;

%% Part c.i - Trajectory Design
x_start = [0.1; 0];
x_end   = [0.9; 0];
T = 4;
N = 1000;
t = linspace(0, T, N);

%% Inverse Kinematics
ik = @(x, y, sgn) deal( ...
    atan2(y,x) - atan2(L2*sgn*sqrt(1-((x^2+y^2-L1^2-L2^2)/(2*L1*L2))^2), ...
    L1 + L2*(x^2+y^2-L1^2-L2^2)/(2*L1*L2)), ...
    atan2(sgn*sqrt(1-((x^2+y^2-L1^2-L2^2)/(2*L1*L2))^2), ...
    (x^2+y^2-L1^2-L2^2)/(2*L1*L2)) );

[th1_s, th2_s] = ik(x_start(1), x_start(2), 1);
[th1_e, th2_e] = ik(x_end(1),   x_end(2),   1);

%% Cubic Polynomial Trajectory
% theta(t)    = a0 + a2*t^2 + a3*t^3
% thetadot(t) = 2*a2*t + 3*a3*t^2
% BCs: theta(0)=th_s, theta(T)=th_e, thetadot(0)=0, thetadot(T)=0
% => a0=th_s, a2=3*dth/T^2, a3=-2*dth/T^3

dth1 = th1_e - th1_s;
dth2 = th2_e - th2_s;

th1    =  th1_s + 3*(dth1/T^2)*t.^2    - 2*(dth1/T^3)*t.^3;
th2    =  th2_s + 3*(dth2/T^2)*t.^2    - 2*(dth2/T^3)*t.^3;
dth1dt =          6*(dth1/T^2)*t        - 6*(dth1/T^3)*t.^2;
dth2dt =          6*(dth2/T^2)*t        - 6*(dth2/T^3)*t.^2;
ddth1  =          6*(dth1/T^2)          - 12*(dth1/T^3)*t;
ddth2  =          6*(dth2/T^2)          - 12*(dth2/T^3)*t;

%% Forward Kinematics and EE Kinematics
c1   = cos(th1);   s1   = sin(th1);
c2   = cos(th2);   s2   = sin(th2);
c12  = cos(th1+th2); s12 = sin(th1+th2);

x_ee = L1*c1 + L2*c12;
y_ee = L1*s1 + L2*s12;

%% Jacobian and EE velocity/acceleration
J11 = -(L1*s1 + L2*s12);
J12 = -L2*s12;
J21 =   L1*c1 + L2*c12;
J22 =   L2*c12;

vx_ee = J11.*dth1dt + J12.*dth2dt;
vy_ee = J21.*dth1dt + J22.*dth2dt;

dJ11dt = -(L1*c1.*dth1dt + L2*c12.*(dth1dt+dth2dt));
dJ12dt = -L2*c12.*(dth1dt+dth2dt);
dJ21dt = -(L1*s1.*dth1dt + L2*s12.*(dth1dt+dth2dt));
dJ22dt = -L2*s12.*(dth1dt+dth2dt);

ax_ee = J11.*ddth1 + J12.*ddth2 + dJ11dt.*dth1dt + dJ12dt.*dth2dt;
ay_ee = J21.*ddth1 + J22.*ddth2 + dJ21dt.*dth1dt + dJ22dt.*dth2dt;

%% Part c.ii - Joint Torques
tau1 = zeros(1,N);
tau2 = zeros(1,N);

tau1_inertial    = zeros(1,N);
tau1_centrifugal = zeros(1,N);
tau1_coriolis    = zeros(1,N);
tau1_gravity     = zeros(1,N);
tau1_ext         = zeros(1,N);

tau2_inertial    = zeros(1,N);
tau2_centrifugal = zeros(1,N);
tau2_coriolis    = zeros(1,N);
tau2_gravity     = zeros(1,N);
tau2_ext         = zeros(1,N);

for k = 1:N
    c1k  = c1(k);  s1k  = s1(k);
    c2k  = c2(k);  s2k  = s2(k);
    c12k = c12(k); s12k = s12(k);

    dq1 = dth1dt(k); dq2 = dth2dt(k);
    ddq1 = ddth1(k); ddq2 = ddth2(k);

    %% Inertia matrix
    M11 = Izz1 + Izz2 + m1*l1^2 + m2*L1^2 + m2*l2^2 + 2*m2*L1*l2*c2k;
    M12 = Izz2 + m2*l2^2 + m2*L1*l2*c2k;
    M22 = Izz2 + m2*l2^2;

    %% Inertial torques
    ti1 = M11*ddq1 + M12*ddq2;
    ti2 = M12*ddq1 + M22*ddq2;

    %% Centrifugal torques (proportional to dq^2)
    tc1 = -m2*L1*l2*s2k*dq2^2;
    tc2 =  m2*L1*l2*s2k*dq1^2;

    %% Coriolis torques (proportional to dq1*dq2)
    tco1 = -2*m2*L1*l2*s2k*dq1*dq2;
    tco2 =  0;

    %% Gravity torques
    tg1 = (m1*l1 + m2*L1)*g*c1k + m2*l2*g*c12k;
    tg2 =  m2*l2*g*c12k;

    %% External force/torque contribution (JT * Fext)
    % J^T * [f3x; f3y; n3z]
    te1 = J11(k)*f3x + J21(k)*f3y + n3z;
    te2 = J12(k)*f3x + J22(k)*f3y + n3z;

    %% Total torques (subtract external since JT*Fext is what environment provides)
    tau1(k) = ti1 + tc1 + tco1 + tg1 - te1;
    tau2(k) = ti2 + tc2 + tco2 + tg2 - te2;

    tau1_inertial(k)    = ti1;
    tau1_centrifugal(k) = tc1;
    tau1_coriolis(k)    = tco1;
    tau1_gravity(k)     = tg1;
    tau1_ext(k)         = te1;

    tau2_inertial(k)    = ti2;
    tau2_centrifugal(k) = tc2;
    tau2_coriolis(k)    = tco2;
    tau2_gravity(k)     = tg2;
    tau2_ext(k)         = te2;
end

%% Part c.iii - Plots

%% Plot 1: EE Position
figure('Name','EE Position','NumberTitle','off')
subplot(2,1,1)
plot(t, x_ee, 'b', 'LineWidth', 1.5)
hold on
plot(t, x_end(1)*ones(size(t)), 'r--')
xlabel('Time (s)'); ylabel('x (m)')
title('End Effector Position - x')
legend('x_{EE}','x_{target}')
grid on

subplot(2,1,2)
plot(t, y_ee, 'b', 'LineWidth', 1.5)
hold on
plot(t, x_end(2)*ones(size(t)), 'r--')
xlabel('Time (s)'); ylabel('y (m)')
title('End Effector Position - y')
legend('y_{EE}','y_{target}')
grid on

%% Plot 2: EE Velocity
figure('Name','EE Velocity','NumberTitle','off')
subplot(2,1,1)
plot(t, vx_ee, 'b', 'LineWidth', 1.5)
xlabel('Time (s)'); ylabel('vx (m/s)')
title('End Effector Velocity - x')
grid on

subplot(2,1,2)
plot(t, vy_ee, 'b', 'LineWidth', 1.5)
xlabel('Time (s)'); ylabel('vy (m/s)')
title('End Effector Velocity - y')
grid on

%% Plot 3: EE Acceleration
figure('Name','EE Acceleration','NumberTitle','off')
subplot(2,1,1)
plot(t, ax_ee, 'b', 'LineWidth', 1.5)
xlabel('Time (s)'); ylabel('ax (m/s^2)')
title('End Effector Acceleration - x')
grid on

subplot(2,1,2)
plot(t, ay_ee, 'b', 'LineWidth', 1.5)
xlabel('Time (s)'); ylabel('ay (m/s^2)')
title('End Effector Acceleration - y')
grid on

%% Plot 4: Joint 1 Torque Components
figure('Name','Joint 1 Torque Components','NumberTitle','off')
subplot(5,1,1)
plot(t, tau1_inertial, 'b', 'LineWidth', 1.5)
ylabel('\tau (N\cdotm)'); title('Joint 1 - Inertial')
grid on

subplot(5,1,2)
plot(t, tau1_centrifugal, 'r', 'LineWidth', 1.5)
ylabel('\tau (N\cdotm)'); title('Joint 1 - Centrifugal')
grid on

subplot(5,1,3)
plot(t, tau1_coriolis, 'm', 'LineWidth', 1.5)
ylabel('\tau (N\cdotm)'); title('Joint 1 - Coriolis')
grid on

subplot(5,1,4)
plot(t, tau1_gravity, 'g', 'LineWidth', 1.5)
ylabel('\tau (N\cdotm)'); title('Joint 1 - Gravity')
grid on

subplot(5,1,5)
plot(t, tau1, 'k', 'LineWidth', 1.5)
xlabel('Time (s)'); ylabel('\tau (N\cdotm)'); title('Joint 1 - Total')
grid on

%% Plot 5: Joint 2 Torque Components
figure('Name','Joint 2 Torque Components','NumberTitle','off')
subplot(5,1,1)
plot(t, tau2_inertial, 'b', 'LineWidth', 1.5)
ylabel('\tau (N\cdotm)'); title('Joint 2 - Inertial')
grid on

subplot(5,1,2)
plot(t, tau2_centrifugal, 'r', 'LineWidth', 1.5)
ylabel('\tau (N\cdotm)'); title('Joint 2 - Centrifugal')
grid on

subplot(5,1,3)
plot(t, tau2_coriolis, 'm', 'LineWidth', 1.5)
ylabel('\tau (N\cdotm)'); title('Joint 2 - Coriolis')
grid on

subplot(5,1,4)
plot(t, tau2_gravity, 'g', 'LineWidth', 1.5)
ylabel('\tau (N\cdotm)'); title('Joint 2 - Gravity')
grid on

subplot(5,1,5)
plot(t, tau2, 'k', 'LineWidth', 1.5)
xlabel('Time (s)'); ylabel('\tau (N\cdotm)'); title('Joint 2 - Total')
grid on

%% Print summary
fprintf('Link properties:\n')
fprintf('  Mass:        %.4f kg\n', m)
fprintf('  Izz:         %.6f kg*m^2\n', Izz)
fprintf('  CM location: %.4f m\n', l)
fprintf('\nJoint angles (deg):\n')
fprintf('  Start: th1 = %.2f, th2 = %.2f\n', rad2deg(th1_s), rad2deg(th2_s))
fprintf('  End:   th1 = %.2f, th2 = %.2f\n', rad2deg(th1_e), rad2deg(th2_e))
fprintf('\nPeak torques:\n')
fprintf('  tau1 max = %.4f N*m\n', max(abs(tau1)))
fprintf('  tau2 max = %.4f N*m\n', max(abs(tau2)))