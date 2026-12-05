%% Part d - Gravity Parallel to Rotation Axes (SCARA-like)
%% Uses same trajectory as part c, gravity terms set to zero

tau1_d = zeros(1,N);
tau2_d = zeros(1,N);

tau1_d_inertial    = zeros(1,N);
tau1_d_centrifugal = zeros(1,N);
tau1_d_coriolis    = zeros(1,N);
tau1_d_gravity     = zeros(1,N);

tau2_d_inertial    = zeros(1,N);
tau2_d_centrifugal = zeros(1,N);
tau2_d_coriolis    = zeros(1,N);
tau2_d_gravity     = zeros(1,N);

for k = 1:N
    c1k  = c1(k);  s1k  = s1(k);
    c2k  = c2(k);  s2k  = s2(k);
    c12k = c12(k); s12k = s12(k);

    dq1  = dth1dt(k); dq2  = dth2dt(k);
    ddq1 = ddth1(k);  ddq2 = ddth2(k);

    %% Inertia matrix (same as part c)
    M11 = Izz1 + Izz2 + m1*l1^2 + m2*L1^2 + m2*l2^2 + 2*m2*L1*l2*c2k;
    M12 = Izz2 + m2*l2^2 + m2*L1*l2*c2k;
    M22 = Izz2 + m2*l2^2;

    %% Inertial torques
    ti1 = M11*ddq1 + M12*ddq2;
    ti2 = M12*ddq1 + M22*ddq2;

    %% Centrifugal torques
    tc1 = -m2*L1*l2*s2k*dq2^2;
    tc2 =  m2*L1*l2*s2k*dq1^2;

    %% Coriolis torques
    tco1 = -2*m2*L1*l2*s2k*dq1*dq2;
    tco2 =  0;

    %% Gravity terms set to zero (gravity parallel to rotation axes)
    tg1 = 0;
    tg2 = 0;

    %% External force/torque contribution
    te1 = J11(k)*f3x + J21(k)*f3y + n3z;
    te2 = J12(k)*f3x + J22(k)*f3y + n3z;

    %% Total torques without gravity
    tau1_d(k) = ti1 + tc1 + tco1 + tg1 - te1;
    tau2_d(k) = ti2 + tc2 + tco2 + tg2 - te2;

    tau1_d_inertial(k)    = ti1;
    tau1_d_centrifugal(k) = tc1;
    tau1_d_coriolis(k)    = tco1;
    tau1_d_gravity(k)     = tg1;

    tau2_d_inertial(k)    = ti2;
    tau2_d_centrifugal(k) = tc2;
    tau2_d_coriolis(k)    = tco2;
    tau2_d_gravity(k)     = tg2;
end

%% Torque ratio (avoid division by zero)
eps_val = 1e-6;
ratio1 = tau1_d ./ (tau1 + eps_val);
ratio2 = tau2_d ./ (tau2 + eps_val);

%% Part d - EE kinematics are identical to part c (same trajectory)
%% but we replot them labeled for part d for completeness

%% Plot 1: EE Position - Part d
figure('Name','EE Position - Part d','NumberTitle','off')
subplot(2,1,1)
plot(t, x_ee, 'b', 'LineWidth', 1.5)
hold on
yline(x_end(1), 'r--', 'LineWidth', 1.2)
xlabel('Time (s)')
ylabel('x (m)')
title('End Effector Position - x (Part d)')
legend('x_{EE}','x_{target}')
grid on

subplot(2,1,2)
plot(t, y_ee, 'b', 'LineWidth', 1.5)
hold on
yline(x_end(2), 'r--', 'LineWidth', 1.2)
xlabel('Time (s)')
ylabel('y (m)')
title('End Effector Position - y (Part d)')
legend('y_{EE}','y_{target}')
grid on

%% Plot 2: EE Velocity - Part d
figure('Name','EE Velocity - Part d','NumberTitle','off')
subplot(2,1,1)
plot(t, vx_ee, 'b', 'LineWidth', 1.5)
xlabel('Time (s)')
ylabel('vx (m/s)')
title('End Effector Velocity - x (Part d)')
grid on

subplot(2,1,2)
plot(t, vy_ee, 'b', 'LineWidth', 1.5)
xlabel('Time (s)')
ylabel('vy (m/s)')
title('End Effector Velocity - y (Part d)')
grid on

%% Plot 3: EE Acceleration - Part d
figure('Name','EE Acceleration - Part d','NumberTitle','off')
subplot(2,1,1)
plot(t, ax_ee, 'b', 'LineWidth', 1.5)
xlabel('Time (s)')
ylabel('ax (m/s^2)')
title('End Effector Acceleration - x (Part d)')
grid on

subplot(2,1,2)
plot(t, ay_ee, 'b', 'LineWidth', 1.5)
xlabel('Time (s)')
ylabel('ay (m/s^2)')
title('End Effector Acceleration - y (Part d)')
grid on

%% Plot 4: Joint 1 Torque Components - No Gravity
figure('Name','Joint 1 Torque Components - No Gravity','NumberTitle','off')
subplot(5,1,1)
plot(t, tau1_d_inertial, 'b', 'LineWidth', 1.5)
ylabel('\tau (N\cdotm)'); title('Joint 1 - Inertial (No Gravity)')
grid on

subplot(5,1,2)
plot(t, tau1_d_centrifugal, 'r', 'LineWidth', 1.5)
ylabel('\tau (N\cdotm)'); title('Joint 1 - Centrifugal (No Gravity)')
grid on

subplot(5,1,3)
plot(t, tau1_d_coriolis, 'm', 'LineWidth', 1.5)
ylabel('\tau (N\cdotm)'); title('Joint 1 - Coriolis (No Gravity)')
grid on

subplot(5,1,4)
plot(t, tau1_d_gravity, 'g', 'LineWidth', 1.5)
ylabel('\tau (N\cdotm)'); title('Joint 1 - Gravity (No Gravity)')
grid on

subplot(5,1,5)
plot(t, tau1_d, 'k', 'LineWidth', 1.5)
xlabel('Time (s)'); ylabel('\tau (N\cdotm)'); title('Joint 1 - Total (No Gravity)')
grid on

%% Plot 5: Joint 2 Torque Components - No Gravity
figure('Name','Joint 2 Torque Components - No Gravity','NumberTitle','off')
subplot(5,1,1)
plot(t, tau2_d_inertial, 'b', 'LineWidth', 1.5)
ylabel('\tau (N\cdotm)'); title('Joint 2 - Inertial (No Gravity)')
grid on

subplot(5,1,2)
plot(t, tau2_d_centrifugal, 'r', 'LineWidth', 1.5)
ylabel('\tau (N\cdotm)'); title('Joint 2 - Centrifugal (No Gravity)')
grid on

subplot(5,1,3)
plot(t, tau2_d_coriolis, 'm', 'LineWidth', 1.5)
ylabel('\tau (N\cdotm)'); title('Joint 2 - Coriolis (No Gravity)')
grid on

subplot(5,1,4)
plot(t, tau2_d_gravity, 'g', 'LineWidth', 1.5)
ylabel('\tau (N\cdotm)'); title('Joint 2 - Gravity (No Gravity)')
grid on

subplot(5,1,5)
plot(t, tau2_d, 'k', 'LineWidth', 1.5)
xlabel('Time (s)'); ylabel('\tau (N\cdotm)'); title('Joint 2 - Total (No Gravity)')
grid on

%% Plot 6: Torque Comparison
figure('Name','Torque Comparison','NumberTitle','off')
subplot(2,1,1)
plot(t, tau1,   'b',  'LineWidth', 1.5)
hold on
plot(t, tau1_d, 'r--','LineWidth', 1.5)
xlabel('Time (s)'); ylabel('\tau (N\cdotm)')
title('Joint 1 Total Torque: With vs Without Gravity')
legend('With Gravity','Without Gravity')
grid on

subplot(2,1,2)
plot(t, tau2,   'b',  'LineWidth', 1.5)
hold on
plot(t, tau2_d, 'r--','LineWidth', 1.5)
xlabel('Time (s)'); ylabel('\tau (N\cdotm)')
title('Joint 2 Total Torque: With vs Without Gravity')
legend('With Gravity','Without Gravity')
grid on

%% Plot 7: Torque Ratio
figure('Name','Torque Ratio','NumberTitle','off')
subplot(2,1,1)
plot(t, ratio1, 'b', 'LineWidth', 1.5)
hold on
yline(1, 'r--', 'LineWidth', 1.2)
xlabel('Time (s)', 'Interpreter', 'latex')
ylabel('$\tau_1^{\mathrm{no\;grav}} / \tau_1^{\mathrm{with\;grav}}$', ...
    'Interpreter', 'latex')
title('Joint 1 Torque Ratio: Without Gravity / With Gravity', ...
    'Interpreter', 'latex')
legend('Ratio','Unity')
grid on

subplot(2,1,2)
plot(t, ratio2, 'b', 'LineWidth', 1.5)
hold on
yline(1, 'r--', 'LineWidth', 1.2)
xlabel('Time (s)', 'Interpreter', 'latex')
ylabel('$\tau_2^{\mathrm{no\;grav}} / \tau_2^{\mathrm{with\;grav}}$', ...
    'Interpreter', 'latex')
title('Joint 2 Torque Ratio: Without Gravity / With Gravity', ...
    'Interpreter', 'latex')
legend('Ratio','Unity')
grid on

%% Print summary
fprintf('\nPart d - No Gravity:\n')
fprintf('  tau1 max = %.4f N*m\n', max(abs(tau1_d)))
fprintf('  tau2 max = %.4f N*m\n', max(abs(tau2_d)))
fprintf('\nTorque ratio statistics:\n')
fprintf('  ratio1: mean = %.4f, min = %.4f, max = %.4f\n', ...
    mean(ratio1), min(ratio1), max(ratio1))
fprintf('  ratio2: mean = %.4f, min = %.4f, max = %.4f\n', ...
    mean(ratio2), min(ratio2), max(ratio2))