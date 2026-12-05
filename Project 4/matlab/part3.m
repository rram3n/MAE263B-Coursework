%% Part 3 — Arm Optimization (Brute Force)
% MAE 163B/263B - Project 4, Part 3
% Workspace: 140mm x 100mm, 15x11 = 165 points
% L1, L2 range: 0 to 500mm in steps of 10mm

clc; clear; close all;

%% ══════════════════════════════════════════════════════════════════════════════
DO_PLOT = 0;
DO_SAVE = 0;
%% ══════════════════════════════════════════════════════════════════════════════

save_folder = 'part3_plots';
if DO_SAVE && ~exist(save_folder,'dir'), mkdir(save_folder); end
if ~DO_PLOT, set(0,'DefaultFigureVisible','off'); end

%% ── Workspace definition (from figure: 140mm x 100mm, 15x11 points) ─────────
% The workspace spans:
%   X: 200mm to 340mm  (offset 200mm from base, width 140mm, 15 points)
%   Y: 0mm   to 100mm  (height 100mm, 11 points)
% Based on figure: base is at origin, workspace starts 200mm away

x_ws_mm = linspace(200, 340, 15);   % 15 points along x  (mm)
y_ws_mm = linspace(-50,   50, 11);   % 11 points along y  (mm)
n_pts   = 15 * 11;                  % 165 total workspace points

% Build full grid of workspace points
[X_ws, Y_ws] = meshgrid(x_ws_mm, y_ws_mm);
X_ws_vec = X_ws(:);   % 165×1
Y_ws_vec = Y_ws(:);   % 165×1

%% ── Brute force L1, L2 combinations ─────────────────────────────────────────
L_range_mm = 10 : 10 : 500;   % 0 excluded (zero length invalid)
n_L        = length(L_range_mm);

fprintf('Brute force over %d x %d = %d combinations...\n', n_L, n_L, n_L^2);

% Storage
C_grid = nan(n_L, n_L);   % Goal function value for each (L1, L2) pair

%% ── Main brute force loop ────────────────────────────────────────────────────
for i = 1:n_L
    L1_mm = L_range_mm(i);
    L1    = L1_mm / 1000;   % convert to metres for Jacobian

    for j = 1:n_L
        L2_mm = L_range_mm(j);
        L2    = L2_mm / 1000;

        % ── Step 1: Check if this (L1,L2) can reach ALL 165 workspace points ──
        can_reach_all = true;

        for k = 1:n_pts
            x_mm = X_ws_vec(k);
            y_mm = Y_ws_vec(k);
            x    = x_mm / 1000;
            y    = y_mm / 1000;
            r    = sqrt(x^2 + y^2);

            if r > (L1+L2) || r < abs(L1-L2)
                can_reach_all = false;
                break
            end
        end

        if ~can_reach_all
            continue   % skip — leave as NaN
        end

        % ── Step 2: Compute kappa_i at each workspace point ───────────────────
        kappa = zeros(n_pts, 1);

        for k = 1:n_pts
            x = X_ws_vec(k) / 1000;
            y = Y_ws_vec(k) / 1000;

            [theta1, theta2] = inv_kin_2R(L1, L2, x, y);
            J    = jacobian_2R(L1, L2, theta1, theta2);
            A    = J * J';

            eigvals  = sort(eig(A), 'ascend');   % [lambda_min, lambda_max]
            lam_min  = eigvals(1);
            lam_max  = eigvals(2);

            if lam_max > 1e-12 && lam_min > 1e-12
                kappa(k) = sqrt(lam_min) / sqrt(lam_max);   % kappa_i = 1/mu1
            else
                kappa(k) = 0;   % singular point
            end
        end

        % ── Step 3: Compute Goal function C ───────────────────────────────────
        % C = (sum(kappa_i) * kappa_min) / (L1^3 + L2^3)
        sum_kappa  = sum(kappa);
        kappa_min  = min(kappa);
        denom      = L1^3 + L2^3;

        if denom > 0
            C_grid(i, j) = (sum_kappa * kappa_min) / denom;
        end
    end
end

fprintf('Done.\n\n');

%% ── Find optimal and worst (L1, L2) ─────────────────────────────────────────
% Optimal = maximum C
[C_max, idx_max]    = max(C_grid(:));
[i_opt, j_opt]      = ind2sub([n_L n_L], idx_max);
L1_opt_mm           = L_range_mm(i_opt);
L2_opt_mm           = L_range_mm(j_opt);

% Worst valid = minimum non-NaN C
C_valid             = C_grid;
C_valid(isnan(C_grid)) = inf;
[C_min, idx_min]    = min(C_valid(:));
[i_wst, j_wst]      = ind2sub([n_L n_L], idx_min);
L1_wst_mm           = L_range_mm(i_wst);
L2_wst_mm           = L_range_mm(j_wst);

fprintf('=== OPTIMIZATION RESULTS ===\n');
fprintf('Optimal  L1 = %3d mm,  L2 = %3d mm  →  C = %.6f\n', ...
        L1_opt_mm, L2_opt_mm, C_max);
fprintf('Worst    L1 = %3d mm,  L2 = %3d mm  →  C = %.6f\n', ...
        L1_wst_mm, L2_wst_mm, C_min);
fprintf('Invalid (unreachable) combinations: %d / %d\n', ...
        sum(isnan(C_grid(:))), n_L^2);

%% ── PLOT 1: Goal function C as surface ───────────────────────────────────────
[L1_grid, L2_grid] = meshgrid(L_range_mm, L_range_mm);

fig1 = figure('Name','Goal Function C','NumberTitle','off', ...
              'Position',[100 100 1000 700]);
surf(L1_grid, L2_grid, C_grid', 'EdgeColor','none');
colormap(jet); cb = colorbar;
cb.Label.String = 'C';
cb.Label.FontSize = 11;
hold on;

% Mark optimal point
plot3(L1_opt_mm, L2_opt_mm, C_max, 'k*', 'MarkerSize', 15, 'LineWidth', 2);
text(L1_opt_mm+5, L2_opt_mm+5, C_max, ...
     sprintf('Optimal\nL1=%dmm\nL2=%dmm', L1_opt_mm, L2_opt_mm), ...
     'FontSize', 9, 'FontWeight', 'bold');

xlabel('L1 (mm)', 'FontSize', 12);
ylabel('L2 (mm)', 'FontSize', 12);
zlabel('Goal Function  C', 'FontSize', 12);
title({'Part 3 — Goal Function C vs L1, L2', ...
       sprintf('Optimal: L1=%d mm, L2=%d mm  (C=%.4f)', ...
               L1_opt_mm, L2_opt_mm, C_max)}, 'FontSize', 13);
view(45, 30); grid on; box on;
hold off

save_fig(fig1, save_folder, 'Part3a_GoalFunction_C', DO_SAVE);

%% ── PLOT 2: Goal function as filled contour (top view) ───────────────────────
fig2 = figure('Name','Goal Function Contour','NumberTitle','off', ...
              'Position',[120 120 900 700]);
contourf(L1_grid, L2_grid, C_grid', 40, 'LineColor','none');
colormap(jet); colorbar;
hold on;
plot(L1_opt_mm, L2_opt_mm, 'k*', 'MarkerSize', 15, 'LineWidth', 2);
text(L1_opt_mm+5, L2_opt_mm+5, ...
     sprintf('Optimal\nL1=%dmm, L2=%dmm', L1_opt_mm, L2_opt_mm), ...
     'FontSize', 9, 'FontWeight','bold');
xlabel('L1 (mm)', 'FontSize', 12);
ylabel('L2 (mm)', 'FontSize', 12);
title({'Part 3 — Goal Function C  (top view)', ...
       sprintf('Optimal: L1=%d mm, L2=%d mm  (C=%.4f)', ...
               L1_opt_mm, L2_opt_mm, C_max)}, 'FontSize', 13);
axis equal; grid on; box on;
hold off

save_fig(fig2, save_folder, 'Part3a_GoalFunction_Contour', DO_SAVE);

%% ── PLOT 3: kappa_i across workspace — OPTIMAL configuration ────────────────
plot_kappa_workspace(L1_opt_mm, L2_opt_mm, X_ws, Y_ws, ...
                     x_ws_mm, y_ws_mm, ...
                     'OPTIMAL', save_folder, DO_SAVE);

%% ── PLOT 4: kappa_i across workspace — WORST configuration ──────────────────
plot_kappa_workspace(L1_wst_mm, L2_wst_mm, X_ws, Y_ws, ...
                     x_ws_mm, y_ws_mm, ...
                     'WORST', save_folder, DO_SAVE);

fprintf('\n✓  Done.  DO_PLOT=%d  DO_SAVE=%d\n', DO_PLOT, DO_SAVE);
if DO_SAVE, fprintf('   Figures saved to: %s/\n', save_folder); end
set(0,'DefaultFigureVisible','on');

%% ══════════════════════════════════════════════════════════════════════════════
%% LOCAL FUNCTIONS
%% ══════════════════════════════════════════════════════════════════════════════

function J = jacobian_2R(L1, L2, theta1, theta2)
    J = [ -L1*sin(theta1) - L2*sin(theta1+theta2), -L2*sin(theta1+theta2);
           L1*cos(theta1) + L2*cos(theta1+theta2),  L2*cos(theta1+theta2) ];
end

function [theta1, theta2] = inv_kin_2R(L1, L2, x, y)
    cos_t2 = (x^2 + y^2 - L1^2 - L2^2) / (2*L1*L2);
    cos_t2 = max(-1, min(1, cos_t2));
    theta2 = -acos(cos_t2);
    k1     = L1 + L2*cos(theta2);
    k2     = L2*sin(theta2);
    theta1 = atan2(y,x) - atan2(k2,k1);
end

function plot_kappa_workspace(L1_mm, L2_mm, X_ws, Y_ws, ...
                               x_ws_mm, y_ws_mm, label, save_folder, DO_SAVE)
    L1   = L1_mm / 1000;
    L2   = L2_mm / 1000;
    n_x  = length(x_ws_mm);
    n_y  = length(y_ws_mm);

    KAPPA = zeros(n_y, n_x);

    for row = 1:n_y
        for col = 1:n_x
            x = X_ws(row, col) / 1000;
            y = Y_ws(row, col) / 1000;

            [theta1, theta2] = inv_kin_2R(L1, L2, x, y);
            J    = jacobian_2R(L1, L2, theta1, theta2);
            A    = J * J';

            eigvals = sort(eig(A), 'ascend');
            lam_min = eigvals(1);
            lam_max = eigvals(2);

            if lam_max > 1e-12 && lam_min > 1e-12
                KAPPA(row, col) = sqrt(lam_min) / sqrt(lam_max);
            else
                KAPPA(row, col) = 0;
            end
        end
    end

    fig = figure('Name', sprintf('Kappa — %s', label), ...
                 'NumberTitle','off', 'Position',[150 150 900 600]);
    surf(X_ws, Y_ws, KAPPA, 'EdgeColor','k', 'EdgeAlpha', 0.3);
    colormap(jet); cb = colorbar;
    cb.Label.String = '\kappa_i = \surd\lambda_{min}/\surd\lambda_{max}';

    xlabel('X  (mm)', 'FontSize', 12);
    ylabel('Y  (mm)', 'FontSize', 12);
    zlabel('\kappa_i', 'FontSize', 12);
    title({sprintf('\\kappa_i across workspace — %s configuration', label), ...
           sprintf('L1 = %d mm,  L2 = %d mm', L1_mm, L2_mm)}, 'FontSize', 13);
    zlim([0 1]); view(30, 35); grid on; box on;

    save_fig(fig, save_folder, sprintf('Part3d_kappa_%s_L1%d_L2%d', ...
             label, L1_mm, L2_mm), DO_SAVE);
end

function save_fig(fig, save_folder, filename, do_save)
    if do_save
        fname = fullfile(save_folder, [filename '.png']);
        exportgraphics(fig, fname, 'Resolution', 200);
        fprintf('  Saved → %s\n', fname);
    else
        fprintf('  [DO_SAVE=OFF] skipped: %s\n', filename);
    end
end