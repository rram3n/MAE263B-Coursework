%% Performance Indexes Analysis
% MAE 163B/263B - Project 4, Part 2a

clc; clear; close all;

%% ══════════════════════════════════════════════════════════════════════════════
DO_PLOT = 0;   % 1 = show figures,   0 = suppress all figure windows
DO_SAVE = 0;   % 1 = save PNG files, 0 = do not save
%% ══════════════════════════════════════════════════════════════════════════════

if ~DO_PLOT, set(0,'DefaultFigureVisible','off'); end

save_folder = 'part2_plots';
if DO_SAVE && ~exist(save_folder,'dir'), mkdir(save_folder); end

%% ── Configuration table (1-20) ───────────────────────────────────────────────
L1_all = [0.05 0.10 0.15 0.20 0.25 0.30 0.35 0.40 0.45 0.50 ...
          0.55 0.60 0.65 0.70 0.75 0.80 0.85 0.90 0.95];
L2_all = 1 - L1_all;
n_configs = length(L1_all);

x_inc    = 0.01;
x_common = 0 : x_inc : 1.0;   % 101 points — X axis
n_x      = length(x_common);

%% ── Pre-allocate matrices (configs × x_points) ───────────────────────────────
ISO   = nan(n_configs, n_x);
COND  = nan(n_configs, n_x);
MANIP = nan(n_configs, n_x);

ISO_CAP = 50;   % cap isotropy near singularities

%% ── Main computation ─────────────────────────────────────────────────────────
fprintf('Computing performance indexes...\n');

for c = 1:n_configs
    L1 = L1_all(c);
    L2 = L2_all(c);
    fprintf('  Config %2d: L1=%.2f  L2=%.2f\n', c, L1, L2);

    for xi = 1:n_x
        x = x_common(xi);
        r = abs(x);   % y=0 always

        if r > (L1+L2) || r < abs(L1-L2)
            continue   % unreachable — leave NaN
        end

        [theta1, theta2] = inv_kin_2R(L1, L2, x, 0);
        J = jacobian_2R(L1, L2, theta1, theta2);
        A = J * J';

        eigvals = sort(eig(A), 'descend');
        lam_max = eigvals(1);
        lam_min = eigvals(2);

        % (1) Isotropy
        if lam_min > 1e-10
            ISO(c, xi) = min(sqrt(lam_max)/sqrt(lam_min), ISO_CAP);
        else
            ISO(c, xi) = ISO_CAP;
        end

        % (2) Condition Number
        if lam_max > 1e-10
            COND(c, xi) = lam_min / lam_max;
        else
            COND(c, xi) = 0;
        end

        % (3) Manipulability
        MANIP(c, xi) = sqrt(max(0, det(A)));
    end
end
fprintf('Done.\n\n');

%% ── Y-axis labels: "L1, L2" per configuration ───────────────────────────────
y_labels = cell(n_configs, 1);
for c = 1:n_configs
    y_labels{c} = sprintf('%.2f, %.2f', L1_all(c), L2_all(c));
end

config_idx = 1:n_configs;   % Y axis = configuration number 1-19

%% ── Shared plot settings ─────────────────────────────────────────────────────
% surf(X, Y, Z) where:
%   X = x_common  (1 × n_x)     → X axis = position along x
%   Y = config_idx (n_configs×1) → Y axis = configuration number
%   Z = matrix     (n_configs × n_x)

[X_grid, Y_grid] = meshgrid(x_common, config_idx);

%% ── PLOT 1: Isotropy (mu1) ───────────────────────────────────────────────────
fig1 = figure('Name','Isotropy','NumberTitle','off','Position',[100 100 1100 700]);
surf(X_grid, Y_grid, ISO, 'EdgeColor','none');
colormap(jet); cb = colorbar;
cb.Label.String = '\mu_1';
cb.Label.FontSize = 11;

% Axes labels
xlabel('X position (m)', 'FontSize', 12);
ylabel('Configuration (L1, L2)', 'FontSize', 12);
zlabel('\mu_1 = \surd\lambda_{max} / \surd\lambda_{min}', 'FontSize', 12);
title({'Performance Index 1 — Isotropy  \mu_1(JJ^T)', ...
       sprintf('(capped at %d near singularities, range: 1 \leq \mu_1 < \infty)', ISO_CAP)}, ...
      'FontSize', 13);

% Y-axis ticks = config numbers, labels = "L1, L2"
yticks(config_idx);
yticklabels(y_labels);
set(gca, 'FontSize', 8, 'YTickLabelRotation', 0);

zlim([1 ISO_CAP]);
xlim([0 1]);
ylim([1 n_configs]);
view(45, 30); grid on; box on;

save_fig(fig1, save_folder, 'Part2a_Isotropy_mu1', DO_SAVE);

%% ── PLOT 2: Condition Number (1/mu2) ─────────────────────────────────────────
fig2 = figure('Name','Condition Number','NumberTitle','off','Position',[120 120 1100 700]);
surf(X_grid, Y_grid, COND, 'EdgeColor','none');
colormap(jet); cb = colorbar;
cb.Label.String = '1/\mu_2';
cb.Label.FontSize = 11;

xlabel('X position (m)', 'FontSize', 12);
ylabel('Configuration (L1, L2)', 'FontSize', 12);
zlabel('1/\mu_2 = \lambda_{min} / \lambda_{max}', 'FontSize', 12);
title({'Performance Index 2 — Condition Number  1/\mu_2(JJ^T)', ...
       'range: 0 \leq 1/\mu_2 \leq 1'}, 'FontSize', 13);

yticks(config_idx);
yticklabels(y_labels);
set(gca, 'FontSize', 8, 'YTickLabelRotation', 0);

zlim([0 1]);
xlim([0 1]);
ylim([1 n_configs]);
view(45, 30); grid on; box on;

save_fig(fig2, save_folder, 'Part2a_ConditionNumber_1mu2', DO_SAVE);

%% ── PLOT 3: Manipulability (mu3 = w) ────────────────────────────────────────
fig3 = figure('Name','Manipulability','NumberTitle','off','Position',[140 140 1100 700]);
surf(X_grid, Y_grid, MANIP, 'EdgeColor','none');
colormap(jet); cb = colorbar;
cb.Label.String = '\mu_3';
cb.Label.FontSize = 11;

xlabel('X position (m)', 'FontSize', 12);
ylabel('Configuration (L1, L2)', 'FontSize', 12);
zlabel('\mu_3 = \surddet(JJ^T)', 'FontSize', 12);
title({'Performance Index 3 — Manipulability  \mu_3(JJ^T) = w', ...
       'range: 0 \leq w < \infty'}, 'FontSize', 13);

yticks(config_idx);
yticklabels(y_labels);
set(gca, 'FontSize', 8, 'YTickLabelRotation', 0);

xlim([0 1]);
ylim([1 n_configs]);
view(45, 30); grid on; box on;

save_fig(fig3, save_folder, 'Part2a_Manipulability_mu3', DO_SAVE);

fprintf('\n✓  Done.  DO_PLOT=%d  DO_SAVE=%d\n', DO_PLOT, DO_SAVE);
if DO_SAVE, fprintf('   Figures saved to: %s/\n', save_folder); end
set(0,'DefaultFigureVisible','on');

%% Best and Worst Performance Analysis
% Add this section to the end of your Part 2a script
% (after all matrices ISO, COND, MANIP are already computed)

fprintf('\n%s\n', repmat('=',1,75));
fprintf(' BEST PERFORMANCE PER CONFIGURATION\n');
fprintf('%s\n', repmat('=',1,75));
fprintf('%-6s %-12s %-8s %-10s %-10s %-10s\n', ...
        'Config','L1,  L2','Best X','mu1(ISO)','1/mu2(CN)','mu3(MAN)');
fprintf('%s\n', repmat('-',1,75));

for c = 1:n_configs
    % find x index where manipulability is maximum (ignoring NaN)
    [~, best_xi] = max(MANIP(c,:));
    best_x       = x_common(best_xi);

    best_iso  = ISO(c,  best_xi);
    best_cond = COND(c, best_xi);
    best_man  = MANIP(c, best_xi);

    fprintf('%-6d %.2f, %.2f   %-8.2f %-10.4f %-10.4f %-10.4f\n', ...
            c, L1_all(c), L2_all(c), best_x, best_iso, best_cond, best_man);
end

fprintf('\n%s\n', repmat('=',1,75));
fprintf(' WORST CONFIGURATION — SINGULARITY ANALYSIS\n');
fprintf('%s\n', repmat('=',1,75));

% Singularity = where mu3 → 0 (manipulability collapses)
% For each config find the minimum non-NaN mu3
fprintf('%-6s %-12s %-12s %-10s %-10s %-10s\n', ...
        'Config','L1,  L2','Singular X','mu1(ISO)','1/mu2(CN)','mu3(MAN)');
fprintf('%s\n', repmat('-',1,75));

worst_avg_cond = inf;   % track the worst configuration overall
worst_config   = -1;

for c = 1:n_configs
    manip_row = MANIP(c,:);

    % find reachable points only
    reachable = ~isnan(manip_row);
    if sum(reachable) == 0, continue; end

    % singular points = reachable but mu3 is zero or very small
    % check both boundaries: min x and max x of reachable range
    reachable_idx = find(reachable);
    inner_xi      = reachable_idx(1);    % first reachable point (inner boundary)
    outer_xi      = reachable_idx(end);  % last  reachable point (outer boundary)

    fprintf('  Config %2d  (%.2f, %.2f):\n', c, L1_all(c), L2_all(c));

    % inner boundary singularity
    fprintf('    Inner boundary  x=%.2f | mu1=%6.3f  1/mu2=%6.4f  mu3=%6.4f\n', ...
            x_common(inner_xi), ...
            ISO(c,inner_xi), COND(c,inner_xi), MANIP(c,inner_xi));

    % outer boundary singularity (x=1.0 for all)
    fprintf('    Outer boundary  x=%.2f | mu1=%6.3f  1/mu2=%6.4f  mu3=%6.4f\n', ...
            x_common(outer_xi), ...
            ISO(c,outer_xi), COND(c,outer_xi), MANIP(c,outer_xi));

    % overall worst config = smallest average condition number
    avg_cond = mean(COND(c, reachable), 'omitnan');
    if avg_cond < worst_avg_cond
        worst_avg_cond = avg_cond;
        worst_config   = c;
    end
end

fprintf('\n%s\n', repmat('=',1,75));
fprintf(' OVERALL WORST CONFIGURATION\n');
fprintf('%s\n', repmat('=',1,75));
fprintf('  Config %d  (L1=%.2f, L2=%.2f)\n', ...
        worst_config, L1_all(worst_config), L2_all(worst_config));
fprintf('  Reason: smallest average condition number (%.4f)\n', worst_avg_cond);
fprintf('  This config spends the most of its workspace near singularity\n');
fprintf('  because |L1-L2|=%.2f leaves only a tiny reachable strip\n', ...
        abs(L1_all(worst_config) - L2_all(worst_config)));

fprintf('\n%s\n', repmat('=',1,75));
fprintf(' OVERALL BEST CONFIGURATION\n');
fprintf('%s\n', repmat('=',1,75));

% best = highest peak manipulability AND condition number closest to 1
[best_man_val, best_c] = max(MANIP(:));
[best_c_row, best_c_col] = ind2sub(size(MANIP), find(MANIP == best_man_val));
fprintf('  Config %d  (L1=%.2f, L2=%.2f)  at  x=%.2f\n', ...
        best_c_row, L1_all(best_c_row), L2_all(best_c_row), x_common(best_c_col));
fprintf('  mu1  (Isotropy)        = %.4f  (best = 1.0)\n', ISO(best_c_row,   best_c_col));
fprintf('  1/mu2 (Condition No.)  = %.4f  (best = 1.0)\n', COND(best_c_row,  best_c_col));
fprintf('  mu3  (Manipulability)  = %.4f  (best = max)\n', MANIP(best_c_row, best_c_col));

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

function save_fig(fig, save_folder, filename, do_save)
    if do_save
        fname = fullfile(save_folder, [filename '.png']);
        exportgraphics(fig, fname, 'Resolution', 200);
        fprintf('  Saved → %s\n', fname);
    else
        fprintf('  [DO_SAVE=OFF] skipped: %s\n', filename);
    end
end