%% Jacobian Ellipsoids using vellipse and fellipse
% MAE 163B/263B - Project 4, Part 1c

clc; clear; close all;

%% ══════════════════════════════════════════════════════════════════════════════
%% ── CONTROL FLAGS  ◄─── change these two lines only ─────────────────────────
DO_PLOT = 0;   % 1 = show figures,   0 = suppress all figure windows
DO_SAVE = 0;   % 1 = save PNG files, 0 = do not save
%% ══════════════════════════════════════════════════════════════════════════════

if ~DO_PLOT
    set(0,'DefaultFigureVisible','off');
end

save_folder = 'part1_plots';
if DO_SAVE && ~exist(save_folder,'dir'), mkdir(save_folder); end

%% ── configuration setup ─────────────────────────────────────────────────────
configs = [0.25, 0.75;
           0.50, 0.50;
           0.75, 0.25];

config_labels = {'L1=0.25 m,  L2=0.75 m', ...
                 'L1=0.50 m,  L2=0.50 m', ...
                 'L1=0.75 m,  L2=0.25 m'};

config_tags   = {'Config1_L1025_L2075', ...
                 'Config2_L1050_L2050', ...
                 'Config3_L1075_L2025'};

vel_clr = {[0.00 0.45 0.74], [0.47 0.67 0.19], [0.49 0.18 0.56]};
frc_clr = {[0.85 0.33 0.10], [0.93 0.69 0.13], [0.80 0.10 0.10]};

x_eval  = 0 : 0.1 : 1.0;
y_eval  = 0;
scale   = 0.06;
theta_w = linspace(0, 2*pi, 400);

%% ── PART A: 1 figure per configuration ──────────────────────────────────────
fprintf('\n%s\n PART A — One figure per configuration\n%s\n', ...
        repmat('=',1,55), repmat('=',1,55));

for c = 1:3
    L1 = configs(c,1);
    L2 = configs(c,2);

    fig = figure('Name', config_labels{c}, ...
                 'NumberTitle','off', ...
                 'Position',[100 100 1000 560]);
    hold on; axis equal; grid on; box on;
    title({sprintf('Manipulability Ellipses — %s', config_labels{c}), ...
           'Solid = Velocity (JJ^T)     Dashed = Force/Torque (JJ^T)^{-1}'}, ...
          'FontSize',13);
    xlabel('X  (m)','FontSize',12);
    ylabel('Y  (m)','FontSize',12);

    plot((L1+L2)*cos(theta_w), (L1+L2)*sin(theta_w), ...
         'k--','LineWidth',0.8,'HandleVisibility','off');
    plot(abs(L1-L2)*cos(theta_w), abs(L1-L2)*sin(theta_w), ...
         'k:','LineWidth',0.8,'HandleVisibility','off');

    fprintf('\n--- Config %d : L1=%.2f  L2=%.2f ---\n', c, L1, L2);

    best_manip = -inf;
    best_x     = nan;

    for xi = 1:length(x_eval)
        x = x_eval(xi);
        r = sqrt(x^2 + y_eval^2);

        % ── exact reachability check — no tolerance ───────────────────
        if r > (L1+L2) || r < abs(L1-L2)
            fprintf('  x=%.1f  →  UNREACHABLE\n', x);
            continue
        end

        [theta1, theta2] = inv_kin_2R(L1, L2, x, y_eval);
        J   = jacobian_2R(L1, L2, theta1, theta2);
        A   = J * J';

        [~, D]  = eig(A);
        eigvals = sort(diag(D),'descend');
        manip   = sqrt(max(0, det(A)));

        fprintf('  x=%.1f | θ1=%7.2f°  θ2=%7.2f° | λmax=%.5f  λmin=%.5f | w=%.5f\n', ...
                x, rad2deg(theta1), rad2deg(theta2), eigvals(1), eigvals(2), manip);

        if manip > best_manip
            best_manip = manip;
            best_x     = x;
        end

        plot(x, y_eval, 'k.','MarkerSize',14,'HandleVisibility','off');
        vellipse(J, x, y_eval, scale, vel_clr{c});
        fellipse(J, x, y_eval, scale, frc_clr{c});
    end

    fprintf('BEST POSE: x = %.1f m  (w = %.5f)\n', best_x, best_manip);

    h1 = plot(nan,nan,'-',  'Color',vel_clr{c},'LineWidth',2);
    h2 = plot(nan,nan,'--', 'Color',frc_clr{c},'LineWidth',2);
    legend([h1 h2], ...
           {sprintf('Velocity  (JJ^T) — %s',    config_labels{c}), ...
            sprintf('Force  (JJ^T)^{-1} — %s',  config_labels{c})}, ...
           'Location','southoutside','FontSize',9);

    xlim([-0.15 1.15]); ylim([-0.45 0.45]);
    hold off

    save_fig(fig, save_folder, sprintf('%s_Ellipses', config_tags{c}), DO_SAVE);
end

%% ── PART B: 11 figures — one per x-point ────────────────────────────────────
fprintf('\n%s\n PART B — 11 figures (one per X point)\n%s\n', ...
        repmat('=',1,55), repmat('=',1,55));

for xi = 1:length(x_eval)
    x = x_eval(xi);

    fig = figure('Name',sprintf('X=%.1fm',x), ...
                 'NumberTitle','off', ...
                 'Position',[150 150 1000 560]);
    hold on; axis equal; grid on; box on;
    title({sprintf('Manipulability Ellipses at  X = %.1f m,  Y = 0', x), ...
           'Solid = Velocity (JJ^T)     Dashed = Force/Torque (JJ^T)^{-1}'}, ...
          'FontSize',13);
    xlabel('X  (m)','FontSize',12);
    ylabel('Y  (m)','FontSize',12);

    plot(1.0*cos(theta_w), 1.0*sin(theta_w), ...
         'k--','LineWidth',0.7,'HandleVisibility','off');
    xline(x,'k:','LineWidth',0.8,'HandleVisibility','off');

    h_vel   = gobjects(3,1);
    h_force = gobjects(3,1);
    leg_str = {};

    for c = 1:3
        L1 = configs(c,1);
        L2 = configs(c,2);
        r  = sqrt(x^2 + y_eval^2);

        % ── exact reachability check — no tolerance ───────────────────
        if r > (L1+L2) || r < abs(L1-L2), continue; end

        [theta1, theta2] = inv_kin_2R(L1, L2, x, y_eval);
        J = jacobian_2R(L1, L2, theta1, theta2);

        plot(x, y_eval, 'k.','MarkerSize',14,'HandleVisibility','off');
        vellipse(J, x, y_eval, scale, vel_clr{c});
        fellipse(J, x, y_eval, scale, frc_clr{c});

        h_vel(c)   = plot(nan,nan,'-',  'Color',vel_clr{c},'LineWidth',2);
        h_force(c) = plot(nan,nan,'--', 'Color',frc_clr{c},'LineWidth',2);
        leg_str{end+1} = sprintf('Vel   %s', config_labels{c});  %#ok
        leg_str{end+1} = sprintf('Force %s', config_labels{c});  %#ok
    end

    if ~isempty(leg_str)
        valid_h = [h_vel(isgraphics(h_vel)); h_force(isgraphics(h_force))];
        legend(valid_h, leg_str, ...
               'Location','southoutside','FontSize',8,'NumColumns',3);
    end

    xlim([-0.15 1.15]); ylim([-0.45 0.45]);
    hold off

    save_fig(fig, save_folder, sprintf('Ellipses_X%.1fm', x), DO_SAVE);
end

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

function vellipse(J, cx, cy, scale, color)
    A      = J * J';
    [V, D] = eig(A);
    ev     = diag(D);
    a      = scale * sqrt(abs(ev(2)));
    b      = scale * sqrt(abs(ev(1)));
    t      = linspace(0, 2*pi, 300);
    xy     = V * [a.*cos(t); b.*sin(t)];
    plot(cx + xy(1,:), cy + xy(2,:), 'Color', color, 'LineWidth', 2);
    quiver(cx, cy,  V(1,2)*a,  V(2,2)*a, 0, 'Color', color, 'LineWidth', 1.2, 'MaxHeadSize', 0.4);
    quiver(cx, cy, -V(1,2)*a, -V(2,2)*a, 0, 'Color', color, 'LineWidth', 1.2, 'MaxHeadSize', 0.4);
    quiver(cx, cy,  V(1,1)*b,  V(2,1)*b, 0, 'Color', color, 'LineWidth', 1.2, 'MaxHeadSize', 0.4);
    quiver(cx, cy, -V(1,1)*b, -V(2,1)*b, 0, 'Color', color, 'LineWidth', 1.2, 'MaxHeadSize', 0.4);
end

function fellipse(J, cx, cy, scale, color)
    A = J * J';
    if abs(det(A)) < 1e-10, return; end
    Ainv   = inv(A);
    [V, D] = eig(Ainv);
    ev     = diag(D);
    a      = scale * sqrt(abs(ev(2)));
    b      = scale * sqrt(abs(ev(1)));
    t      = linspace(0, 2*pi, 300);
    xy     = V * [a.*cos(t); b.*sin(t)];
    plot(cx + xy(1,:), cy + xy(2,:), 'Color', color, 'LineWidth', 2, 'LineStyle', '--');
    quiver(cx, cy,  V(1,2)*a,  V(2,2)*a, 0, 'Color', color, 'LineWidth', 1.2, 'MaxHeadSize', 0.4, 'LineStyle','--');
    quiver(cx, cy, -V(1,2)*a, -V(2,2)*a, 0, 'Color', color, 'LineWidth', 1.2, 'MaxHeadSize', 0.4, 'LineStyle','--');
    quiver(cx, cy,  V(1,1)*b,  V(2,1)*b, 0, 'Color', color, 'LineWidth', 1.2, 'MaxHeadSize', 0.4, 'LineStyle','--');
    quiver(cx, cy, -V(1,1)*b, -V(2,1)*b, 0, 'Color', color, 'LineWidth', 1.2, 'MaxHeadSize', 0.4, 'LineStyle','--');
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