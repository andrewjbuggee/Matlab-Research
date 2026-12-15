%% Figure: the adiabaticity and its fitted coefficient against the time to the nearest radiosonde launch
%
% DESCRIPTION:
%   Both panels group the scenes by the time between the scene and the nearest
%   launch (0 = a sonde crossed the cloud during the scene).
%     (a) median and middle 50 % of f_ad with the depth of ARM's soundings
%         interpolated in time, and with the depth of the nearest launch itself.
%         Grey: 0.71 +/- 0.18, the episode mean and standard deviation of Kim et
%         al. (2012, Table 1) at Point Reyes.
%     (b) the coefficient on ln f_ad fitted with the launch depth, with its
%         interval. Dashed: -1/6, the value of the theory at a fixed LWP
%         (adiabaticity_variance_test.m). A depth that says nothing about the
%         scene would give 0.
%
% INPUTS:
%   P        - struct with age_label (string, 1 x nAge) and, per age group,
%              fad_interp and fad_launch (3 x nAge: 25th, 50th, 75th
%              percentiles), b_f (1 x nAge), b_f_ci (nAge x 2), n (1 x nAge)
%              and aerosol (char: the aerosol measure held fixed in b)
%   style    - struct from aci_plot_style.m
%   png_path - where to save the figure (PNG)
%
% OUTPUTS:
%   The saved PNG file. The figure is drawn invisibly and closed.
%
% DEPENDENCIES: EPCAPE/supersaturation/functions (new_figure.m)
%
% By Andrew John Buggee, with help from Claude
%%

function plot_adiabaticity_launch_age(P, style, png_path)

kim_mean = 0.71;   kim_sd = 0.18;                      % Kim et al. (2012), Table 1, episode mean and SD
n_age = numel(P.age_label);
x = 1:n_age;
x_limits = [0.4, n_age + 1.0];                         % room on the right for the labels of the reference lines

fig = new_figure('Visible', 'off', 'Units', 'inches', 'Position', [1 1 9.6 4.3]);
layout = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

dress = @(ax) set(ax, 'FontSize', style.font.tick, 'TickDir', 'out', 'Box', 'off', 'Layer', 'bottom', ...
    'XColor', style.color.ink, 'YColor', style.color.ink, 'YGrid', 'on', 'GridColor', style.color.grid, 'GridAlpha', 1, ...
    'XLim', x_limits, 'XTick', x, 'XTickLabel', P.age_label);


% ----- (a) f_ad from the two sonde depths -----
ax = nexttile(layout);
hold(ax, 'on');
h_kim = patch(ax, x_limits([1 2 2 1]), kim_mean + kim_sd * [-1 -1 1 1], style.color.band, 'EdgeColor', 'none');
plot(ax, x_limits, [1 1], '-', 'Color', style.color.reference, 'LineWidth', style.line.reference);

h_interp = errorbar(ax, x - 0.1, P.fad_interp(2, :), P.fad_interp(2, :) - P.fad_interp(1, :), ...
    P.fad_interp(3, :) - P.fad_interp(2, :), '-s', 'Color', style.color.orange, 'MarkerFaceColor', style.color.orange, ...
    'MarkerSize', 7, 'LineWidth', style.line.fit, 'CapSize', 0);
h_launch = errorbar(ax, x + 0.1, P.fad_launch(2, :), P.fad_launch(2, :) - P.fad_launch(1, :), ...
    P.fad_launch(3, :) - P.fad_launch(2, :), '-o', 'Color', style.color.blue, 'MarkerFaceColor', style.color.blue, ...
    'MarkerSize', 7, 'LineWidth', style.line.fit, 'CapSize', 0);

dress(ax);
ylim(ax, [0, 1.05 * max([P.fad_interp(3, :), P.fad_launch(3, :)])]);
text(ax, x_limits(2) - 0.02, 1, 'adiabatic', 'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom', ...
    'FontSize', style.font.note, 'Color', style.color.inkSoft);
xlabel(ax, 'time between the scene and the nearest launch', 'FontSize', style.font.label);
ylabel(ax, 'f_{ad} (median and middle 50 %)', 'FontSize', style.font.label);
title(ax, '(a) Adiabaticity from two sonde depths', 'FontSize', style.font.title, 'FontWeight', 'bold', 'Color', style.color.ink);
legend(ax, [h_interp, h_launch, h_kim], {'interpolated soundings', 'nearest launch', 'Kim et al. (2012), Point Reyes'}, ...
    'Location', 'northwest', 'Box', 'off', 'FontSize', style.font.note, 'TextColor', style.color.ink);


% ----- (b) the fitted coefficient on ln f_ad -----
ax = nexttile(layout);
hold(ax, 'on');
plot(ax, x_limits, [0 0], '-', 'Color', style.color.reference, 'LineWidth', style.line.reference);
plot(ax, x_limits, -[1 1] / 6, '--', 'Color', style.color.reference, 'LineWidth', style.line.reference + 0.2);
errorbar(ax, x, P.b_f, P.b_f - P.b_f_ci(:, 1)', P.b_f_ci(:, 2)' - P.b_f, 'o', 'Color', style.color.blue, ...
    'MarkerFaceColor', style.color.blue, 'MarkerSize', 8, 'LineWidth', style.line.fit, 'CapSize', 0);

dress(ax);
y_limits = [min([P.b_f_ci(:, 1); -0.25]) - 0.05, max([P.b_f_ci(:, 2); 0.05]) + 0.05];
ylim(ax, y_limits);
for aa = 1:n_age
    text(ax, x(aa), y_limits(2), sprintf('n = %d', P.n(aa)), 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', ...
        'FontSize', style.font.note, 'Color', style.color.inkSoft);
end
text(ax, x_limits(2) - 0.02, -1 / 6, 'theory, -1/6', 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', ...
    'FontSize', style.font.note, 'Color', style.color.inkSoft);
xlabel(ax, 'time between the scene and the nearest launch', 'FontSize', style.font.label);
ylabel(ax, 'coefficient on ln f_{ad}', 'FontSize', style.font.label);
title(ax, sprintf('(b) Fitted coefficient, %s held fixed', P.aerosol), 'FontSize', style.font.title, 'FontWeight', 'bold', ...
    'Color', style.color.ink);

exportgraphics(fig, png_path, 'Resolution', style.resolution_dpi);
close(fig);

end
