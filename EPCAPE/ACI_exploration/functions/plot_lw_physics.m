%% Figure: why droplet size matters for the longwave, and why it stops mattering
%
% DESCRIPTION:
%   Three panels that go with Part 1 of aci_exploration_lw_downwelling.
%   (a) The mass absorption coefficient of cloud water against wavelength,
%       for three effective radii (Mie calculations). The atmospheric window,
%       where the sky below and above the cloud is most transparent, is shaded.
%   (b) The mean over the window against effective radius, with the two
%       limits: independent of size for small droplets, proportional to
%       1 / r_e for large ones.
%   (c) The emissivity of the cloud in the window against the liquid water
%       path, 1 - exp(-1.66 k LWP), for the same three radii.
%
% INPUTS:
%   K        - struct from droplet_mass_absorption.m
%   opt      - struct with the fields
%                re_um        the three effective radii to show (um)
%                window_um    [shortest longest] wavelength of the window (um)
%                re_band_um   [low high] effective radii of the EPCAPE clouds (um), shaded in (b)
%                diffusivity  factor that turns an absorption optical depth into a flux one (1.66)
%   style    - struct from aci_plot_style.m
%   png_path - where to save the figure (PNG)
%
% OUTPUTS:
%   The saved PNG file. The figure is drawn invisibly and closed.
%
% DEPENDENCIES: apply_nice_log_ticks.m, EPCAPE/supersaturation/functions (new_figure.m)
%
% By Andrew John Buggee, with help from Claude
%%

function plot_lw_physics(K, opt, style, png_path)

fig = new_figure('Visible', 'off', 'Units', 'inches', 'Position', [1 1 12.6 4.1]);
layout = tiledlayout(fig, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

n_re = numel(opt.re_um);
re_column = zeros(1, n_re);                            % column of K that holds each radius
for rr = 1:n_re
    [~, re_column(rr)] = min(abs(K.re_um - opt.re_um(rr)));
end
re_labels = compose('r_e = %g \\mum', opt.re_um(:));


% ---------------------------------------------------------------------
% --------------- (a) absorption against wavelength -------------------
% ---------------------------------------------------------------------

ax = nexttile(layout);
hold(ax, 'on');
y_top = 0.25;                                          % m2 g-1, leaves room for the legend
patch(ax, opt.window_um([1 2 2 1]), [0 0 y_top y_top], style.color.band, 'EdgeColor', 'none', 'HandleVisibility', 'off');
text(ax, sqrt(prod(opt.window_um)), 0.97 * y_top, {'atmospheric', 'window'}, 'HorizontalAlignment', 'center', ...
    'VerticalAlignment', 'top', 'FontSize', style.font.note, 'Color', style.color.inkSoft);

lines = gobjects(n_re, 1);
for rr = 1:n_re
    lines(rr) = plot(ax, K.wavelength_um, K.k_abs_m2g(:, re_column(rr)), '-', ...
        'Color', style.color.ordinal3(rr, :), 'LineWidth', 1.8);
end
set(ax, 'XScale', 'log');
xlim(ax, [5 40]);  ylim(ax, [0 y_top]);
set(ax, 'XTick', [5 8 10 13 20 30 40], 'XMinorTick', 'off');
furnish(ax, style, 'Wavelength (\mum)', 'Mass absorption coefficient k (m^2 g^{-1})', '(a) Absorption by cloud droplets');
legend(ax, lines, re_labels, 'Location', 'northeast', 'Box', 'off', 'FontSize', style.font.note, 'TextColor', style.color.ink);


% ---------------------------------------------------------------------
% ------------ (b) window mean against effective radius ---------------
% ---------------------------------------------------------------------

ax = nexttile(layout);
hold(ax, 'on');
y_lim = [0.025 0.18];
patch(ax, opt.re_band_um([1 2 2 1]), y_lim([1 1 2 2]), style.color.band, 'EdgeColor', 'none', 'HandleVisibility', 'off');
text(ax, sqrt(prod(opt.re_band_um)), 0.96 * y_lim(2), 'EPCAPE clouds', 'HorizontalAlignment', 'center', ...
    'VerticalAlignment', 'top', 'FontSize', style.font.note, 'Color', style.color.inkSoft);

curve = plot(ax, K.re_um, K.k_window_m2g, '-', 'Color', style.color.blue, 'LineWidth', 2);
k_small_m2g = K.k_window_m2g(1);                       % the small-droplet limit does not depend on the size
re_meet_um  = K.k_window_m2g(end) * K.re_um(end) / k_small_m2g;                % the two limits are equal here
small = plot(ax, [1 25], k_small_m2g * [1 1], '--', 'Color', style.color.reference, 'LineWidth', style.line.reference);
large = plot(ax, [re_meet_um 25], k_small_m2g * re_meet_um ./ [re_meet_um 25], ':', 'Color', style.color.reference, 'LineWidth', 1.4);

set(ax, 'XScale', 'log', 'YScale', 'log');
xlim(ax, [1 25]);  ylim(ax, y_lim);
apply_nice_log_ticks(ax, 'x');  apply_nice_log_ticks(ax, 'y');
furnish(ax, style, 'Effective radius r_e (\mum)', sprintf('Mean k over %g-%g \\mum (m^2 g^{-1})', opt.window_um), ...
    '(b) Between the two limits');
legend(ax, [curve small large], {'Mie calculation', 'small droplets: no size effect', 'large droplets: k \propto 1/r_e'}, ...
    'Location', 'southwest', 'Box', 'off', 'FontSize', style.font.note, 'TextColor', style.color.ink);


% ---------------------------------------------------------------------
% ---------- (c) emissivity against the liquid water path -------------
% ---------------------------------------------------------------------

ax = nexttile(layout);
hold(ax, 'on');
lwp_gm2 = linspace(0, 80, 400);
for rr = 1:n_re
    emissivity = 1 - exp(-opt.diffusivity * K.k_window_m2g(re_column(rr)) * lwp_gm2);
    lines(rr) = plot(ax, lwp_gm2, emissivity, '-', 'Color', style.color.ordinal3(rr, :), 'LineWidth', 1.8);
end
xlim(ax, [0 80]);  ylim(ax, [0 1.02]);
furnish(ax, style, 'Liquid water path (g m^{-2})', 'Cloud emissivity in the window', '(c) The size effect fades as the cloud turns black');
legend(ax, lines, re_labels, 'Location', 'southeast', 'Box', 'off', 'FontSize', style.font.note, 'TextColor', style.color.ink);


exportgraphics(fig, png_path, 'Resolution', style.resolution_dpi);
close(fig);

end


%% ----- axis labels, title and styling shared by the panels -----
function furnish(ax, style, x_label, y_label, panel_title)

set(ax, 'FontSize', style.font.tick, 'TickDir', 'out', 'Box', 'off', 'Layer', 'bottom', 'YMinorGrid', 'off', ...
    'XColor', style.color.ink, 'YColor', style.color.ink, 'YGrid', 'on', 'GridColor', style.color.grid, 'GridAlpha', 1);
xlabel(ax, x_label, 'FontSize', style.font.label);
ylabel(ax, y_label, 'FontSize', style.font.label);
title(ax, panel_title, 'FontSize', style.font.title, 'FontWeight', 'bold', 'Color', style.color.ink);

end
