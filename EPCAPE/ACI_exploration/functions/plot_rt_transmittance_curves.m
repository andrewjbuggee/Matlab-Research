%% Figure: the libRadtran SW transmittance against droplet number, liquid water path and sun angle
%
% DESCRIPTION:
%   Three panels that show the calculated transmittance along each of the
%   three axes of the grid, with the other two held at their reference
%   values:
%     (a) against the droplet number, one curve per liquid water path
%     (b) against the liquid water path, one curve per droplet number
%     (c) against the cosine of the solar zenith angle, one curve per
%         droplet number
%   Solid curves are the interpolated radiative transfer result; the
%   markers are the grid points themselves, where a curve runs along a
%   grid line. In (a) and (b) a dashed curve shows what the two-stream
%   relations of the main script predict for the middle curve when it is
%   tied to the radiative transfer result at the reference point:
%   tau* proportional to N_d^(1/3) in (a) and to LWP^(5/6) in (b).
%
% INPUTS:
%   rt       - struct from transmittance_grid_interpolant.m
%   opt      - struct with the fields
%                refLwp_gm2, refNd_cm3, refSza_deg   the reference point
%                lwpLines_gm2   three liquid water paths for panel (a) (g m-2)
%                ndLines_cm3    three droplet numbers for panels (b) and (c) (cm-3)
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

function plot_rt_transmittance_curves(rt, opt, style, png_path)

colors  = style.color.ordinal3;                    % light, medium, dark: less to more
mu0_ref = cosd(opt.refSza_deg);

% fine axes for the curves, inside the calculated grid
nd_fine  = logspace(log10(rt.nd_cm3(1)), log10(rt.nd_cm3(end)), 120)';
lwp_fine = logspace(log10(rt.lwp_gm2(1)), log10(rt.lwp_gm2(end)), 120)';
mu0_fine = linspace(rt.mu0(1), rt.mu0(end), 120)';

fig = new_figure('Visible', 'off', 'Units', 'inches', 'Position', [1 1 13.2 4.2]);
layout = tiledlayout(fig, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');


% -------------------------------------------------------------------
% ----------------- (a) against the droplet number ------------------
% -------------------------------------------------------------------

ax = nexttile(layout);  hold(ax, 'on');  set(ax, 'XScale', 'log');

h = gobjects(3, 1);
for kk = 1:3
    lwp = opt.lwpLines_gm2(kk);
    h(kk) = plot(ax, nd_fine, rt.T_at(lwp + 0 * nd_fine, nd_fine, mu0_ref + 0 * nd_fine), '-', ...
        'Color', colors(kk, :), 'LineWidth', style.line.fit);
    plot(ax, rt.nd_cm3, rt.T_at(lwp + 0 * rt.nd_cm3, rt.nd_cm3, mu0_ref + 0 * rt.nd_cm3), 'o', ...
        'MarkerFaceColor', colors(kk, :), 'MarkerEdgeColor', 'w', 'MarkerSize', style.marker.bin);
end

% two-stream prediction for the middle curve, tied to the reference droplet number
tau_star_ref = exp(rt.ln_tau_star_at(opt.lwpLines_gm2(2), opt.refNd_cm3, mu0_ref));
h_two = plot(ax, nd_fine, 1 ./ (1 + tau_star_ref * (nd_fine / opt.refNd_cm3) .^ (1/3)), '--', ...
    'Color', style.color.reference, 'LineWidth', style.line.reference);

format_axes(ax, style);
xlim(ax, [rt.nd_cm3(1), rt.nd_cm3(end)]);  ylim(ax, [0 1]);
apply_nice_log_ticks(ax, 'x');
xlabel(ax, 'Droplet number N_d (cm^{-3})', 'FontSize', style.font.label);
ylabel(ax, 'SW transmittance T_{SW}', 'FontSize', style.font.label);
title(ax, sprintf('(a) Sun at %.0f%s', opt.refSza_deg, char(176)), 'FontSize', style.font.title, 'FontWeight', 'bold', 'Color', style.color.ink);
legend(ax, [h; h_two], [compose('LWP = %g g m^{-2}', opt.lwpLines_gm2(:)); {'two-stream: \tau* \propto N_d^{1/3}'}], ...
    'Location', 'northeast', 'Box', 'off', 'FontSize', style.font.note, 'TextColor', style.color.ink);


% -------------------------------------------------------------------
% --------------- (b) against the liquid water path -----------------
% -------------------------------------------------------------------

ax = nexttile(layout);  hold(ax, 'on');  set(ax, 'XScale', 'log');

h = gobjects(3, 1);
for kk = 1:3
    nd = opt.ndLines_cm3(kk);
    h(kk) = plot(ax, lwp_fine, rt.T_at(lwp_fine, nd + 0 * lwp_fine, mu0_ref + 0 * lwp_fine), '-', ...
        'Color', colors(kk, :), 'LineWidth', style.line.fit);
    plot(ax, rt.lwp_gm2, rt.T_at(rt.lwp_gm2, nd + 0 * rt.lwp_gm2, mu0_ref + 0 * rt.lwp_gm2), 'o', ...
        'MarkerFaceColor', colors(kk, :), 'MarkerEdgeColor', 'w', 'MarkerSize', style.marker.bin);
end

tau_star_ref = exp(rt.ln_tau_star_at(opt.refLwp_gm2, opt.ndLines_cm3(2), mu0_ref));
h_two = plot(ax, lwp_fine, 1 ./ (1 + tau_star_ref * (lwp_fine / opt.refLwp_gm2) .^ (5/6)), '--', ...
    'Color', style.color.reference, 'LineWidth', style.line.reference);

format_axes(ax, style);
xlim(ax, [rt.lwp_gm2(1), rt.lwp_gm2(end)]);  ylim(ax, [0 1]);
apply_nice_log_ticks(ax, 'x');
xlabel(ax, 'Liquid water path (g m^{-2})', 'FontSize', style.font.label);
title(ax, sprintf('(b) Sun at %.0f%s', opt.refSza_deg, char(176)), 'FontSize', style.font.title, 'FontWeight', 'bold', 'Color', style.color.ink);
legend(ax, [h; h_two], [compose('N_d = %g cm^{-3}', opt.ndLines_cm3(:)); {'two-stream: \tau* \propto LWP^{5/6}'}], ...
    'Location', 'northeast', 'Box', 'off', 'FontSize', style.font.note, 'TextColor', style.color.ink);


% -------------------------------------------------------------------
% ------------------- (c) against the sun angle ---------------------
% -------------------------------------------------------------------

ax = nexttile(layout);  hold(ax, 'on');

h = gobjects(3, 1);
for kk = 1:3
    nd = opt.ndLines_cm3(kk);
    h(kk) = plot(ax, mu0_fine, rt.T_at(opt.refLwp_gm2 + 0 * mu0_fine, nd + 0 * mu0_fine, mu0_fine), '-', ...
        'Color', colors(kk, :), 'LineWidth', style.line.fit);
    plot(ax, rt.mu0, rt.T_at(opt.refLwp_gm2 + 0 * rt.mu0, nd + 0 * rt.mu0, rt.mu0), 'o', ...
        'MarkerFaceColor', colors(kk, :), 'MarkerEdgeColor', 'w', 'MarkerSize', style.marker.bin);
end

format_axes(ax, style);
xlim(ax, [0 1]);  ylim(ax, [0 1]);
xlabel(ax, 'Cosine of the solar zenith angle \mu_0', 'FontSize', style.font.label);
title(ax, sprintf('(c) LWP = %g g m^{-2}', opt.refLwp_gm2), 'FontSize', style.font.title, 'FontWeight', 'bold', 'Color', style.color.ink);
legend(ax, h, compose('N_d = %g cm^{-3}', opt.ndLines_cm3(:)), ...
    'Location', 'northwest', 'Box', 'off', 'FontSize', style.font.note, 'TextColor', style.color.ink);

exportgraphics(fig, png_path, 'Resolution', style.resolution_dpi);
close(fig);

end


function format_axes(ax, style)
% the axes furniture shared by the three panels
set(ax, 'FontSize', style.font.tick, 'TickDir', 'out', 'Box', 'off', ...
    'XColor', style.color.ink, 'YColor', style.color.ink, ...
    'YGrid', 'on', 'XGrid', 'on', 'GridColor', style.color.grid, 'GridAlpha', 1, ...
    'XMinorGrid', 'off', 'YMinorGrid', 'off', 'Layer', 'bottom');
end
