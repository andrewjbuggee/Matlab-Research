%% Figure: how strongly the libRadtran SW transmittance responds to droplet number and liquid water path
%
% DESCRIPTION:
%   The main script fits  ln(tau*) = b0 + b_LWP ln(LWP) + b_a ln(aerosol) + b_mu mu0
%   and compares the fitted slopes with the two-stream values: 5/6 for the
%   liquid water path and at most 1/3 for the droplet number. This figure
%   shows what the radiative transfer calculation gives for the same two
%   slopes, and for the size of the Twomey signal in transmittance units.
%
%     (a) S_N = d ln(tau*) / d ln(N_d) at a fixed liquid water path,
%         against mu0, one curve per liquid water path. It is the largest
%         value that the aerosol coefficient b_a can take (every added
%         particle becomes a droplet).
%     (b) S_L = d ln(tau*) / d ln(LWP) at a fixed droplet number, against
%         mu0, one curve per droplet number.
%     (c) The change of T_SW when the droplet number doubles at a fixed
%         liquid water path, against the liquid water path, one curve per
%         sun angle. The dashed curve is the two-stream estimate of the
%         main script, -T(1-T) ln(2) / 3, evaluated with the calculated T
%         of the middle sun angle.
%
%   The slopes are finite differences of the interpolated grid: over a
%   factor of 4 in N_d (a factor of 2 either side of the reference) in (a),
%   over a factor of 2.25 in LWP in (b), and over one doubling centred on
%   the reference droplet number in (c). The shaded band in (a) and (b)
%   marks the sun angles of the middle 90 % of the cloud scenes.
%
% INPUTS:
%   rt       - struct from transmittance_grid_interpolant.m
%   opt      - struct with the fields
%                refLwp_gm2, refNd_cm3         the reference point
%                lwpLines_gm2  three liquid water paths for panel (a) (g m-2)
%                ndLines_cm3   three droplet numbers for panel (b) (cm-3)
%                szaLines_deg  three solar zenith angles for panel (c) (degrees)
%                mu0Range      [low high] mu0 of the middle 90 % of the scenes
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

function plot_rt_sensitivities(rt, opt, style, png_path)

colors   = style.color.ordinal3;
mu0_fine = linspace(rt.mu0(1), rt.mu0(end), 120)';
y_at     = rt.ln_tau_star_at;                       % ln(tau*) at (LWP, N_d, mu0)

fig = new_figure('Visible', 'off', 'Units', 'inches', 'Position', [1 1 13.2 4.2]);
layout = tiledlayout(fig, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');


% -------------------------------------------------------------------
% ---------- (a) response to the droplet number, S_N ----------------
% -------------------------------------------------------------------

ax = nexttile(layout);  hold(ax, 'on');
shade_scene_range(ax, opt.mu0Range, [0.25 0.50], style);

h = gobjects(3, 1);
for kk = 1:3
    lwp = opt.lwpLines_gm2(kk) + 0 * mu0_fine;
    S_N = (y_at(lwp, 2 * opt.refNd_cm3 + 0 * mu0_fine, mu0_fine) - y_at(lwp, 0.5 * opt.refNd_cm3 + 0 * mu0_fine, mu0_fine)) / log(4);
    h(kk) = plot(ax, mu0_fine, S_N, '-', 'Color', colors(kk, :), 'LineWidth', style.line.fit);
end
h_ref = yline(ax, 1/3, '--', 'Color', style.color.reference, 'LineWidth', style.line.reference);

format_axes(ax, style);
xlim(ax, [0 1]);  ylim(ax, [0.25 0.50]);
xlabel(ax, 'Cosine of the solar zenith angle \mu_0', 'FontSize', style.font.label);
ylabel(ax, 'd ln \tau* / d ln N_d   at fixed LWP', 'FontSize', style.font.label);
title(ax, '(a) Response to the droplet number', 'FontSize', style.font.title, 'FontWeight', 'bold', 'Color', style.color.ink);
% the curves rise toward a high sun, so the upper left corner is the empty one
legend(ax, [h; h_ref], [compose('LWP = %g g m^{-2}', opt.lwpLines_gm2(:)); {'two-stream: 1/3'}], ...
    'Location', 'northwest', 'Box', 'off', 'FontSize', style.font.note, 'TextColor', style.color.ink);


% -------------------------------------------------------------------
% -------- (b) response to the liquid water path, S_L ---------------
% -------------------------------------------------------------------

ax = nexttile(layout);  hold(ax, 'on');
shade_scene_range(ax, opt.mu0Range, [0.55 1.00], style);

h = gobjects(3, 1);
for kk = 1:3
    nd = opt.ndLines_cm3(kk) + 0 * mu0_fine;
    S_L = (y_at(1.5 * opt.refLwp_gm2 + 0 * mu0_fine, nd, mu0_fine) - y_at(opt.refLwp_gm2 / 1.5 + 0 * mu0_fine, nd, mu0_fine)) / log(2.25);
    h(kk) = plot(ax, mu0_fine, S_L, '-', 'Color', colors(kk, :), 'LineWidth', style.line.fit);
end
h_ref = yline(ax, 5/6, '--', 'Color', style.color.reference, 'LineWidth', style.line.reference);

format_axes(ax, style);
xlim(ax, [0 1]);  ylim(ax, [0.55 1.00]);
xlabel(ax, 'Cosine of the solar zenith angle \mu_0', 'FontSize', style.font.label);
ylabel(ax, 'd ln \tau* / d ln LWP   at fixed N_d', 'FontSize', style.font.label);
title(ax, '(b) Response to the liquid water path', 'FontSize', style.font.title, 'FontWeight', 'bold', 'Color', style.color.ink);
legend(ax, [h; h_ref], [compose('N_d = %g cm^{-3}', opt.ndLines_cm3(:)); {'two-stream: 5/6'}], ...
    'Location', 'northwest', 'Box', 'off', 'FontSize', style.font.note, 'TextColor', style.color.ink);


% -------------------------------------------------------------------
% ---- (c) the Twomey signal: change of T_SW per doubling of N_d ----
% -------------------------------------------------------------------

ax = nexttile(layout);  hold(ax, 'on');  set(ax, 'XScale', 'log');

% one doubling of the droplet number, centred on the reference: N_ref / sqrt(2) to N_ref * sqrt(2)
lwp_fine = logspace(log10(rt.lwp_gm2(1)), log10(rt.lwp_gm2(end)), 120)';
nd_low   = opt.refNd_cm3 / sqrt(2) + 0 * lwp_fine;
nd_high  = opt.refNd_cm3 * sqrt(2) + 0 * lwp_fine;

h = gobjects(3, 1);
for kk = 1:3
    mu0 = cosd(opt.szaLines_deg(kk)) + 0 * lwp_fine;
    dT  = rt.T_at(lwp_fine, nd_high, mu0) - rt.T_at(lwp_fine, nd_low, mu0);
    h(kk) = plot(ax, lwp_fine, dT, '-', 'Color', colors(kk, :), 'LineWidth', style.line.fit);
end

% two-stream estimate for the middle sun angle, from the calculated transmittance there
mu0   = cosd(opt.szaLines_deg(2)) + 0 * lwp_fine;
T_mid = rt.T_at(lwp_fine, opt.refNd_cm3 + 0 * lwp_fine, mu0);
h_two = plot(ax, lwp_fine, -T_mid .* (1 - T_mid) * log(2) / 3, '--', 'Color', style.color.reference, 'LineWidth', style.line.reference);

format_axes(ax, style);
xlim(ax, [rt.lwp_gm2(1), rt.lwp_gm2(end)]);
ylim(ax, [-0.08 0]);
apply_nice_log_ticks(ax, 'x');
xlabel(ax, 'Liquid water path (g m^{-2})', 'FontSize', style.font.label);
ylabel(ax, sprintf('Change of T_{SW} when N_d doubles (around %g cm^{-3})', opt.refNd_cm3), 'FontSize', style.font.label);
title(ax, '(c) The Twomey signal in transmittance', 'FontSize', style.font.title, 'FontWeight', 'bold', 'Color', style.color.ink);
legend(ax, [h; h_two], [compose(['sun at %g' char(176)], opt.szaLines_deg(:)); {sprintf('two-stream, sun at %g%s', opt.szaLines_deg(2), char(176))}], ...
    'Location', 'northwest', 'Box', 'off', 'FontSize', style.font.note, 'TextColor', style.color.ink);

exportgraphics(fig, png_path, 'Resolution', style.resolution_dpi);
close(fig);

end


function shade_scene_range(ax, mu0Range, yRange, style)
% grey band over the sun angles of the middle 90 % of the cloud scenes
patch(ax, mu0Range([1 2 2 1]), yRange([1 1 2 2]), style.color.band, 'EdgeColor', 'none', 'HandleVisibility', 'off');
text(ax, mean(mu0Range), yRange(1) + 0.03 * diff(yRange), 'middle 90 % of the scenes', ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', style.font.note, 'Color', style.color.inkSoft);
end


function format_axes(ax, style)
set(ax, 'FontSize', style.font.tick, 'TickDir', 'out', 'Box', 'off', ...
    'XColor', style.color.ink, 'YColor', style.color.ink, ...
    'YGrid', 'on', 'XGrid', 'on', 'GridColor', style.color.grid, 'GridAlpha', 1, ...
    'XMinorGrid', 'off', 'YMinorGrid', 'off', 'Layer', 'bottom');
end
