%% Four panels describing the cloud depth and the adiabaticity of the cloud scenes
%
% DESCRIPTION:
%   (a) cloud depth against liquid water path (log-log), with the depth of
%       a cloud of adiabaticity f_ad at that LWP, H = (2 LWP / (f_ad c_w))^(1/2)
%       (the inverse of Wood's 2005 LWP_ad = (1/2) c_w H^2, written for f_ad;
%       the rearrangement is mine), for f_ad = 1, 0.5 and 0.25;
%   (b) the distribution of f_ad, with the range 0-1.2 that McComiskey et
%       al. (2009, Sec. 4.2.4) treat as physical shaded;
%   (c) f_ad against liquid water path, with binned medians and their
%       25th-75th percentile range;
%   (d) the distribution of (base of the lowest radar hydrometeor layer)
%       minus (ceilometer cloud base), the drizzle proxy, with its threshold.
%   The numbers (count, medians, shares) are written under each title, never
%   inside the plot area, so that they hide no data.
%
% INPUTS:
%   P - struct with the fields
%       lwp_gm2          liquid water path of each scene (g m-2)
%       depth_m          cloud depth of each scene (m)
%       f_ad             adiabaticity of each scene
%       cw_gm4           median Gamma_ad of the scenes (g m-4), for the curves in (a)
%       drizzle_dz_m     radar layer base - ceilometer base of each scene (m)
%       drizzle_dz_limit_m   the drizzle threshold (negative, m)
%       f_ad_window      [low high] range shaded in (b), e.g. [0 1.2]
%       n_bins           equal-count bins for the medians in (c)
%   style    - aci_plot_style()
%   png_path - where to save the figure
%
% DEPENDENCIES: new_figure.m (EPCAPE/supersaturation/functions), apply_nice_log_ticks.m,
%               binned_statistics.m
%
% By Andrew John Buggee, with help from Claude
%%

function plot_cloud_depth_adiabaticity(P, style, png_path)

fig = new_figure('Visible', 'off', 'Units', 'inches', 'Position', [1 1 8.4 7.6]);
layout = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
grey = [0.62 0.62 0.60];                          % the samples, light grey

lwp = P.lwp_gm2(:);  H = P.depth_m(:);  f = P.f_ad(:);  dz = P.drizzle_dz_m(:);


% ----- (a) depth against LWP -----
ax = nexttile(layout);  hold(ax, 'on');  set(ax, 'XScale', 'log', 'YScale', 'log');
ok = isfinite(lwp) & isfinite(H) & lwp > 0 & H > 0;
scatter(ax, lwp(ok), H(ok), style.marker.point, 'filled', 'MarkerFaceColor', grey, ...
    'MarkerFaceAlpha', 0.45, 'MarkerEdgeColor', 'none', 'HandleVisibility', 'off');
lwp_line = logspace(log10(min(lwp(ok))), log10(max(lwp(ok))), 50);
f_lines = [1 0.5 0.25];  line_style = {'-', '--', ':'};
h = gobjects(1, numel(f_lines));
for ll = 1:numel(f_lines)
    h(ll) = plot(ax, lwp_line, sqrt(2 * lwp_line / (f_lines(ll) * P.cw_gm4)), line_style{ll}, ...
        'Color', style.color.ink, 'LineWidth', style.line.reference + 0.2);
end
b = [ones(nnz(ok), 1), log(lwp(ok))] \ log(H(ok));        % log-log slope (ordinary least squares)
legend(ax, h, compose('f_{ad} = %g', f_lines), 'Location', 'northwest', 'Box', 'off', ...
    'FontSize', style.font.note, 'TextColor', style.color.ink);
finish_axes(ax, style, true, true);
xlabel(ax, 'LWP, MWRRET v2 (g m^{-2})', 'FontSize', style.font.label);
ylabel(ax, 'cloud depth H (m)', 'FontSize', style.font.label);
title(ax, '(a) Cloud depth and liquid water path', 'FontSize', style.font.title, 'Color', style.color.ink);
subtitle(ax, {sprintf('%d scenes', nnz(ok)), sprintf('log-log slope %.2f (adiabatic: 0.50)', b(2))}, ...
    'FontSize', style.font.note, 'Color', style.color.ink);


% ----- (b) distribution of f_ad -----
ax = nexttile(layout);  hold(ax, 'on');
okf = isfinite(f) & f > 0;
f_top = 5;                                          % values above go into the last bin
edges = 0:0.1:f_top;
counts = histcounts(min(f(okf), f_top - 1e-9), edges);
y_top = max(counts) * 1.08;
patch(ax, P.f_ad_window([1 2 2 1]), [0 0 y_top y_top], style.color.band, 'EdgeColor', 'none', ...
    'HandleVisibility', 'off');
histogram(ax, 'BinEdges', edges, 'BinCounts', counts, 'FaceColor', style.color.blue, 'EdgeColor', 'w', ...
    'FaceAlpha', 0.9);
xline(ax, 1, '-', 'Color', style.color.reference, 'LineWidth', style.line.reference, 'HandleVisibility', 'off');
xline(ax, median(f(okf)), '--', 'Color', style.color.ink, 'LineWidth', style.line.reference + 0.2, ...
    'HandleVisibility', 'off');
xlim(ax, [0 f_top]);  ylim(ax, [0 y_top]);
finish_axes(ax, style, false, false);
xlabel(ax, 'adiabaticity f_{ad} = LWP / LWP_{ad} (last bin: 5 and above)', 'FontSize', style.font.label);
ylabel(ax, 'scenes', 'FontSize', style.font.label);
title(ax, '(b) Adiabaticity', 'FontSize', style.font.title, 'Color', style.color.ink);
in_window = f(okf) >= P.f_ad_window(1) & f(okf) <= P.f_ad_window(2);
subtitle(ax, {sprintf('%d scenes, median %.2f (dashed), IQR %.2f-%.2f', nnz(okf), median(f(okf)), prctile(f(okf), [25 75])), ...
    sprintf('%.0f %% inside %.1f-%.1f (shaded)', 100 * mean(in_window), P.f_ad_window)}, ...
    'FontSize', style.font.note, 'Color', style.color.ink);


% ----- (c) f_ad against LWP -----
ax = nexttile(layout);  hold(ax, 'on');  set(ax, 'XScale', 'log', 'YScale', 'log');
ok = isfinite(lwp) & isfinite(f) & lwp > 0 & f > 0;
scatter(ax, lwp(ok), f(ok), style.marker.point, 'filled', 'MarkerFaceColor', grey, ...
    'MarkerFaceAlpha', 0.45, 'MarkerEdgeColor', 'none');
yline(ax, 1, '-', 'Color', style.color.reference, 'LineWidth', style.line.reference);
bin_edges = unique(quantile(lwp(ok), linspace(0, 1, P.n_bins + 1)));
bin_edges(end) = bin_edges(end) * (1 + eps);
S = binned_statistics(lwp(ok), f(ok), bin_edges, 8);
errorbar(ax, S.x_median, S.y_median, S.y_median - S.y_p25, S.y_p75 - S.y_median, 'o-', ...
    'Color', style.color.blue, 'MarkerFaceColor', style.color.blue, 'MarkerEdgeColor', 'w', ...
    'MarkerSize', style.marker.bin, 'LineWidth', style.line.fit, 'CapSize', 0);
rho = corr(lwp(ok), f(ok), 'Type', 'Spearman');
finish_axes(ax, style, true, true);
xlabel(ax, 'LWP, MWRRET v2 (g m^{-2})', 'FontSize', style.font.label);
ylabel(ax, 'f_{ad}', 'FontSize', style.font.label);
title(ax, '(c) Adiabaticity and liquid water path', 'FontSize', style.font.title, 'Color', style.color.ink);
subtitle(ax, {sprintf('%d scenes, Spearman \\rho = %+.2f', nnz(ok), rho), ...
    'blue: median and 25th-75th percentile in equal-count bins'}, 'FontSize', style.font.note, 'Color', style.color.ink);


% ----- (d) the drizzle proxy -----
ax = nexttile(layout);  hold(ax, 'on');
okd = isfinite(dz);
dz_lims = [-400 150];
edges = dz_lims(1):10:dz_lims(2);
counts = histcounts(min(max(dz(okd), dz_lims(1) + 1e-9), dz_lims(2) - 1e-9), edges);
histogram(ax, 'BinEdges', edges, 'BinCounts', counts, 'FaceColor', style.color.blue, 'EdgeColor', 'w', ...
    'FaceAlpha', 0.9);
xline(ax, P.drizzle_dz_limit_m, '--', 'Color', style.color.orange, 'LineWidth', style.line.fit);
xlim(ax, dz_lims);
finish_axes(ax, style, false, false);
xlabel(ax, 'radar layer base - ceilometer base (m)', 'FontSize', style.font.label);
ylabel(ax, 'scenes', 'FontSize', style.font.label);
title(ax, '(d) Hydrometeors below the cloud base (drizzle proxy)', 'FontSize', style.font.title, 'Color', style.color.ink);
subtitle(ax, {sprintf('%d scenes, median %+.0f m', nnz(okd), median(dz(okd))), ...
    sprintf('%.0f %% below the threshold of %+.0f m (orange)', 100 * mean(dz(okd) < P.drizzle_dz_limit_m), ...
    P.drizzle_dz_limit_m), 'the end bins hold the values beyond the axis'}, 'FontSize', style.font.note, 'Color', style.color.ink);

exportgraphics(fig, png_path, 'Resolution', style.resolution_dpi);
close(fig);

end



% ===================================================================
% ========================= Local functions =========================
% ===================================================================

function finish_axes(ax, style, x_log, y_log)
% common axis styling
set(ax, 'FontSize', style.font.tick, 'TickDir', 'out', 'Box', 'off', ...
    'XColor', style.color.ink, 'YColor', style.color.ink, ...
    'XGrid', 'on', 'YGrid', 'on', 'GridColor', style.color.grid, 'GridAlpha', 1, 'Layer', 'top');
if x_log
    apply_nice_log_ticks(ax, 'x');
end
if y_log
    apply_nice_log_ticks(ax, 'y');
end
end
