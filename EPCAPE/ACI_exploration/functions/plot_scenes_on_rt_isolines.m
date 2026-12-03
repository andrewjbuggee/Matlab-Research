%% Figure: the cloud scenes, grouped by aerosol, on the model's lines of constant droplet number
%
% DESCRIPTION:
%   The plane is SW transmittance against liquid water path, for one sun
%   angle. In that plane the radiative transfer model draws one curve for
%   each droplet number: more droplets, lower curve. The observed cloud
%   scenes are placed in the same plane after being moved to the same sun
%   angle with the model (the caller does that; see T_ref below), and are
%   summarized as medians in bins of liquid water path, separately for
%   the groups of low, middle and high aerosol.
%
%   HOW TO READ IT
%   If aerosol acted only through the droplet number (the Twomey effect),
%   the medians of each aerosol group would follow one of the model's
%   curves, and the high-aerosol group would follow a curve of larger
%   droplet number than the low-aerosol group. The vertical distance
%   between the groups, read against the spacing of the model curves,
%   shows how large a change in droplet number the radiation implies.
%
% INPUTS:
%   rt       - struct from transmittance_grid_interpolant.m
%   panels   - struct array, one element per panel, with the fields
%                lwp_gm2  liquid water path of every scene (g m-2)
%                T_ref    SW transmittance of every scene at the reference sun angle
%                group    group number of every scene, 1 (lowest aerosol) ... n (highest); NaN = none
%                edges    the group boundaries, in the units of the aerosol measure
%                name     name of the aerosol measure
%                units    its units, as text
%   opt      - struct with the fields
%                refSza_deg       the sun angle of the plane (degrees)
%                isoNd_cm3        droplet numbers of the model curves (cm-3)
%                lwpBinEdges_gm2  LWP bins for the medians (g m-2)
%                minBinCount      fewest scenes for a median to be drawn
%   style    - struct from aci_plot_style.m
%   png_path - where to save the figure (PNG)
%
% OUTPUTS:
%   The saved PNG file. The figure is drawn invisibly and closed.
%
% DEPENDENCIES: binned_statistics.m, group_names.m, EPCAPE/supersaturation/functions (new_figure.m)
%
% By Andrew John Buggee, with help from Claude
%%

function plot_scenes_on_rt_isolines(rt, panels, opt, style, png_path)

n_panels = numel(panels);
mu0_ref  = cosd(opt.refSza_deg);

% the model curves: a fine LWP axis across the bins, inside the calculated grid
lwp_low  = max(opt.lwpBinEdges_gm2(1), rt.lwp_gm2(1));
lwp_high = min(opt.lwpBinEdges_gm2(end), rt.lwp_gm2(end));
lwp_fine = logspace(log10(lwp_low), log10(lwp_high), 120)';

fig = new_figure('Visible', 'off', 'Units', 'inches', 'Position', [1 1 6.4 * n_panels, 4.9]);
layout = tiledlayout(fig, 1, n_panels, 'TileSpacing', 'compact', 'Padding', 'compact');

for pp = 1:n_panels

    ax = nexttile(layout);  hold(ax, 'on');  set(ax, 'XScale', 'log');

    % ----- the model's curves of constant droplet number -----
    for kk = 1:numel(opt.isoNd_cm3)
        T_iso = rt.T_at(lwp_fine, opt.isoNd_cm3(kk) + 0 * lwp_fine, mu0_ref + 0 * lwp_fine);
        h_iso = plot(ax, lwp_fine, T_iso, '-', 'Color', style.color.reference, 'LineWidth', 0.8);
        % the droplet number of each curve, written at its right-hand end
        text(ax, lwp_fine(end) * 1.03, T_iso(end), sprintf('%g', opt.isoNd_cm3(kk)), ...
            'FontSize', style.font.note, 'Color', style.color.inkSoft, 'VerticalAlignment', 'middle');
    end
    text(ax, lwp_fine(end) * 1.03, rt.T_at(lwp_fine(end), opt.isoNd_cm3(1), mu0_ref) + 0.055, 'N_d (cm^{-3})', ...
        'FontSize', style.font.note, 'Color', style.color.inkSoft, 'VerticalAlignment', 'middle');

    % ----- the observed medians of each aerosol group -----
    n_groups = numel(panels(pp).edges) - 1;
    [names, split_name, colors] = group_names(n_groups, style);

    h = gobjects(n_groups, 1);
    labels = cell(n_groups, 1);
    for gg = 1:n_groups
        in_group = panels(pp).group == gg & isfinite(panels(pp).T_ref);
        B = binned_statistics(panels(pp).lwp_gm2(in_group), panels(pp).T_ref(in_group), opt.lwpBinEdges_gm2, opt.minBinCount);
        shown = isfinite(B.y_median);

        % the middle 50 % of each bin, as a thin vertical bar
        for bb = find(shown)'
            plot(ax, B.x_median([bb bb]), [B.y_p25(bb) B.y_p75(bb)], '-', 'Color', [colors(gg, :) 0.45], 'LineWidth', 1.0);
        end
        plot(ax, B.x_median(shown), B.y_median(shown), '-', 'Color', 'w', 'LineWidth', style.line.fit + 2);
        h(gg) = plot(ax, B.x_median(shown), B.y_median(shown), '-o', 'Color', colors(gg, :), 'LineWidth', style.line.fit, ...
            'MarkerFaceColor', colors(gg, :), 'MarkerEdgeColor', 'w', 'MarkerSize', style.marker.bin + 1);

        labels{gg} = sprintf('%s %s: %.0f - %.0f %s  (n = %d)', names(gg), split_name, ...
            panels(pp).edges(gg), panels(pp).edges(gg + 1), panels(pp).units, nnz(in_group));
    end

    set(ax, 'FontSize', style.font.tick, 'TickDir', 'out', 'Box', 'off', ...
        'XColor', style.color.ink, 'YColor', style.color.ink, ...
        'YGrid', 'on', 'XGrid', 'on', 'GridColor', style.color.grid, 'GridAlpha', 1, 'XMinorGrid', 'off', 'Layer', 'bottom', ...
        'XTick', opt.lwpBinEdges_gm2);
    xlim(ax, [opt.lwpBinEdges_gm2(1), opt.lwpBinEdges_gm2(end) * 1.22]);     % room for the curve labels
    ylim(ax, [0 0.9]);
    xlabel(ax, 'Liquid water path (g m^{-2})', 'FontSize', style.font.label);
    if pp == 1
        ylabel(ax, sprintf('SW transmittance, sun at %.0f%s', opt.refSza_deg, char(176)), 'FontSize', style.font.label);
    end
    title(ax, sprintf('Scenes grouped by %s', panels(pp).name), 'FontSize', style.font.title, 'FontWeight', 'bold', 'Color', style.color.ink);
    legend(ax, [h; h_iso], [labels; {'libRadtran, constant droplet number'}], 'Location', 'northeast', 'Box', 'off', ...
        'FontSize', style.font.note, 'TextColor', style.color.ink);

end

exportgraphics(fig, png_path, 'Resolution', style.resolution_dpi);
close(fig);

end
