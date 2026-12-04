%% Figure: the droplet-number slope ACI_N under different rules for what counts as a cloud scene
%
% DESCRIPTION:
%   One panel per aerosol measure (CCN, accumulation-mode number). Each row
%   is one rule of coverage_rule_sensitivity.m (window length, fewest
%   passing minutes, fewest minutes with NDROP), with the rule used in the
%   rest of the script at the top. Per row:
%     filled marker  ACI_N from every window, with its 95 % interval
%     open marker    ACI_N without the windows whose NDROP N_d is below
%                    lowNd_cm3, with its interval
%   The text at the right gives the number of windows and of days.
%   Vertical lines mark zero and the slope reported by Pelayo et al.
%   (draft manuscript, Table S7) for the same aerosol measure.
%
% INPUTS:
%   result      - table from coverage_rule_sensitivity.m
%   reference   - struct with the fields value (1 x 2, the published slope
%                 for the two aerosols, in the order of the panels; NaN
%                 draws no line for that panel) and
%                 label (text for the legend)
%   lowNd_cm3   - the threshold of the open markers (cm-3), for the legend
%   style       - struct from aci_plot_style.m
%   png_path    - where to save the figure (PNG)
%
% OUTPUTS:
%   The saved PNG file. The figure is drawn invisibly and closed.
%
% DEPENDENCIES: EPCAPE/supersaturation/functions (new_figure.m)
%
% By Andrew John Buggee, with help from Claude
%%

function plot_coverage_sensitivity(result, reference, lowNd_cm3, style, png_path)

aerosols = unique(result.aerosol, 'stable');          % panel order: CCN, then N_acc
rules    = unique(result.rule, 'stable');             % row order: as given
n_rules  = numel(rules);
offset   = 0.17;                                      % vertical gap between the two markers of a row

% one x range for both panels, wide enough for every interval
all_limits = [result.ci_low; result.ci_high; result.ci_low_no_low; result.ci_high_no_low; reference.value(:); 0];
x_range = [min(all_limits), max(all_limits)];
x_range = x_range + [-0.08 0.08] * diff(x_range);
x_text  = x_range(2) + 0.02 * diff(x_range);          % where the counts are written

fig = new_figure('Visible', 'off', 'Units', 'inches', 'Position', [1 1 11.5 0.55 * n_rules + 1.9]);
panel_left = [0.25 0.635];
panel_width = 0.275;

for pp = 1:numel(aerosols)

    ax = axes(fig, 'Units', 'normalized', 'Position', [panel_left(pp) 0.22 panel_width 0.66]);
    hold(ax, 'on');
    rows = result(result.aerosol == aerosols(pp), :);

    % reference lines: zero, and the published slope
    xline(ax, 0, '-', 'Color', style.color.grid * 0.8, 'LineWidth', style.line.reference, 'HandleVisibility', 'off');
    h_ref = gobjects(0);                                % NaN = no published value for this panel
    if isfinite(reference.value(pp))
        h_ref = xline(ax, reference.value(pp), '--', 'Color', style.color.reference, 'LineWidth', style.line.reference);
    end

    for rr = 1:n_rules
        row = rows(rows.rule == rules(rr), :);
        if isempty(row), continue; end

        % every window: filled marker and its interval
        plot(ax, [row.ci_low row.ci_high], [rr rr] - offset / 2, '-', 'Color', style.color.blue, 'LineWidth', style.line.fit);
        h_all = plot(ax, row.slope, rr - offset / 2, 'o', 'MarkerSize', style.marker.bin + 1, ...
            'MarkerFaceColor', style.color.blue, 'MarkerEdgeColor', 'w', 'LineWidth', 1);

        % without the low-N_d windows: open marker and its interval
        plot(ax, [row.ci_low_no_low row.ci_high_no_low], [rr rr] + offset / 2, '-', 'Color', style.color.orange, 'LineWidth', style.line.fit);
        h_nolow = plot(ax, row.slope_no_low, rr + offset / 2, 'o', 'MarkerSize', style.marker.bin + 1, ...
            'MarkerFaceColor', 'w', 'MarkerEdgeColor', style.color.orange, 'LineWidth', 1.4);

        % counts
        text(ax, x_text, rr, sprintf('%d / %d', row.n_windows, row.n_days), 'FontSize', style.font.note, ...
            'Color', style.color.inkSoft, 'VerticalAlignment', 'middle', 'Clipping', 'off');
    end
    text(ax, x_text, 0.25, 'windows / days', 'FontSize', style.font.note, 'Color', style.color.inkSoft, ...
        'VerticalAlignment', 'middle', 'Clipping', 'off');

    set(ax, 'YDir', 'reverse', 'YTick', 1:n_rules, 'FontSize', style.font.tick, 'TickDir', 'out', 'Box', 'off', ...
        'XColor', style.color.ink, 'YColor', style.color.ink, 'XGrid', 'on', 'GridColor', style.color.grid, ...
        'GridAlpha', 1, 'Layer', 'bottom', 'TickLength', [0.01 0.01]);
    if pp == 1
        set(ax, 'YTickLabel', rules);
    else
        set(ax, 'YTickLabel', []);
    end
    xlim(ax, x_range);
    ylim(ax, [0.4, n_rules + 0.6]);
    xlabel(ax, 'ACI_N = d ln N_d / d ln aerosol  (NDROP)', 'FontSize', style.font.label);
    title(ax, sprintf('(%s) NDROP vs %s', char('a' + pp - 1), strrep(aerosols(pp), "N_acc", "N_{acc}")), 'FontSize', style.font.title, ...
        'FontWeight', 'bold', 'Color', style.color.ink);

    if pp == 1
        legend_text = {'every window', sprintf('without windows with N_d < %g cm^{-3}', lowNd_cm3), reference.label};
        legend(ax, [h_all, h_nolow, h_ref], legend_text(1:2 + numel(h_ref)), 'Orientation', 'horizontal', 'Box', 'off', 'FontSize', style.font.note, ...
            'TextColor', style.color.ink, 'Units', 'normalized', 'Position', [0.25 0.02 0.66 0.06]);
    end

end

exportgraphics(fig, png_path, 'Resolution', style.resolution_dpi);
close(fig);

end
