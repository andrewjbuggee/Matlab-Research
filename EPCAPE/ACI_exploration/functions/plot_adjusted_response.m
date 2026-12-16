%% Figure: the response to one predictor after the others have been held fixed by the regression
%
% DESCRIPTION:
%   One panel per fitted model. Each panel shows the response (for example
%   the shortwave transmittance) against one predictor (for example the
%   CCN concentration), after every sample has been moved to the same
%   value of the other predictors (liquid water path, sun angle) with
%   adjust_for_covariates.m. On top of the samples:
%     * the median and middle 50 % in equal-count bins of the predictor,
%       a model-free check of the fitted line
%     * the fitted line
%     * reference lines with given slopes through the middle of the data
%       (for example "no effect" and "the largest possible Twomey effect")
%
%   The model is linear in transformed variables (logarithms), but the
%   axes show physical units: the predictor on a logarithmic axis, and the
%   response transformed back with the function handle y_back.
%
% INPUTS:
%   panels   - struct array, one element per panel, with the fields
%                x                 predictor, physical units (> 0); the model
%                                  used ln(x)
%                y_adjusted        adjusted response in MODEL units
%                                  (adjust_for_covariates.m)
%                line              struct from adjust_for_covariates.m
%                y_back            function handle: model units -> plotted units
%                x_label, y_label  axis labels, with units
%                title             panel title
%                note              text printed in the panel (the fitted numbers)
%                reference_slopes  slopes of the reference lines, model units
%                                  per ln(x) (empty = none)
%                y_limits          y-axis limits in plotted units ([] = automatic)
%   opt      - struct with the fields
%                n_bins            number of equal-count bins of x
%                show_bins         true = draw the median and middle 50 % in the
%                                  equal-count bins (optional; default true)
%                reference_labels  cell array, legend entries of the reference lines
%                n_cols            number of panel columns
%                y_log             true = logarithmic y axis
%                note_position     'top' or 'bottom': corner (always left) of the
%                                  printed numbers; take the one without points
%                                  behind it (optional; default 'top')
%   style    - struct from aci_plot_style.m
%   png_path - where to save the figure (PNG)
%
% OUTPUTS:
%   The saved PNG file. The figure is drawn invisibly and closed.
%
% DEPENDENCIES: binned_statistics.m, apply_nice_log_ticks.m, EPCAPE/supersaturation/functions (new_figure.m)
%
% By Andrew John Buggee, with help from Claude
%%

function plot_adjusted_response(panels, opt, style, png_path)

n_panels = numel(panels);

% the binned medians are drawn unless the caller turns them off (older callers do not set the field)
show_bins = ~isfield(opt, 'show_bins') || opt.show_bins;

% the printed numbers go to the top left unless the caller asks for the bottom left
note_y = 0.97;  note_align = 'top';
if isfield(opt, 'note_position') && strcmp(opt.note_position, 'bottom')
    note_y = 0.03;  note_align = 'bottom';
end

n_cols = opt.n_cols;
n_rows = ceil(n_panels / n_cols);
reference_styles = {'--', ':', '-.'};                 % one line style per reference line

fig = new_figure('Visible', 'off', 'Units', 'inches', 'Position', [1 1 4.6 * n_cols, 3.7 * n_rows + 0.6]);
layout = tiledlayout(fig, n_rows, n_cols, 'TileSpacing', 'compact', 'Padding', 'compact');

legend_handles = gobjects(0);
legend_labels  = {};

for pp = 1:n_panels

    P = panels(pp);

    ax = nexttile(layout);
    hold(ax, 'on');
    set(ax, 'XScale', 'log');
    if opt.y_log
        set(ax, 'YScale', 'log');
    end

    shown = isfinite(P.y_adjusted) & isfinite(P.x) & P.x > 0;
    if nnz(shown) < 3
        text(ax, 0.5, 0.5, 'too few samples to fit', 'Units', 'normalized', 'HorizontalAlignment', 'center', ...
            'FontSize', style.font.note, 'Color', style.color.inkSoft);
        title(ax, P.title, 'FontSize', style.font.title, 'FontWeight', 'bold', 'Color', style.color.ink);
        continue
    end

    x = P.x(shown);
    y = P.y_back(P.y_adjusted(shown));                % plotted units


    % ----- every sample -----
    h_points = scatter(ax, x, y, style.marker.point, 'filled', ...
        'MarkerFaceColor', style.color.blue, 'MarkerFaceAlpha', 0.28, 'MarkerEdgeColor', 'none');


    % ----- reference lines through the middle of the data -----
    x_line = logspace(log10(prctile(x, 2)), log10(prctile(x, 98)), 60);
    h_refs = gobjects(numel(P.reference_slopes), 1);
    for rr = 1:numel(P.reference_slopes)
        y_model = P.line.y_center + P.reference_slopes(rr) * (log(x_line) - P.line.x_center);
        h_refs(rr) = plot(ax, x_line, P.y_back(y_model), reference_styles{rr}, ...
            'Color', style.color.reference, 'LineWidth', style.line.reference + 0.2);
    end


    % ----- the fitted line -----
    y_model = P.line.intercept + P.line.slope * log(x_line);
    h_fit = plot(ax, x_line, P.y_back(y_model), '-', 'Color', style.color.orange, 'LineWidth', style.line.fit + 0.4);


    % ----- medians in equal-count bins of the predictor (only if opt.show_bins) -----
    h_bins = gobjects(0);
    if show_bins
        bin_edges = prctile(x, linspace(0, 100, opt.n_bins + 1));
        B = binned_statistics(x, y, bin_edges);
        h_bins = errorbar(ax, B.x_median, B.y_median, B.y_median - B.y_p25, B.y_p75 - B.y_median, 'o', ...
            'Color', style.color.ink, 'MarkerFaceColor', 'w', 'MarkerSize', style.marker.bin, ...
            'LineWidth', 1.1, 'CapSize', 0);
    end


    % ----- axes and the numbers -----
    set(ax, 'FontSize', style.font.tick, 'TickDir', 'out', 'Box', 'off', ...
        'XColor', style.color.ink, 'YColor', style.color.ink, ...
        'XGrid', 'on', 'YGrid', 'on', 'GridColor', style.color.grid, 'GridAlpha', 1, ...
        'XMinorGrid', 'off', 'YMinorGrid', 'off', 'Layer', 'bottom');
    xlim(ax, prctile(x, [0.5 99.5]) .* [0.9 1.1]);
    if ~isempty(P.y_limits)
        ylim(ax, P.y_limits);
    elseif opt.y_log
        ylim(ax, prctile(y, [0.5 99.5]) .* [0.9 1.35]);       % head room for the note
    end
    apply_nice_log_ticks(ax, 'x');
    if opt.y_log
        apply_nice_log_ticks(ax, 'y');
    end
    xlabel(ax, P.x_label, 'FontSize', style.font.label);
    ylabel(ax, P.y_label, 'FontSize', style.font.label);
    title(ax, P.title, 'FontSize', style.font.title, 'FontWeight', 'bold', 'Color', style.color.ink);

    text(ax, 0.03, note_y, P.note, 'Units', 'normalized', 'VerticalAlignment', note_align, ...
        'FontSize', style.font.note, 'Color', style.color.ink, 'BackgroundColor', 'w', 'Margin', 2);

    % the legend is built once, from the first panel
    if isempty(legend_handles)
        legend_handles = [h_points, h_bins, h_fit, h_refs'];
        legend_labels  = [{'one sample, adjusted', 'median and middle 50 % in equal-count bins', 'fitted line'}, ...
                          reshape(opt.reference_labels(1:numel(h_refs)), 1, [])];
        if ~show_bins
            legend_labels(2) = [];                % no binned medians, so no legend entry for them
        end
    end

end

if ~isempty(legend_handles)
    lgd = legend(legend_handles, legend_labels, 'Orientation', 'horizontal', 'NumColumns', 3, ...
        'Box', 'off', 'FontSize', style.font.note, 'TextColor', style.color.ink);
    lgd.Layout.Tile = 'south';
end

exportgraphics(fig, png_path, 'Resolution', style.resolution_dpi);
close(fig);

end
