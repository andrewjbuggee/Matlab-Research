%% Small multiples of one or two y series against several x variables, with binned medians
%
% DESCRIPTION:
%   One panel per element of the struct array panels. Each panel shows the
%   samples (optional, as light grey points), the median of each y series
%   in equal-count bins of x (markers), and the 25th-75th percentile range
%   of y in each bin (vertical whiskers). Equal-count bins are used so that
%   every bin median rests on the same number of samples (my choice; the
%   bins come from the quantiles of x over the samples that have every
%   series). An optional horizontal reference line (for example y = 1, "the
%   two retrievals agree") and an optional reference line of a given slope
%   on log-log axes can be drawn. The lines under each panel title give the
%   number of samples and the Spearman rank correlation of every series
%   with x (outside the plot area, so that they never hide samples).
%
%   The figure is drawn invisibly and saved as a PNG (exporting a visible
%   figure has hung MATLAB; see show_saved_png.m).
%
% INPUTS:
%   panels - struct array, one element per panel, with the fields
%       x            x values (vector, NaN = missing)
%       y            y values: [n x n_series] matrix (one column per series)
%       series       1 x n_series cell of legend names ({} = no legend)
%       day          block label of every sample (local day), for the count
%                    of days in the note; [] = do not count days
%       x_label, y_label, title   text
%       x_log, y_log true = logarithmic axis
%       x_lims       [low high] of x, [] = from the data (1st-99th percentile)
%       y_lims       [low high] of y
%       show_points  true = draw the samples of series 1 as grey points
%       ref_y        y of a horizontal reference line (NaN = none)
%       ref_label    legend text of that line
%       slope        (optional) struct with the fields value, label: a line
%                    of that slope on log-log axes through the median x and
%                    median y of series 1 ([] = none)
%   opt    - struct with the fields
%       n_cols       number of panel columns
%       panel_in     [width height] of one panel, inches
%       n_bins       number of equal-count bins
%       min_count    fewest samples for a bin median to be drawn
%       unit_name    what one sample is, for the note ("scenes", "min")
%   style  - aci_plot_style()
%   png_path - where to save the figure
%
% DEPENDENCIES: new_figure.m (EPCAPE/supersaturation/functions),
%               binned_statistics.m, apply_nice_log_ticks.m
%
% By Andrew John Buggee, with help from Claude
%%

function plot_binned_panels(panels, opt, style, png_path)

n_panels = numel(panels);
n_cols = opt.n_cols;
n_rows = ceil(n_panels / n_cols);

fig = new_figure('Visible', 'off', 'Units', 'inches', ...
    'Position', [1 1 opt.panel_in(1) * n_cols + 0.4, opt.panel_in(2) * n_rows + 0.3]);
layout = tiledlayout(fig, n_rows, n_cols, 'TileSpacing', 'compact', 'Padding', 'compact');

% series colors in fixed order (never cycled): blue, then orange
series_color = [style.color.blue; style.color.orange];
point_color  = [0.62 0.62 0.60];                  % light grey for the samples

for pp = 1:n_panels

    P = panels(pp);
    x = P.x(:);
    Y = P.y;
    if isvector(Y)
        Y = Y(:);
    end
    n_series = size(Y, 2);
    if n_series > size(series_color, 1)
        error([newline, 'plot_binned_panels: at most %d series per panel', newline], size(series_color, 1));
    end

    ax = nexttile(layout);
    hold(ax, 'on');
    if P.x_log
        set(ax, 'XScale', 'log');
    end
    if P.y_log
        set(ax, 'YScale', 'log');
    end

    % samples that can be drawn: finite x (and positive on a log axis) and every series finite
    ok = isfinite(x) & all(isfinite(Y), 2);
    if P.x_log
        ok = ok & x > 0;
    end
    if P.y_log
        ok = ok & all(Y > 0, 2);
    end

    handles = gobjects(0);
    names = {};


    % ----- the samples (series 1), as light grey points -----
    if P.show_points
        scatter(ax, x(ok), Y(ok, 1), style.marker.point * 0.7, 'filled', ...
            'MarkerFaceColor', point_color, 'MarkerFaceAlpha', 0.35, 'MarkerEdgeColor', 'none');
    end


    % ----- the reference lines -----
    if isfield(P, 'ref_y') && isfinite(P.ref_y)
        handles(end + 1) = yline(ax, P.ref_y, '--', 'Color', style.color.reference, ...
            'LineWidth', style.line.reference); %#ok<AGROW>
        names{end + 1} = P.ref_label; %#ok<AGROW>
    end


    % ----- equal-count bins of x and the binned medians of every series -----
    edges = quantile(x(ok), linspace(0, 1, opt.n_bins + 1));
    edges = unique(edges);                        % ties (a variable with many equal values)
    if numel(edges) >= 2
        edges(end) = edges(end) * (1 + eps) + eps;    % so the largest sample is in the last bin
    end

    for ss = 1:n_series

        if numel(edges) < 2
            break
        end
        B = binned_statistics(x(ok), Y(ok, ss), edges, opt.min_count);

        % a small shift in x keeps the whiskers of two series apart (my choice)
        shift = 1;
        if n_series == 2
            if P.x_log
                shift = 1 + 0.025 * (2 * ss - 3);
            else
                shift = NaN;                      % handled additively below
            end
        end
        if isnan(shift)
            span = diff(prctile(x(ok), [1 99]));
            x_bin = B.x_median + 0.012 * span * (2 * ss - 3);
        else
            x_bin = B.x_median * shift;
        end

        plot(ax, [x_bin, x_bin]', [B.y_p25, B.y_p75]', '-', 'Color', series_color(ss, :), ...
            'LineWidth', 1.1);
        handles(end + 1) = plot(ax, x_bin, B.y_median, 'o-', 'Color', series_color(ss, :), ...
            'MarkerFaceColor', series_color(ss, :), 'MarkerEdgeColor', 'w', ...
            'MarkerSize', style.marker.bin, 'LineWidth', 1.1); %#ok<AGROW>
        if ~isempty(P.series)
            names{end + 1} = P.series{ss}; %#ok<AGROW>
        else
            names{end + 1} = 'median, 25th-75th percentile'; %#ok<AGROW>
        end

    end


    % ----- the axes -----
    if isempty(P.x_lims)
        x_lims = prctile(x(ok), [1 99]);
        if P.x_log
            x_lims = x_lims .* [0.9 1.1];
        else
            x_lims = x_lims + [-0.05 0.05] * diff(x_lims);
        end
    else
        x_lims = P.x_lims;
    end
    xlim(ax, x_lims);
    ylim(ax, P.y_lims);

    % a line of the given slope (log-log) through the medians of series 1
    if isfield(P, 'slope') && ~isempty(P.slope)
        x0 = median(x(ok));
        y0 = median(Y(ok, 1));
        x_line = logspace(log10(x_lims(1)), log10(x_lims(2)), 20);
        handles(end + 1) = plot(ax, x_line, y0 * (x_line / x0) .^ P.slope.value, ':', ...
            'Color', style.color.ink, 'LineWidth', style.line.reference + 0.3); %#ok<AGROW>
        names{end + 1} = P.slope.label; %#ok<AGROW>
    end

    set(ax, 'FontSize', style.font.tick, 'TickDir', 'out', 'Box', 'off', ...
        'XColor', style.color.ink, 'YColor', style.color.ink, ...
        'XGrid', 'on', 'YGrid', 'on', 'GridColor', style.color.grid, 'GridAlpha', 1, 'Layer', 'top');
    if P.x_log
        apply_nice_log_ticks(ax, 'x');
    end
    if P.y_log
        apply_nice_log_ticks(ax, 'y');
    end
    xlabel(ax, P.x_label, 'FontSize', style.font.label);
    ylabel(ax, P.y_label, 'FontSize', style.font.label);
    title(ax, P.title, 'FontSize', style.font.title, 'FontWeight', 'bold', 'Color', style.color.ink);


    % ----- the numbers: Spearman rho of every series with x, and the count -----
    lines = cell(1, n_series + 1);
    if ~isempty(P.day)
        lines{1} = sprintf('%d %s on %d days', nnz(ok), opt.unit_name, numel(unique(P.day(ok))));
    else
        lines{1} = sprintf('%d %s', nnz(ok), opt.unit_name);
    end
    for ss = 1:n_series
        rho = NaN;
        if nnz(ok) >= 3
            rho = corr(x(ok), Y(ok, ss), 'Type', 'Spearman');
        end
        if n_series > 1 && ~isempty(P.series)
            lines{ss + 1} = sprintf('%s: \\rho = %+.2f', P.series{ss}, rho);
        else
            lines{ss + 1} = sprintf('Spearman \\rho = %+.2f', rho);
        end
    end
    % under the title, outside the plot area, so that the numbers never hide samples
    % (a note with a white background inside the axes hid some of the grey points)
    subtitle(ax, lines, 'FontSize', style.font.note, 'Color', style.color.ink);

    if ~isempty(handles)
        legend(ax, handles, names, 'Location', 'southeast', 'Box', 'off', ...
            'FontSize', style.font.note, 'TextColor', style.color.ink);
    end

end

exportgraphics(fig, png_path, 'Resolution', style.resolution_dpi);
close(fig);

end
