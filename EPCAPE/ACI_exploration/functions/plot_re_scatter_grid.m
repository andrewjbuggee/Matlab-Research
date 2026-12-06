%% Grid of scatter panels comparing two retrievals of the same quantity (y against x, with a 1:1 line)
%
% DESCRIPTION:
%   Draws one panel per element of the struct array panels. Each panel is
%   either a density plot (a 2-D histogram, for many 1-min samples, where
%   single points would hide each other) or a plain scatter of points (for
%   the scene windows). Reference lines y = slope * x (the 1:1 line, and
%   any other expectation) are drawn through the whole panel. The lines
%   under each panel title give the number of samples and days, then the
%   median ratio y / x and the Spearman rank correlation rho of each
%   series. They sit outside the plot area, because a note with a white
%   background inside it hid samples. The legend has no box and no
%   background, so samples under it stay visible. The figure is drawn
%   invisibly and saved as a PNG (exporting a visible figure has hung
%   MATLAB; see show_saved_png.m).
%
% INPUTS:
%   panels - struct array, one element per panel, with the fields
%       x, y        values (vectors of the same length; NaN = missing)
%       y2          (optional, [] = none) a second series against the same x
%       day         block label of every sample (e.g. local day) for the
%                   count of days; [] = do not count days
%       kind        "density" or "points"
%       log         true = logarithmic axes
%       lims        [low high] for both axes (same units)
%       x_label, y_label, title   text
%       series      (optional) 1 x 2 cell: legend names of y and y2 (used
%                   when y2 is given; a single series gets no legend entry,
%                   because the line under the title already names it)
%       lines       struct array of reference lines y = slope * x, with the
%                   fields slope, label, color (1 x 3), style ('--', ':', '-')
%       unit_name   what one sample is, for the count ("min", "scenes")
%       legend_loc  (optional) legend location, "southeast" (default) or any
%                   other location legend.m accepts inside the axes ("northwest", ...)
%   opt    - struct with the fields
%       n_cols      number of panel columns
%       panel_in    [width height] of one panel, inches
%       n_bins      bins per axis of the density plots
%   style  - aci_plot_style()
%   png_path - where to save the figure
%
% DEPENDENCIES: new_figure.m (EPCAPE/supersaturation/functions), apply_nice_log_ticks.m
%
% By Andrew John Buggee, with help from Claude
%%

function plot_re_scatter_grid(panels, opt, style, png_path)

n_panels = numel(panels);
n_cols = opt.n_cols;
n_rows = ceil(n_panels / n_cols);

fig = new_figure('Visible', 'off', 'Units', 'inches', ...
    'Position', [1 1 opt.panel_in(1) * n_cols + 0.6, opt.panel_in(2) * n_rows + 0.4]);
layout = tiledlayout(fig, n_rows, n_cols, 'TileSpacing', 'compact', 'Padding', 'compact');

% single-hue ramp for the density plots, light (few samples) to dark (many);
% the dark end is the "high" blue of the style
ramp = interp1([0 0.5 1], [0.88 0.93 0.99; style.color.ordinal3(2, :); style.color.ordinal3(3, :)], ...
               linspace(0, 1, 256));

for pp = 1:n_panels

    P = panels(pp);
    x = P.x(:);
    y = P.y(:);
    has_y2 = isfield(P, 'y2') && ~isempty(P.y2);
    if has_y2
        y2 = P.y2(:);
    end

    ax = nexttile(layout);
    hold(ax, 'on');
    if P.log
        set(ax, 'XScale', 'log', 'YScale', 'log');
    end

    ok = isfinite(x) & isfinite(y) & x > 0 & y > 0;
    handles = gobjects(0);
    names = {};


    % ----- the samples -----
    switch P.kind

        case "density"

            if P.log
                edges = logspace(log10(P.lims(1)), log10(P.lims(2)), opt.n_bins + 1);
            else
                edges = linspace(P.lims(1), P.lims(2), opt.n_bins + 1);
            end
            counts = histcounts2(x(ok), y(ok), edges, edges);      % [x bins, y bins]
            c = log10(counts');                                    % rows = y, columns = x
            c(counts' == 0) = NaN;                                 % empty cells stay white
            % pcolor colors the cell between vertices (j, i) and (j+1, i+1) with C(i, j) and
            % ignores the last row and column of C, so C is padded to the size of the vertex grid
            h = pcolor(ax, edges, edges, [c, nan(size(c, 1), 1); nan(1, size(c, 2) + 1)]);
            h.EdgeColor = 'none';
            colormap(ax, ramp);
            cb = colorbar(ax);
            cb.Label.String = sprintf('%s per cell', P.unit_name);
            cb.FontSize = style.font.note;
            cb.Color = style.color.inkSoft;
            top_count = max(counts(:));
            ticks = [1 3 10 30 100 300 1000 3000 10000];
            ticks = ticks(ticks <= max(top_count, 1));
            cb.Ticks = log10(ticks);
            cb.TickLabels = string(ticks);
            clim(ax, [0, log10(max(top_count, 2))]);

        case "points"

            % the second series is drawn first, so that the first lies on top of it
            % (the first is usually the one with less scatter); the legend keeps the order 1, 2
            if has_y2
                ok2 = isfinite(x) & isfinite(y2) & x > 0 & y2 > 0;
                h2 = scatter(ax, x(ok2), y2(ok2), style.marker.point, 'filled', ...
                    'MarkerFaceColor', style.color.orange, 'MarkerFaceAlpha', 0.35, 'MarkerEdgeColor', 'none');
            end
            h1 = scatter(ax, x(ok), y(ok), style.marker.point, 'filled', ...
                'MarkerFaceColor', style.color.blue, 'MarkerFaceAlpha', 0.35, 'MarkerEdgeColor', 'none');
            % two series need legend entries to tell them apart; a single series does
            % not (the count under the title says what the points are)
            if has_y2
                handles(end + 1) = h1;
                handles(end + 1) = h2;
                names = {series_name(P, 1), series_name(P, 2)};
            end

        otherwise
            error([newline, 'plot_re_scatter_grid: kind must be "density" or "points"', newline]);
    end


    % ----- reference lines y = slope * x -----
    x_line = P.lims;
    if P.log
        x_line = logspace(log10(P.lims(1)), log10(P.lims(2)), 50);
    end
    for ll = 1:numel(P.lines)
        L = P.lines(ll);
        handles(end + 1) = plot(ax, x_line, L.slope * x_line, L.style, 'Color', L.color, ...
            'LineWidth', style.line.reference + 0.3); %#ok<AGROW>
        names{end + 1} = L.label; %#ok<AGROW>
    end


    % ----- axes -----
    set(ax, 'FontSize', style.font.tick, 'TickDir', 'out', 'Box', 'off', ...
        'XColor', style.color.ink, 'YColor', style.color.ink, ...
        'XGrid', 'on', 'YGrid', 'on', 'GridColor', style.color.grid, 'GridAlpha', 1, 'Layer', 'top');
    xlim(ax, P.lims);
    ylim(ax, P.lims);
    axis(ax, 'square');
    if P.log
        apply_nice_log_ticks(ax, 'x');
        apply_nice_log_ticks(ax, 'y');
    end
    xlabel(ax, P.x_label, 'FontSize', style.font.label);
    ylabel(ax, P.y_label, 'FontSize', style.font.label);
    title(ax, P.title, 'FontSize', style.font.title, 'FontWeight', 'bold', 'Color', style.color.ink);


    % ----- the numbers, under the title: the count once, then the median ratio and rho of each series -----
    % (outside the plot area: a note with a white background inside it hid the low MFRSR radii in
    % the panel against the fixed-N_d radius, where the samples fill every corner)
    numbers = {count_note(x, y, P), stats_note(x, y, P, 1)};
    if has_y2
        numbers{end + 1} = stats_note(x, y2, P, 2);
    end
    subtitle(ax, numbers, 'FontSize', style.font.note, 'Color', style.color.ink);

    % ----- the legend: no box and no background, so the samples under it stay visible -----
    legend_loc = 'southeast';
    if isfield(P, 'legend_loc') && strlength(string(P.legend_loc)) > 0
        legend_loc = char(P.legend_loc);
    end
    if ~isempty(handles)
        legend(ax, handles, names, 'Location', legend_loc, 'Box', 'off', 'FontSize', style.font.note, ...
            'TextColor', style.color.ink);
    end

end

exportgraphics(fig, png_path, 'Resolution', style.resolution_dpi);
close(fig);

end




% ===================================================================
% ========================= Local functions =========================
% ===================================================================

function name = series_name(P, k)
% legend name of series k (1 = y, 2 = y2)
if isfield(P, 'series') && numel(P.series) >= k
    name = P.series{k};
else
    name = char(P.unit_name);
end
end


function note = count_note(x, y, P)
% number of samples (and days) with both x and y
ok = isfinite(x) & isfinite(y) & x > 0 & y > 0;
if ~isempty(P.day)
    note = sprintf('%d %s, %d days', nnz(ok), P.unit_name, numel(unique(P.day(ok))));
else
    note = sprintf('%d %s', nnz(ok), P.unit_name);
end
end


function note = stats_note(x, y, P, k)
% median ratio y/x and Spearman rank correlation of series k
ok = isfinite(x) & isfinite(y) & x > 0 & y > 0;
if nnz(ok) < 3
    note = sprintf('%s: too few samples', series_name(P, k));
    return
end
rho = corr(x(ok), y(ok), 'Type', 'Spearman');
ratio = median(y(ok) ./ x(ok));
prefix = '';
if isfield(P, 'series') && numel(P.series) >= 2
    prefix = [series_name(P, k), ': '];
end
note = sprintf('%sy/x = %.2f, \\rho = %.2f', prefix, ratio, rho);
end
