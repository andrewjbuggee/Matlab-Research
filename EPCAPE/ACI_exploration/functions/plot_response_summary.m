%% Figure: fitted aerosol coefficients of many models and subsets, side by side (forest plot)
%
% DESCRIPTION:
%   One line per fitted model: a marker at the fitted coefficient and a
%   horizontal bar for its confidence interval, with the number of scenes
%   and days behind it written at the right. The lines are grouped under
%   section headings. A shaded band marks a reference range (for example
%   the range the Twomey effect allows) and a vertical line marks zero.
%
%   A FILLED marker means the confidence interval excludes zero; an OPEN
%   marker means it includes zero. The fill is the cue, so the figure can
%   be read without relying on color.
%
%   Caution for the reader of the figure: with this many subsets, a few
%   intervals will exclude zero by chance alone. The figure is for seeing
%   whether the sign and size are CONSISTENT across subsets, not for
%   counting significant results.
%
% INPUTS:
%   rows     - table with one row per fitted model, in the order to draw:
%                section    heading the row belongs under (string)
%                label      row label (string)
%                estimate, ci_low, ci_high
%                n, n_days  scenes and days behind the fit
%   opt      - struct with the fields
%                x_label      x-axis label
%                band         [low high] of the shaded reference range ([] = none)
%                band_label   text written above the band
%                x_limits     x-axis limits ([] = automatic)
%                title        figure title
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

function plot_response_summary(rows, opt, style, png_path)


% -------------------------------------------------------------------
% -------- Vertical position of every row and section heading -------
% -------------------------------------------------------------------

n_rows = height(rows);
row_y = zeros(n_rows, 1);                              % y position of each model row
heading_y = [];                                        % y position of each heading
heading_text = strings(0);

y = 0;
previous_section = "";
for rr = 1:n_rows
    if rows.section(rr) ~= previous_section
        y = y + 1.4;                                   % a gap, then the heading
        heading_y(end + 1) = y;                        %#ok<AGROW>  (a handful of headings)
        heading_text(end + 1) = rows.section(rr);      %#ok<AGROW>
        previous_section = rows.section(rr);
    end
    y = y + 1;
    row_y(rr) = y;
end
y_max = y + 1;



% -------------------------------------------------------------------
% ----------------------------- Axes --------------------------------
% -------------------------------------------------------------------

% The row labels are written to the left of the axes and the numbers to the
% right, so the margins are set in inches: wide enough for the longest label
% and for the longest line of numbers at the font sizes of aci_plot_style.m.
fig_width_in    = 11.0;
left_margin_in  = 3.25;                                % row labels and section headings
right_margin_in = 3.95;                                % estimate, interval and sample size
bottom_margin_in = 0.85;                               % x label and the note about the markers
top_margin_in    = 0.40;                               % title
row_height_in    = 0.23;                               % height of one row

fig_height_in = bottom_margin_in + top_margin_in + row_height_in * y_max;
fig = new_figure('Visible', 'off', 'Units', 'inches', 'Position', [1 1 fig_width_in fig_height_in]);
ax = axes(fig, 'Units', 'inches', 'Position', [left_margin_in, bottom_margin_in, ...
    fig_width_in - left_margin_in - right_margin_in, row_height_in * y_max]);
hold(ax, 'on');

if isempty(opt.x_limits)
    finite_low  = rows.ci_low(isfinite(rows.ci_low));
    finite_high = rows.ci_high(isfinite(rows.ci_high));
    x_limits = [min([finite_low; 0]), max([finite_high; 0])];
    x_limits = x_limits + [-0.08 0.08] * diff(x_limits);
else
    x_limits = opt.x_limits;
end

% the shaded reference range and the zero line, behind everything
if ~isempty(opt.band)
    patch(ax, opt.band([1 2 2 1]), [0 0 y_max y_max], style.color.band, 'EdgeColor', 'none');
    text(ax, mean(opt.band), 0.35, opt.band_label, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', ...
        'FontSize', style.font.note, 'Color', style.color.inkSoft);
end
plot(ax, [0 0], [0 y_max], '-', 'Color', style.color.reference, 'LineWidth', style.line.reference);



% -------------------------------------------------------------------
% --------------------------- The rows ------------------------------
% -------------------------------------------------------------------

for rr = 1:n_rows

    has_fit = isfinite(rows.estimate(rr));

    % row label, left of the axes
    text(ax, x_limits(1), row_y(rr), rows.label(rr) + "   ", 'HorizontalAlignment', 'right', ...
        'VerticalAlignment', 'middle', 'FontSize', style.font.tick, 'Color', style.color.ink, 'Clipping', 'off');

    % sample size, right of the axes
    if has_fit
        size_text = sprintf('   %+.2f  [%+.2f, %+.2f]    n = %d, %d days', rows.estimate(rr), ...
            rows.ci_low(rr), rows.ci_high(rr), rows.n(rr), rows.n_days(rr));
    else
        size_text = '   too few scenes to fit';
    end
    text(ax, x_limits(2), row_y(rr), size_text, 'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle', ...
        'FontSize', style.font.note, 'Color', style.color.inkSoft, 'Clipping', 'off');

    if ~has_fit
        continue
    end

    % the interval (clipped to the axes) and the estimate
    plot(ax, [rows.ci_low(rr) rows.ci_high(rr)], [row_y(rr) row_y(rr)], '-', ...
        'Color', style.color.blue, 'LineWidth', 1.8);

    excludes_zero = rows.ci_low(rr) > 0 || rows.ci_high(rr) < 0;
    if excludes_zero
        face = style.color.blue;                       % filled: interval excludes zero
    else
        face = [1 1 1];                                % open: interval includes zero
    end
    plot(ax, rows.estimate(rr), row_y(rr), 'o', 'MarkerFaceColor', face, 'MarkerEdgeColor', style.color.blue, ...
        'MarkerSize', style.marker.bin + 0.5, 'LineWidth', 1.4);

end

% section headings
for hh = 1:numel(heading_y)
    text(ax, x_limits(1), heading_y(hh), heading_text(hh) + "   ", 'HorizontalAlignment', 'right', ...
        'VerticalAlignment', 'middle', 'FontSize', style.font.tick, 'FontWeight', 'bold', ...
        'Color', style.color.ink, 'Clipping', 'off');
end



% -------------------------------------------------------------------
% ------------------------ Axes furniture ---------------------------
% -------------------------------------------------------------------

set(ax, 'YDir', 'reverse', 'YTick', [], 'YColor', 'none', 'XColor', style.color.ink, ...
    'FontSize', style.font.tick, 'TickDir', 'out', 'Box', 'off', 'Layer', 'bottom', ...
    'XGrid', 'on', 'GridColor', style.color.grid, 'GridAlpha', 1);
xlim(ax, x_limits);
ylim(ax, [0 y_max]);
xlabel(ax, opt.x_label, 'FontSize', style.font.label);
title(ax, opt.title, 'FontSize', style.font.title, 'FontWeight', 'bold', 'Color', style.color.ink);

% what the fill means, under the axes
note_drop_in = 0.52;                                   % distance of the note below the axes
text(ax, 0.5, -note_drop_in / ax.Position(4), ...
    'filled marker: interval excludes zero        open marker: interval includes zero', ...
    'Units', 'normalized', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', ...
    'FontSize', style.font.note, 'Color', style.color.inkSoft, 'Clipping', 'off');

exportgraphics(fig, png_path, 'Resolution', style.resolution_dpi);
close(fig);


end
