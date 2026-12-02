%% Where do the cloud and haze hours go between Fig. 7's top-row labels and its cloud-base bars?
% Fig. 7 prints FM-120 cloud and haze hours in its top row (verification-table rows 66
% and 71), but the cloud-base histograms in its bottom row (panels M-P) hold far fewer
% hours. This script draws one grouped bar chart that shows which filter removes them.
%
% Top axes = cloud hours, bottom axes = haze hours. For each season, four bars, each
% adding one filter to the previous bar (cumulative):
%   1. "FM-120 rule"  : the BAMS-paper cloud/haze definitions alone, applied to the
%                       15-min file EPCAPE_15mindata.nc (Visibility, FM120_LWC):
%                         cloud = visibility < 1 km AND LWC > 0.01 g m^-3
%                         haze  = visibility < 5 km AND LWC < 0.01 g m^-3
%                       (definitions from Lynn Russell's BAMS draft, "Russell-EPCAPE-261019",
%                       the cloud/haze paragraph; the same thresholds as
%                       check_seasonal_averages.ipynb, settings FM120_*).
%   2. "+ GCVI on"    : and the GCVI inlet on (CVIon_class == 1), as Fig. 7 v4 with
%                       cbh_inletMode = "required" (and, implicitly, every earlier version
%                       through ClrCldHaz_class, which is 1 or 2 only while the inlet is on).
%   3. "+ base < 2 km": and a Scripps Pier ceilometer cloud base (ARM_CBH_clean) below
%                       2 km, the low-cloud limit Fig. 7 v4 applies before binning (isLow).
%                       This step removes the intervals with no Pier cloud base at all
%                       and those with a base at 2 km or higher. Set
%                       showCbhExistsStep = true to split those two losses with an extra
%                       bar ("+ Pier base exists") before this one.
%   4. "+ base 0-500 m": and that base between 0 and 500 m, i.e. the hours actually drawn
%                       in panels M-P. The step from bar 3 to bar 4 is the loss caused by
%                       the 500 m top of the panels' cloud-base axis (bases 500 m-2 km).
%                       showCbhBelow2kmStep = false drops bar 3 (the version before
%                       2026-12-01).
% Set includeGcviStep = false to drop bar 2 and ignore the GCVI inlet altogether: three
% bars per season, the rule, + Pier base < 2 km and + Pier base 0-500 m. The last are the
% hours Fig. 7 v4 draws with cbh_inletMode = "ignored". The two versions are saved under different
% names (suffix _gcvi_on / _gcvi_ignored) and share their y-axis limits, so the two
% images can be compared directly.
% A dashed line over each group marks the top-row label: the hours from the same rule,
% computed by check_seasonal_averages.ipynb from the daily 5-min FM-120 rows and the
% median of the ~1-s Mt. Soledad visibility samples (table rows 66 and 71, read here
% from Andrew's verification workbook). The gap between the dashed line and bar 1 is
% therefore the effect of the 15-min file's averaging, not of a filter.
%
% Seasons: calendar quarters (UTC months), as in Fig. 7: Spring = Apr-Jun, Summer =
% Jul-Sep, Fall = Oct-Dec, Winter = Jan-Mar. The 15-min file covers 2023-02-15 to
% 2024-02-14, so for this record these are the same intervals as the sheet's seasons.
%
% Every count reproduces section 4c of ForAndrewFig7code_v4_script.m (printed below):
% bar 1 = "rule" with the inlet ignored, bar 2 = "rule" with the inlet required, bar 3 =
% "+ < 2 km" and bar 4 = "+ 0-500 m (bars)", with the inlet set as includeGcviStep.
%
% Output: explain_cbh_row_hour_losses_gcvi_on.png or _gcvi_ignored.png (300 dpi) and
% .pdf next to this script, and the numbers in the Command Window.
%
% Andrew Buggee / Claude, 2026-12-01

%% Settings
clear

dataDir = '/Users/andrewbuggee/Documents/VS_CODE/Python-Research/EPCAPE/Kavin_data_for_BAMS_paper';
procDir = '/Users/andrewbuggee/Documents/VS_CODE/Python-Research/EPCAPE/data/processed';
outDir  = '/Users/andrewbuggee/Documents/MATLAB/Matlab-Research/EPCAPE/Kavin_code_for_BAMS/Fig 7 - Drop_Dist';

ncFile        = fullfile(dataDir, 'EPCAPE_15mindata.nc');
verTableFile  = fullfile(procDir, 'derived', 'seasonal_averages_check', ...
                         'Table-EPCAPE_SeasonalAverages - AJB verification - ver 2.xlsx');
verTableSheet = 'Cloud&MetQuantities';

% BAMS-paper cloud/haze definitions (same values as Fig. 7 v4, cbh_* settings)
cloudVisMax_m   = 1000;    % cloud: visibility below this [m] ...
cloudLWCmin_gm3 = 0.01;    % ... AND FM-120 LWC above this [g m^-3]
hazeVisMax_m    = 5000;    % haze : visibility below this [m] ...
hazeLWCmax_gm3  = 0.01;    % ... AND FM-120 LWC below this [g m^-3]
cbhMin_m        = 0;       % cloud-base window drawn in Fig. 7 panels M-P [m]: the
cbhMax_m        = 500;     %   histogram bins run from 0 to 500 m (see cbhInWindow below)
cbhLowMax_m     = 2000;    % "low cloud" limit of Fig. 7 v4 (isLow: ARM_CBH_clean < 2000 m)

includeGcviStep     = true;  % true : rule -> + GCVI on -> + base < 2 km -> + base 0-500 m
                             % false: the same without "+ GCVI on"; the GCVI inlet state
                             %        is ignored in every bar
showCbhBelow2kmStep = true;  % true: bar "+ Pier base < 2 km" before the 0-500 m bar, so
                             %   the last step shows the loss to the panels' 500 m axis top
showCbhExistsStep   = false; % true: bar "+ Pier base exists" before the < 2 km bar
showPctOfRule     = true;  % write each bar's share of bar 1 (%) under its hours
saveFigure        = true;  % write <figName>.png / .pdf to outDir
showFigure        = true;  % show the figure after the export. It is drawn hidden: in
                           %   R2024b exportgraphics can hang on a visible figure
% File name: one per version, so both can sit side by side in outDir
if includeGcviStep
    figName = 'explain_cbh_row_hour_losses_gcvi_on';
else
    figName = 'explain_cbh_row_hour_losses_gcvi_ignored';
end

seasonName   = {'Spring', 'Summer', 'Fall', 'Winter'};
seasonMonths = [4 6; 7 9; 10 12; 1 3];     % [first last] UTC month of each season

%% 1. Read the 15-min file
% time: nanoseconds since 2023-02-15 00:00 UTC, the START of each 15-min interval
time_ns_15min = ncread(ncFile, 'time');
t_15min = datetime(time_ns_15min, 'ConvertFrom', 'epochtime', ...
    'Epoch', datetime(2023,2,15,0,0,0), 'TicksPerSecond', 1e9);
mo_15min = month(t_15min);

CVIon_class        = ncread(ncFile, 'CVIon_class');      % GCVI inlet: 0 off, 1 on, 0.5 changing
Visibility_15min_m = ncread(ncFile, 'Visibility');       % Mt. Soledad visibility; no units
                                                          %   attribute, values (median ~25 km) imply m
FM120_LWC_gm3      = ncread(ncFile, 'FM120_LWC');        % FM-120 liquid water content [g m^-3]
ARM_CBH_clean_m    = ncread(ncFile, 'ARM_CBH_clean');    % Scripps Pier ceilometer cloud base [m], NaN = none

%% 2. The filters, one logical mask each (15-min intervals)
% Rule alone. A missing visibility or LWC makes the comparison false, so such
% intervals are neither cloud nor haze (as in v4).
ruleCloud = Visibility_15min_m < cloudVisMax_m & FM120_LWC_gm3 > cloudLWCmin_gm3;
ruleHaze  = Visibility_15min_m < hazeVisMax_m  & FM120_LWC_gm3 < hazeLWCmax_gm3;

% GCVI inlet on (0.5 = inlet changing state counts as not on, as in v4)
gcviOn = CVIon_class == 1;

% Pier ceilometer reported a cloud base in the interval
cbhExists = isfinite(ARM_CBH_clean_m);

% Cloud base below Fig. 7 v4's low-cloud limit (strictly below, as isLow in v4)
cbhLow = ARM_CBH_clean_m < cbhLowMax_m;

% Cloud base inside the window Fig. 7 draws. v4's cbhHistogramHours counts [0, 50) m
% plus v1's histcounts bins, which together cover [50, 500] m, so the window is
% 0 <= CBH <= 500 m (closed at both ends). (My reading of that function's bin edges.)
cbhInWindow = ARM_CBH_clean_m >= cbhMin_m & ARM_CBH_clean_m <= cbhMax_m;

%% 3. Hours per season after each cumulative filter
% steps_h(season, bar, class): class 1 = cloud, 2 = haze; 15-min intervals / 4 = hours
% The bars are built from a list of filters (barName, barFilter); each bar applies the
% rule and every filter up to and including its own. shadeIdx picks each bar's colour
% from the 5-step palette in section 6 (1 = rule ... 5 = drawn window), so a bar keeps
% its colour whichever optional bars are switched on.
% With includeGcviStep = false the GCVI gate is all true, i.e. the inlet is ignored.
if includeGcviStep
    gcviGate = gcviOn;
    lastName = sprintf('+ Pier base %g-%g m (drawn in v4 M-P)', cbhMin_m, cbhMax_m);
else
    gcviGate = true(size(gcviOn));
    lastName = sprintf('+ Pier base %g-%g m', cbhMin_m, cbhMax_m);
end
barName   = {'FM-120 rule (vis + LWC)'};
barFilter = {true(size(gcviOn))};
shadeIdx  = 1;
if includeGcviStep
    barName{end+1} = '+ GCVI on';           barFilter{end+1} = gcviOn;                  shadeIdx(end+1) = 2;
end
if showCbhExistsStep
    barName{end+1} = '+ Pier base exists';  barFilter{end+1} = gcviGate & cbhExists;    shadeIdx(end+1) = 3;
end
if showCbhBelow2kmStep
    barName{end+1} = sprintf('+ Pier base < %g km', cbhLowMax_m / 1000);
    barFilter{end+1} = gcviGate & cbhLow;                                                shadeIdx(end+1) = 4;
end
% cbhInWindow (<= 500 m) lies inside cbhLow (< 2 km), so this bar is also cumulative
barName{end+1} = lastName;                  barFilter{end+1} = gcviGate & cbhInWindow;  shadeIdx(end+1) = 5;
nBar = numel(barName);

steps_h = nan(4, nBar, 2);
ruleMask = {ruleCloud, ruleHaze};
for s = 1:4
    inS = mo_15min >= seasonMonths(s,1) & mo_15min <= seasonMonths(s,2);
    for c = 1:2
        m = ruleMask{c} & inS;
        for k = 1:nBar
            steps_h(s, k, c) = sum(m & barFilter{k}) / 4;
        end
    end
end

%% 4. Top-row labels (dashed lines) from the verification workbook
% Row 66 = FM-120 cloud hours, row 71 = FM-120 haze hours (BAMS-paper definitions).
% The row's quantity, author and notes are checked, so a moved row stops the script.
rowCld = readVerificationRow(verTableFile, verTableSheet, 66, ...
    "On-Site Cloud Sampling by Fog Drop Monitor", "filters: BAMS-paper definition");
rowHaz = readVerificationRow(verTableFile, verTableSheet, 71, ...
    "On-Site Haze Sampling by Fog Drop Monitor", "filters: BAMS-paper definition");
label_h = nan(4, 2);
for s = 1:4
    label_h(s, :) = [rowCld.mean.(seasonName{s}), rowHaz.mean.(seasonName{s})];
end

%% 5. Print the numbers
className = {'cloud', 'haze'};
fprintf('\nHours per season after each cumulative filter (15-min file, calendar quarters, includeGcviStep = %d)\n', includeGcviStep)
fprintf('%-7s %-6s %7s |', 'Season', 'Class', 'label');
fprintf(' %14s', barName{:});  fprintf('\n');
for s = 1:4
    for c = 1:2
        fprintf('%-7s %-6s %7.1f |', seasonName{s}, className{c}, label_h(s, c));
        fprintf(' %14.2f', steps_h(s, :, c));  fprintf('\n');
    end
end
% Loss caused by each filter, in hours and as a share of bar 1
fprintf('\nLoss at each step [h] (share of the rule hours)\n')
for s = 1:4
    for c = 1:2
        loss = -diff(steps_h(s, :, c));
        loss(loss == 0) = 0;                        % print -0 as 0
        fprintf('%-7s %-6s', seasonName{s}, className{c});
        args = [barName(2:end); num2cell(loss); num2cell(100 * loss / steps_h(s, 1, c))];
        fprintf('   %s: %6.2f (%3.0f%%)', args{:});
        fprintf('\n');
    end
end

%% 6. Figure
% Colours: each class darkest for the rule alone and lightest for the 0-500 m window; the
% lightest shades are Fig. 7's own cloud-base bar colours (cbhColors in v4). Rows: 1 rule,
% 2 + GCVI on, 3 + Pier base exists, 4 + base < 2 km, 5 + base 0-500 m; shadeIdx
% (section 3) picks the rows of the bars in use.
shades.cloud = [0.05 0.12 0.50; 0.20 0.32 0.82; 0.30 0.40 0.88; 0.43 0.49 0.91; 0.643 0.663 0.941];
shades.haze  = [0.45 0.02 0.07; 0.72 0.08 0.14; 0.82 0.17 0.22; 0.88 0.29 0.33; 0.941 0.451 0.482];
classShades = {shades.cloud(shadeIdx, :), shades.haze(shadeIdx, :)};
dashColor   = [0.15 0.15 0.15];

figW_pt = 520;  figH_pt = 470;
fig = figure('Color', 'w', 'Units', 'points', 'Position', [40 40 figW_pt figH_pt], 'Visible', 'off');
% Figure-level defaults = MATLAB factory values, so Andrew's startup.m (dark theme,
% 18-pt bold fonts) does not restyle this figure
set(fig, 'DefaultAxesFontSize', 10, 'DefaultAxesFontWeight', 'normal', ...
    'DefaultAxesTitleFontSizeMultiplier', 1.1, 'DefaultAxesLabelFontSizeMultiplier', 1.1, ...
    'DefaultAxesTitleFontWeight', 'bold', 'DefaultAxesColor', 'w', ...
    'DefaultAxesXColor', [0.15 0.15 0.15], 'DefaultAxesYColor', [0.15 0.15 0.15], ...
    'DefaultTextColor', 'k', 'DefaultTextFontSize', 10, 'DefaultLineLineWidth', 0.5);

tl = tiledlayout(fig, 2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
labelRow = [66, 71];
for c = 1:2
    ax = nexttile(tl);
    hold(ax, 'on');

    % Grouped bars: one group per season, one bar per cumulative filter
    b = bar(ax, 1:4, steps_h(:, :, c), 'grouped', 'EdgeColor', 'none');
    for k = 1:nBar
        b(k).FaceColor = classShades{c}(k, :);
        b(k).DisplayName = barName{k};
    end

    % Dashed line over each group at the top-row label (unrounded table value)
    groupHalfW = 0.42;                              % [x units] spans the whole group of bars
    for s = 1:4
        hl = plot(ax, s + [-groupHalfW, groupHalfW], label_h(s, c) * [1 1], '--', ...
            'Color', dashColor, 'LineWidth', 1.2);
        if s == 1
            hl.DisplayName = sprintf('Top-row label (table row %d)', labelRow(c));
        else
            hl.HandleVisibility = 'off';
        end
    end

    % Hours of each bar (rounded). Bar 1 sits just under its dashed line, so its number
    % goes inside the bar top in white; the others go above the bar with their share of
    % bar 1 under the hours. The white background keeps those readable if a dashed line
    % passes behind them.
    yTop = max(max(steps_h(:, :, c), [], 'all'), max(label_h(:, c)));   % tallest bar or label [h]
    for k = 1:nBar
        for s = 1:4
            h = steps_h(s, k, c);
            if k == 1
                text(ax, b(k).XEndPoints(s), h - 0.015 * yTop, sprintf('%.0f', h), ...
                    'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', ...
                    'FontSize', 7.5, 'Color', 'w', 'FontWeight', 'bold');
                continue
            end
            if showPctOfRule
                str = sprintf('%.0f\n%.0f%%', h, 100 * h / steps_h(s, 1, c));
            else
                str = sprintf('%.0f', h);
            end
            text(ax, b(k).XEndPoints(s), h + 0.015 * yTop, str, ...
                'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
                'FontSize', 7.5, 'BackgroundColor', 'w', 'Margin', 0.5);
        end
    end

    % Axes
    xlim(ax, [0.5 4.5]);
    ylim(ax, [0, 1.22 * yTop]);                     % head room for the two-line labels
    xticks(ax, 1:4);  xticklabels(ax, seasonName);
    ylabel(ax, sprintf('%s hours', [upper(className{c}(1)) className{c}(2:end)]));
    % box off: with TickDir 'out' a boxed axes draws ticks above its top edge, into the title
    box(ax, 'off');  ax.TickDir = 'out';  ax.YGrid = 'on';  ax.GridAlpha = 0.15;
    legend(ax, 'Location', 'northeast', 'Box', 'off', 'FontSize', 8);
    if showPctOfRule
        pctNote = ' (% = share of the rule hours)';
    else
        pctNote = '';
    end
    if includeGcviStep, gcviNote = 'GCVI required'; else, gcviNote = 'GCVI ignored'; end
    title(ax, sprintf('%s hours left after each filter, %s%s', ...
        [upper(className{c}(1)) className{c}(2:end)], gcviNote, pctNote), 'FontSize', 10);
end
xlabel(tl, 'Season (calendar quarters, UTC)', 'FontSize', 10);

%% 7. Export, then show
if saveFigure
    exportgraphics(fig, fullfile(outDir, [figName '.png']), 'Resolution', 300)
    exportgraphics(fig, fullfile(outDir, [figName '.pdf']), 'ContentType', 'vector')
    fprintf('\nSaved %s.png / .pdf in %s\n', figName, outDir)
end
if showFigure
    fig.Visible = 'on';
else
    close(fig)
end

%% Local functions
function row = readVerificationRow(file, sheet, rowNumber, quantity, notesStart)
% One row of Andrew's verification table (copied from ForAndrewFig7code_v4_script.m):
% quantity (column A), author (J) and notes (K) are checked, then columns E-I (EPCAPE,
% Spring, Summer, Fall, Winter) are parsed from text such as "12.7 +- 4.3", "137" or
% "n/a" into row.mean.<season> and row.std.<season>.
c = readcell(file, 'Sheet', sheet, 'Range', sprintf('A%d:K%d', rowNumber, rowNumber));
c(cellfun(@(x) isa(x, 'missing'), c)) = {''};
if ~strcmp(strtrim(string(c{1})), quantity) || ~strcmp(strtrim(string(c{10})), "Andrew Buggee") ...
        || ~startsWith(strtrim(string(c{11})), notesStart)
    error('Row %d of %s is not "%s" (Andrew Buggee, notes "%s..."); found "%s" / "%s".', ...
        rowNumber, file, quantity, notesStart, string(c{1}), string(c{10}))
end
seasons = {'EPCAPE', 'Spring', 'Summer', 'Fall', 'Winter'};
for k = 1:5
    [row.mean.(seasons{k}), row.std.(seasons{k})] = parseMeanStd(c{4 + k});
end
end

function [m, sd] = parseMeanStd(cellValue)
% "12.7 +- 4.3" -> 12.7, 4.3 ; "137" or 137 -> 137, NaN ; "n/a" or empty -> NaN, NaN
m = NaN;  sd = NaN;
if isnumeric(cellValue)
    m = double(cellValue);
    return
end
parts = strtrim(split(string(cellValue), char(177)));    % char(177) = plus-minus sign
m = str2double(parts(1));
if numel(parts) > 1, sd = str2double(parts(2)); end
end
