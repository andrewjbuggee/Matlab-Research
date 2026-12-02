%% Is "Other Low Clouds" in Fig. 7 (row 4) a mislabel?
% Fig. 7's cloud-base panels stack three classes of 15-min intervals with a Pier
% ceilometer cloud base below 2 km (ARM_CBH_clean < 2000 m, EPCAPE_15mindata.nc):
%   green "Other Low Clouds" = ClrCldHaz_class == 0
%   blue  "Cloud"            = ClrCldHaz_class == 1
%   red   "Haze"             = ClrCldHaz_class == 2
% The question: if class 0 means "no cloud", the green bars are not clouds and the
% legend is wrong. This script tests the chain of claims that decides it:
%
%   (a) What is class 0?  Cross-tabulate ClrCldHaz_class against CVIon_class (the
%       GCVI inlet state, 0 = off, 1 = on, 0.5 = changing). The 15-min file has no
%       attributes documenting either variable, so the meaning is inferred from the data.
%   (b) Is Mt. Soledad in cloud during class 0?  FM-120 LWC at Soledad, with the
%       BAMS-paper cloud threshold LWC > 0.01 g m^-3 (the operational definition
%       used for the FM-120 cloud hours, verification-table row 66).
%   (c) Is a finite ARM_CBH_clean a real cloud base?  Compare it, interval by
%       interval, with the Pier ceilometer's own 16-s record (epcceilM1.b1):
%       detection_status 1-3 = "one/two/three cloud base(s) detected" (the file's
%       flag_meanings attribute), first_cbh = lowest base (m above the instrument).
%   (d) Where in the year and at what heights are the green bars, and how many of
%       them had cloud at Soledad as well?
%
% Method note (my own, not from a source): a 15-min interval's "detection fraction"
% is the share of its 16-s ceilometer samples with detection_status 1-3, and its
% "ceilometer CBH" is the median first_cbh of those samples with qc_first_cbh == 0.
% Intervals are taken as [t, t + 15 min) with t the file's time stamp; the script
% also tries intervals centred on t and prints both, because the 15-min file does
% not say which it uses.
%
% Output: one 4 x 2 figure (saved as check_class0_other_low_clouds.png next to this
% script) and the key numbers in the Command Window.
%
% Andrew Buggee / Claude, 2026-12-01

%% Settings
clear

ncFile   = '/Users/andrewbuggee/Documents/VS_CODE/Python-Research/EPCAPE/Kavin_data_for_BAMS_paper/EPCAPE_15mindata.nc';
ceilFile = '/Users/andrewbuggee/Documents/VS_CODE/Python-Research/EPCAPE/data/processed/cbh_ceil_M1_20230215_20240214.nc';
outDir   = '/Users/andrewbuggee/Documents/MATLAB/Matlab-Research/EPCAPE/Kavin_code_for_BAMS/Fig 7 - Drop_Dist';
figName  = 'check_class0_other_low_clouds';

lowCloudMax_m  = 2000;    % Fig. 7's "low cloud" cut on ARM_CBH_clean [m]
cloudLWCmin_gm3 = 0.01;   % cloud at Soledad: FM-120 LWC above this [g m^-3] (BAMS-paper definition)
soledad_m      = 250;     % Mt. Soledad height used in Fig. 7 (its "Soledad Height" line) [m]
figureVisible  = 'on';    % 'off' if MATLAB's graphics client times out (see Fig. 7 notes)

%% 1. 15-min file (Abbey Williams' merged EPCAPE data set)
% time: nanoseconds since 2023-02-15 00:00 UTC with float jitter -> rounded to whole seconds
t_15min   = datetime(2023,2,15) + seconds(round(double(ncread(ncFile, 'time')) / 1e9));
class15   = double(ncread(ncFile, 'ClrCldHaz_class'));   % 0, 1 (cloud), 2 (haze), NaN
cviOn     = double(ncread(ncFile, 'CVIon_class'));       % GCVI inlet: 0 off, 1 on, 0.5 changing
cbh_m     = double(ncread(ncFile, 'ARM_CBH_clean'));     % Pier cloud-base height [m]; Fig. 7 uses this
lwc_gm3   = double(ncread(ncFile, 'FM120_LWC'));         % FM-120 LWC at Mt. Soledad [g m^-3]
nT = numel(t_15min);

isClass = @(c) class15 == c;                              % logical mask of one class
green   = isClass(0) & cbh_m < lowCloudMax_m;              % Fig. 7's "Other Low Clouds" intervals
blue    = isClass(1) & cbh_m < lowCloudMax_m;              % Fig. 7's "Cloud" intervals
red     = isClass(2) & cbh_m < lowCloudMax_m;              % Fig. 7's "Haze" intervals
soledadCloud = lwc_gm3 > cloudLWCmin_gm3;                 % NaN LWC -> false

%% 2. Pier ceilometer, 16-s samples, reduced to the 15-min intervals
tCeil = datetime(1970,1,1) + seconds(double(ncread(ceilFile, 'time')));   % units: seconds since 1970-01-01
firstCBH_m = double(ncread(ceilFile, 'first_cbh'));          % lowest cloud base [m above the instrument]
qcFirst    = double(ncread(ceilFile, 'qc_first_cbh'));       % 0 = passed every QC test
detStatus  = double(ncread(ceilFile, 'detection_status'));   % 1-3 = cloud base(s) detected
hasBase    = detStatus >= 1 & detStatus <= 3;

offsets_min = [0, -7.5];        % [t, t+15) and [t-7.5, t+7.5)
for k = 1:2
    edges = [t_15min; t_15min(end) + minutes(15)] + minutes(offsets_min(k));
    bin = discretize(tCeil, edges);
    ok  = ~isnan(bin);
    det(:, k) = accumarray(bin(ok), hasBase(ok), [nT 1], @mean, NaN);                %#ok<SAGROW>
    use = ok & hasBase & qcFirst == 0;
    ceilCBH(:, k) = accumarray(bin(use), firstCBH_m(use), [nT 1], @median, NaN);    %#ok<SAGROW>
end
both = isfinite(cbh_m) & isfinite(ceilCBH);
fprintf('\nARM_CBH_clean vs the ceilometer''s median detected first_cbh, per interval:\n')
for k = 1:2
    fprintf('  intervals %-17s n = %5d, median |difference| = %5.1f m\n', ...
        sprintf('offset %+.1f min:', offsets_min(k)), sum(both(:,k)), median(abs(cbh_m(both(:,k)) - ceilCBH(both(:,k),k))))
end
[~, kBest] = min(arrayfun(@(k) median(abs(cbh_m(both(:,k)) - ceilCBH(both(:,k),k))), 1:2));
detFrac = det(:, kBest);  ceilCBH_m = ceilCBH(:, kBest);
fprintf('  -> using %+.1f min (the closer match)\n', offsets_min(kBest))

%% 3. Numbers
fprintf('\n(a) ClrCldHaz_class vs CVIon_class (number of 15-min intervals)\n')
classVals = [0 1 2 NaN];  cviVals = [0 0.5 1];
tab = zeros(4, 3);
for i = 1:4
    ci = class15 == classVals(i) | (isnan(classVals(i)) & isnan(class15));
    for j = 1:3, tab(i, j) = sum(ci & cviOn == cviVals(j)); end
end
fprintf('%14s %10s %10s %10s\n', 'class \ CVIon', '0 (off)', '0.5', '1 (on)')
names = {'0', '1 (cloud)', '2 (haze)', 'NaN'};
for i = 1:4, fprintf('%14s %10d %10d %10d\n', names{i}, tab(i, :)), end

fprintf('\n(b) Cloud at Soledad (FM-120 LWC > %.2f g m^-3) by class\n', cloudLWCmin_gm3)
for c = [0 1 2]
    k = isClass(c) & isfinite(lwc_gm3);
    fprintf('  class %d: %5d of %5d intervals with LWC data (%5.1f %%)\n', c, sum(k & soledadCloud), sum(k), 100*mean(soledadCloud(k)))
end
fprintf('  green bars (class 0, CBH < %d m): %d of %d intervals with LWC data (%.1f %%)\n', lowCloudMax_m, ...
    sum(green & soledadCloud), sum(green & isfinite(lwc_gm3)), 100*mean(soledadCloud(green & isfinite(lwc_gm3))))

fprintf('\n(c) Ceilometer detections in the Fig. 7 intervals (share of 16-s samples with a cloud base)\n')
for nm = {'green', 'blue', 'red'}
    m = eval(nm{1});
    fprintf('  %-5s n = %5d: median %.2f, intervals with no detection at all: %d (%.1f %%)\n', nm{1}, sum(m), ...
        median(detFrac(m), 'omitmissing'), sum(m & detFrac == 0), 100*mean(detFrac(m) == 0))
end

fprintf('\n(d) Green bars below the Soledad height (CBH < %d m): %d intervals, %d with cloud at Soledad\n', ...
    soledad_m, sum(green & cbh_m < soledad_m), sum(green & cbh_m < soledad_m & soledadCloud))

%% 4. Figure
fig = figure('Color', 'w', 'Units', 'points', 'Position', [20 20 1000 1150], 'Visible', figureVisible);
% factory-like defaults for this figure only (Andrew's startup.m sets a dark theme)
set(fig, 'DefaultAxesFontSize', 10, 'DefaultAxesFontWeight', 'normal', 'DefaultAxesColor', 'w', ...
    'DefaultAxesXColor', [0.15 0.15 0.15], 'DefaultAxesYColor', [0.15 0.15 0.15], ...
    'DefaultTextColor', 'k', 'DefaultTextFontSize', 10, 'DefaultLineLineWidth', 1, ...
    'DefaultLineMarkerSize', 4, 'DefaultAxesTitleFontWeight', 'normal', ...
    'DefaultAxesTitleFontSizeMultiplier', 1.1, 'DefaultAxesLabelFontSizeMultiplier', 1.1, ...
    'DefaultLegendColor', 'w', 'DefaultLegendTextColor', 'k');
tl = tiledlayout(fig, 4, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
cGreen = [0.369 0.529 0.388];  cBlue = [0.643 0.663 0.941];  cRed = [0.941 0.451 0.482];   % Fig. 7 colours

% (a) class vs inlet state
ax = nexttile(tl);
imagesc(ax, log10(tab + 1));  colormap(ax, flipud(gray(256)) * 0.6 + 0.4);
for i = 1:4, for j = 1:3
    text(ax, j, i, sprintf('%d', tab(i, j)), 'HorizontalAlignment', 'center', 'FontSize', 11)
end, end
set(ax, 'XTick', 1:3, 'XTickLabel', {'0 (off)', '0.5 (changing)', '1 (on)'}, 'YTick', 1:4, 'YTickLabel', names)
xlabel(ax, 'CVIon\_class (GCVI inlet)');  ylabel(ax, 'ClrCldHaz\_class')
title(ax, '(a) Class 0 occurs only while the GCVI inlet is off')

% (b) Soledad LWC distributions by class
ax = nexttile(tl);  hold(ax, 'on')
cdfPlot = @(x, col, nm) plot(ax, sort(x), (1:numel(x)) / numel(x), 'Color', col, 'DisplayName', nm);
x0 = lwc_gm3(isClass(0) & isfinite(lwc_gm3));  xg = lwc_gm3(green & isfinite(lwc_gm3));
cdfPlot(max(x0, 1e-6), [0.4 0.4 0.4], sprintf('class 0, all (n = %d)', numel(x0)))
cdfPlot(max(xg, 1e-6), cGreen, sprintf('class 0, CBH < 2 km = green bars (n = %d)', numel(xg)))
cdfPlot(max(lwc_gm3(isClass(1) & isfinite(lwc_gm3)), 1e-6), [0 0 1], 'class 1 (cloud)')
cdfPlot(max(lwc_gm3(isClass(2) & isfinite(lwc_gm3)), 1e-6), [1 0 0], 'class 2 (haze)')
xline(ax, cloudLWCmin_gm3, 'k--', 'cloud threshold', 'HandleVisibility', 'off', 'LabelVerticalAlignment', 'bottom')
set(ax, 'XScale', 'log', 'XLim', [1e-6 2], 'YLim', [0 1], 'Box', 'on');  grid(ax, 'on')
xlabel(ax, 'FM-120 LWC at Mt. Soledad [g m^{-3}] (0 plotted as 10^{-6})');  ylabel(ax, 'cumulative fraction')
legend(ax, 'Location', 'northwest', 'FontSize', 8)
title(ax, '(b) Soledad is rarely in cloud during class 0')

% (c) ceilometer detections in the Fig. 7 intervals
ax = nexttile(tl);  hold(ax, 'on')
edgesF = 0:0.05:1;
histogram(ax, detFrac(green), edgesF, 'FaceColor', cGreen, 'DisplayName', 'green bars (class 0)')
histogram(ax, detFrac(isClass(0) & ~isfinite(cbh_m)), edgesF, 'FaceColor', [0.8 0.8 0.8], 'FaceAlpha', 0.6, ...
    'DisplayName', 'class 0 with no ARM\_CBH\_clean')
set(ax, 'YScale', 'log', 'Box', 'on');  grid(ax, 'on')
xlabel(ax, 'share of 16-s ceilometer samples with a cloud base detected');  ylabel(ax, '15-min intervals')
legend(ax, 'Location', 'north', 'FontSize', 8)
title(ax, sprintf('(c) Every green-bar interval has ceilometer cloud bases (%d with none)', sum(green & detFrac == 0)))

% (c') ARM_CBH_clean vs the ceilometer's own cloud base
ax = nexttile(tl);  hold(ax, 'on')
k = isfinite(cbh_m) & isfinite(ceilCBH_m);
plot(ax, ceilCBH_m(k & ~green), cbh_m(k & ~green), '.', 'Color', [0.75 0.75 0.75], 'DisplayName', 'other intervals')
plot(ax, ceilCBH_m(k & green), cbh_m(k & green), '.', 'Color', cGreen, 'DisplayName', 'green bars')
plot(ax, [0 2500], [0 2500], 'k-', 'DisplayName', '1:1')
set(ax, 'XLim', [0 2500], 'YLim', [0 2500], 'Box', 'on');  grid(ax, 'on');  axis(ax, 'square')
xlabel(ax, 'ceilometer median first\_cbh in the interval [m]');  ylabel(ax, 'ARM\_CBH\_clean [m]')
legend(ax, 'Location', 'southeast', 'FontSize', 8)
title(ax, sprintf('(c'') ARM\\_CBH\\_clean is the ceilometer base (median |diff| %.0f m)', ...
    median(abs(cbh_m(k) - ceilCBH_m(k)))))

% (d) monthly hours
ax = nexttile(tl, [1 2]);
mo = dateshift(t_15min, 'start', 'month');  months = unique(mo);
H = zeros(numel(months), 4);
for m = 1:numel(months)
    inM = mo == months(m);
    H(m, :) = [sum(inM & green & ~soledadCloud), sum(inM & green & soledadCloud), sum(inM & blue), sum(inM & red)] / 4;
end
b = bar(ax, months, H, 'stacked');
b(1).FaceColor = cGreen;  b(2).FaceColor = [0.15 0.35 0.15];  b(3).FaceColor = cBlue;  b(4).FaceColor = cRed;
legend(ax, {'class 0, no cloud at Soledad', 'class 0, cloud at Soledad (inlet off)', 'class 1 (cloud)', 'class 2 (haze)'}, ...
    'Location', 'northwest', 'FontSize', 8)
ylabel(ax, 'hours with Pier CBH < 2 km');  grid(ax, 'on');  set(ax, 'Box', 'on')
title(ax, '(d) Fig. 7 row-4 intervals per month: the green bars span the whole year')

% (e) green-bar CBH vs time
ax = nexttile(tl);  hold(ax, 'on')
plot(ax, t_15min(green & ~soledadCloud), cbh_m(green & ~soledadCloud), '.', 'Color', cGreen, 'DisplayName', 'no cloud at Soledad')
plot(ax, t_15min(green & soledadCloud), cbh_m(green & soledadCloud), '.', 'Color', [0.15 0.35 0.15], 'MarkerSize', 7, ...
    'DisplayName', 'cloud at Soledad')
yline(ax, soledad_m, 'k-', 'Soledad', 'HandleVisibility', 'off')
set(ax, 'YLim', [0 lowCloudMax_m], 'Box', 'on');  grid(ax, 'on')
ylabel(ax, 'ARM\_CBH\_clean [m]');  legend(ax, 'Location', 'northeast', 'FontSize', 8)
title(ax, '(e) Green-bar cloud bases (class 0, CBH < 2 km)')

% (f) green-bar CBH histogram, Fig. 7 bins
ax = nexttile(tl);
edgesH = 0:50:500;
nNo  = histcounts(cbh_m(green & ~soledadCloud), edgesH) / 4;
nYes = histcounts(cbh_m(green & soledadCloud), edgesH) / 4;
b = barh(ax, edgesH(1:end-1) + 25, [nNo; nYes]', 'stacked');
b(1).FaceColor = cGreen;  b(2).FaceColor = [0.15 0.35 0.15];
yline(ax, soledad_m, 'k-', 'Soledad Height', 'LabelHorizontalAlignment', 'right')
set(ax, 'YLim', [0 500], 'Box', 'on');  grid(ax, 'on')
xlabel(ax, 'Hours');  ylabel(ax, 'Cloud Base Height [m]')
legend(ax, {'no cloud at Soledad', 'cloud at Soledad'}, 'Location', 'southeast', 'FontSize', 8)
title(ax, '(f) Green bars of Fig. 7 (all seasons), 0-500 m')

title(tl, 'Fig. 7 "Other Low Clouds" = ClrCldHaz\_class 0 with a Pier ceilometer cloud base below 2 km', 'FontSize', 13)

exportgraphics(fig, fullfile(outDir, [figName '.png']), 'Resolution', 200)
fprintf('\nSaved %s.png in %s\n', figName, outDir)
