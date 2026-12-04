%% Rebuild of the ground-based NDROP selection of Pelayo et al. (draft), compared with the ACI exploration scenes
%
% PURPOSE
%   Pelayo et al. (draft manuscript Paper2_260803_Clean.docx and its supplement
%   Paper2SI_260803_Clean.docx, in ~/Documents/Scripps - UCSD/EPCAPE/Christian's 2nd PhD paper/)
%   find that the ARM NDROP droplet number at the Scripps Pier rises with the Pier aerosol:
%   ACI_N = 0.57 for CCN at 0.1 % and 0.58 for the accumulation-mode number, both with
%   R = 0.29 (their Fig. 6e,f; Table S7). The scene table of
%   ../aci_exploration_sw_transmittance_ver2.mlx gives -0.03 and +0.26 from the same NDROP
%   product (its Figure 3a,b). This script asks where the difference comes from.
%
% WHAT IT DOES
%   Part 1  settings and folders
%   Part 2  the ver2 cloud scenes, rebuilt from the 1-min inputs (reproduces ver2 Fig. 3a,b)
%   Part 3  the raw NDROP retrievals (20-s samples), with the fields Pelayo et al. screen on
%   Part 4  their selection, rebuilt: the screen, 2-h windows, CCN at 0.1 % and N_acc, the fits
%   Part 5  other ways of forming the window values, tried in order to reproduce their slope
%   Part 6  the ver2 pipeline with other rules for what counts as a scene
%   Part 6b how robust the split of those slopes into between-day and within-day parts is
%   Part 7  Figure 1: the two data selections side by side
%   Part 8  Figure 2: the slopes of Part 6
%
% WHAT IS FROM THE PAPER, AND WHAT IS MY READING OF IT
%   From the paper (Methods; Fig. 6 caption; Table 1, footnote 3; Table S7):
%     * the NDROP VAP at 1-min resolution, screened for cloud temperature > 273 K, cloud-top
%       height < 3 km, single layer, cloud optical depth > 7, LWP 20-300 g m-2 and a local
%       cloud fraction (Total Sky Imager) > 0.9;
%     * every measurement averaged to a common 2-h window;
%     * CCN from the DMT CCN-200 at the Pier, multiplied by one factor for an inlet leak (1.67
%       in their text; the posted file used here carries 1.57, Dedrick et al. 2026, supplement
%       Text S4). A constant factor changes neither the slope nor R of a log-log fit;
%     * ACI_N is the slope of ln N_d against ln aerosol, R the Pearson correlation of the logs.
%   My reading (the paper does not say):
%     * the screen uses the fields stored in the NDROP files themselves
%       (optical_depth_instantaneous, lwp_meas, cloud_top_height, cloud_base_temperature), and
%       "cloud temperature" is the cloud-base temperature, the only one NDROP stores;
%     * a 2-h window counts when any minute in it passes (no minimum is stated);
%     * the windows start at 00 UTC, and "unique days" are local days (UTC - 8 h);
%     * the slope is ordinary least squares (the regression method is not named).
%   Their single-layer and Total Sky Imager screens are NOT applied here: the imager data are
%   not on disk. With the rest, the rebuild gives exactly their count for CCN (536 windows on
%   147 days). That match is the evidence for the reading above; it is not proof of it.
%
% WHAT IT FOUND (first run, 4 Dec 2026; the printed output is always current)
%   1. The rebuild reproduces their CCN sample exactly (536 windows, 147 days) but not their
%      slope: 0.13 against 0.57. None of the variants of Part 5 recovers it, so their window
%      values differ from these in a way the paper does not describe. Christian's table of
%      2-h values would settle it; output/pelayo_rebuild_windows_2h.csv can be compared with it.
%   2. In the ver2 pipeline, with every filter unchanged, the rule for what counts as a scene
%      decides the slope. ver2 keeps a 30-min window only when at least 15 minutes pass and
%      NDROP exists in half of them. Admitting windows with a single passing minute gives
%      slopes of the size Pelayo et al. report.
%   3. Those slopes rest on the few windows with very low NDROP (below 50 cm-3). Without them
%      the relaxed rules give CCN slopes of 0.05-0.07 and N_acc slopes of 0.23-0.29 (Figure 2,
%      open circles). A scratch check on 3 Dec (not part of this script) found the low-NDROP
%      windows to be shorter windows of thinner cloud (median tau 10.8 against 16.2, LWP 44
%      against 67 g m-2).
%   4. Splitting the slope into a part between days (day means) and a part within days
%      (departures from the day mean) does not settle where the CCN signal comes from. The
%      between-day slopes barely change without 3 Jul 2023, but the within-day CCN slope
%      depends on how many windows a day must have and is dominated by that day: for the ver2
%      rule it falls from 0.98 to 0.51 when the day is left out (days with >= 4 windows), while
%      the between-day slope stays at -0.03 (Part 6b). An earlier statement that the signal is
%      "mostly between days" came from a single subset and does not hold.
%
% HOW TO RUN
%   Run the script (F5) from any folder. It needs
%     * ../output/aci_exploration_inputs.mat, the 1-min cache written by the ACI exploration
%       scripts;
%     * the raw NDROP files (epcndropmfrsrM1.c1) and the posted CCN file in the Python
%       project's data folder (Part 1).
%   The first run reads the 354 daily NDROP files (about a minute) and caches the samples in
%   output/ndrop_20s_samples.mat. Tables and figures are written to output/ next to this
%   script. The bootstrap uses the seed and sample count of the ACI exploration
%   (S.rngSeed, S.nBootstrap), so its intervals match ver2's.
%
% DEPENDENCIES
%   ../functions (find_cloud_scenes, build_scene_windows, fit_linear_model_block_bootstrap,
%   coverage_rule_sensitivity, plot_coverage_sensitivity, ...), ../../SW_trans_vs_CCN/functions,
%   ../../SW_transmittance, ../../Dedrick_2026_coupled_cases, ../../supersaturation/functions
%   (read_posted_product, new_figure, show_saved_png), and, in this folder,
%   plot_selection_comparison.m and ver2_settings_20261204.json (the frozen ver2 settings).
%
% REFERENCES
%   Pelayo, C., L. M. Russell, J. Dedrick, and coauthors: draft manuscript and supplement,
%     files Paper2_260803_Clean.docx and Paper2SI_260803_Clean.docx (not published).
%   Dedrick, J. L., and coauthors, 2026: J. Atmos. Sci., 83, 1061-1082,
%     doi:10.1175/JAS-D-26-0004.1 (supplement Text S4: CCN leak correction).
%   Riihimaki, L., S. McFarlane, and C. Sivaraman, 2021: Droplet number concentration
%     value-added product. DOE ARM (the NDROP VAP, as cited by Pelayo et al.).
%
% By Andrew John Buggee, with help from Claude
%%

clear variables


% ---------------------------------------------------------------------
% ------------------------ Part 1. Settings ----------------------------
% ---------------------------------------------------------------------

% ----- folders -----
here      = fileparts(mfilename('fullpath'));            % this folder
aciFolder = fileparts(here);                             % EPCAPE/ACI_exploration
epcapeDir = fileparts(aciFolder);                        % EPCAPE
outFolder = fullfile(here, 'output');
if ~isfolder(outFolder), mkdir(outFolder); end

addpath(here);
addpath(fullfile(aciFolder, 'functions'));
addpath(fullfile(epcapeDir, 'SW_trans_vs_CCN', 'functions'));
addpath(fullfile(epcapeDir, 'SW_transmittance'));
addpath(fullfile(epcapeDir, 'Dedrick_2026_coupled_cases'));
addpath(fullfile(epcapeDir, 'supersaturation', 'functions'));

% the EPCAPE data of the Python project (edit if your copy lives elsewhere)
dataDir     = "/Users/andrewbuggee/Documents/VS_CODE/Python-Research/EPCAPE/data";
ndropFolder = fullfile(dataDir, "arm", "epcndropmfrsrM1.c1");
ccnFile     = fullfile(dataDir, "processed", "Aerosol Quantification Products", "bb2743661p_35_1_CCN.txt");
inputsCache = fullfile(aciFolder, 'output', 'aci_exploration_inputs.mat');
assert(isfolder(ndropFolder) && isfile(ccnFile) && isfile(inputsCache), ...
    'Missing input: check dataDir, and run the ACI exploration script once to write %s', inputsCache);


% ----- the selection of Pelayo et al. (Methods, Fig. 6 caption, Table 1 footnote 3) -----
P.window_min         = 120;           % common averaging window (minutes): "a 2-hr common time window"
P.minTau             = 7;             % cloud optical depth > 7 (unitless)
P.lwpRange_gm2       = [20 300];      % LWP 20-300 g m-2 (their "non-precipitating")
P.maxCloudTop_m      = 3000;          % cloud-top height < 3 km
P.minCloudBaseTemp_K = 273;           % cloud temperature > 273 K (taken as the cloud-base temperature)
P.utcOffset_h        = -8;            % local day = UTC - 8 h (PST), for counting days

% their published numbers for the ground-based NDROP (Table S7, "EPCAPE" rows)
paper = table(["CCN 0.1 %"; "N_acc"], [536; 657], [147; 180], [0.29; 0.29], [0.57; 0.58], ...
    'VariableNames', {'aerosol', 'n', 'days', 'R', 'slope'});


% ----- the ACI exploration ver2 settings -----
% A frozen copy of the settings the ver2 live script saved on 4 Dec 2026 (12:05 run): 30-min
% windows, >= 15 passing minutes, NDROP in >= 50 % of them, SZA < 60 deg, cloud base < 2750 m,
% CCN at 0.1 %. Both ACI scripts rewrite ../output/aci_exploration_settings.json every time they
% run, so reading that file would make "ver2" here mean whatever was run last. To compare with
% a later ver2, replace this file with a newer copy of the saved settings.
S = jsondecode(fileread(fullfile(here, 'ver2_settings_20261204.json')));
% the three settings in which ver2 differs from the first ACI script (already in the file;
% repeated so that they stay visible here)
S.szaMax_deg      = 60;               % largest solar zenith angle (degrees)
S.maxCloudBase_m  = 2750;             % highest cloud base (m above ground)
S.ccnSetpoint_pct = 0.1;              % CCN supersaturation (%)
% jsondecode returns text as char; the filter functions compare strings
S.rainSites        = string(S.rainSites);
S.persistenceSites = string(S.persistenceSites);
S.ndropQc          = string(S.ndropQc);
S.mfrsrQc          = string(S.mfrsrQc);

% the low-N_d threshold for the tail test of Part 6 (my choice: a round number below which
% NDROP values are rare in the ver2 scenes; their 5th percentile is about 100 cm-3)
lowNd_cm3 = 50;

% bootstrap: the seed and number of samples of the ACI exploration, so the intervals match ver2's
bootOptions = {'NBootstrap', S.nBootstrap, 'Seed', S.rngSeed, 'Confidence_pct', S.confidence_pct};
fprintf('Bootstrap: %d samples, seed %d, %g %% intervals (day blocks)\n', S.nBootstrap, S.rngSeed, S.confidence_pct);

style = aci_plot_style();
showFigures = usejava('desktop');     % show the saved PNGs when run in the MATLAB desktop



% ---------------------------------------------------------------------
% ------------- Part 2. The ver2 cloud scenes, rebuilt -----------------
% ---------------------------------------------------------------------

% D: 1-min timetable at the Pier | H: hourly CCN spectra | A: hourly size-distribution fits
cached = load(inputsCache, 'D', 'H', 'A');
D = cached.D;  H = cached.H;  A = cached.A;
clear cached

[~, ccnColumn] = min(abs(H.Properties.UserData.ccnSetpoints_pct - S.ccnSetpoint_pct));

% the cloud-scene minutes and the 30-min scenes, exactly as in ver2 Parts 4 and 5
[pass, M, cascadeV] = find_cloud_scenes(D, S);
W = build_scene_windows(D, pass, M, H, A, S);
W.ccn_sel_cm3 = W.ccn_cm3(:, ccnColumn);

fits = table();
fits = [fits; fit_row("ver2 scenes | CCN 0.1 %", W.ccn_sel_cm3, W.nd_cm3, W.local_day, bootOptions)];
fits = [fits; fit_row("ver2 scenes | N_acc",     W.nacc_cm3,    W.nd_cm3, W.local_day, bootOptions)];


% ----- the ver2 cascade, continued past the filters to the data of the fit -----
% find_cloud_scenes.m counts the minutes left after each filter. Three more steps decide which
% of those minutes stand behind the NDROP-vs-CCN fit: the window must be kept (enough passing
% minutes), it must get an NDROP value, and it must have a CCN value.
origin   = dateshift(D.time(1), 'start', 'day');                    % windows start at midnight UTC (window_mean.m)
winStart = origin + minutes(floor(minutes(D.time - origin) / S.averageWindow_min + 1e-9) * S.averageWindow_min);

keptWindow = ismember(winStart, W.time);
ndWindow   = ismember(winStart, W.time(isfinite(W.nd_cm3)));
fitWindow  = ismember(winStart, W.time(isfinite(W.nd_cm3) & isfinite(W.ccn_sel_cm3)));

labelsV = ["Daytime (SZA < " + S.szaMax_deg + char(176) + ")"; "Valid SW measurement"; "LWP " + S.lwpMin_gm2 + "-" + S.lwpMax_gm2 + " g m^{-2}"; ...
    "No rain nearby in time"; "Single cloud layer"; "Liquid (low cloud)"; "Cloud persists overhead"; "Overcast sky dome"; "Coupled to the surface"];
keysV = ["daytime" "validSW" "lwp" "noPrecip" "singleLayer" "liquid" "persistence" "overcast" "coupled"];
[~, where] = ismember(cascadeV.filter, keysV);

minutesV = [cascadeV.minutes_left; nnz(pass & keptWindow); nnz(pass & ndWindow); nnz(pass & fitWindow)];
stepsV   = [labelsV(where); sprintf("In a kept %d-min window (%s %d min pass)", S.averageWindow_min, char(8805), ceil(S.minPassFraction * S.averageWindow_min)); ...
            "Window has an NDROP value"; sprintf("Window also has CCN at %.1f %%", S.ccnSetpoint_pct)];
cascV = make_cascade(stepsV, minutesV, height(D));

fprintf('\nver2: the data behind the NDROP fits\n');
disp(cascV);



% ---------------------------------------------------------------------
% ------------- Part 3. The raw NDROP retrievals (20-s) ----------------
% ---------------------------------------------------------------------

N = read_ndrop_samples(ndropFolder, fullfile(outFolder, 'ndrop_20s_samples.mat'));
fprintf('\nNDROP: %d samples in %d daily files\n', height(N), numel(unique(dateshift(N.t, 'start', 'day'))));

% each sample on the 1-min grid of D (minute [t, t + 1 min) holds t); drop samples outside it
t0   = D.time(1);                                                   % 15 Feb 2023 00:00 UTC
iMin = floor(minutes(N.t - t0) + 1e-9) + 1;
inGrid = iMin >= 1 & iMin <= height(D);
N = N(inGrid, :);  iMin = iMin(inGrid);



% ---------------------------------------------------------------------
% ------------- Part 4. The selection of Pelayo et al., rebuilt ---------
% ---------------------------------------------------------------------

% a retrieved value of any QC (missing values are -9999 in the file, NaN here)
hasValue = isfinite(N.nd_cm3) & N.nd_cm3 >= 0 & N.nd_cm3 < 1e5;

% the screen, one condition at a time, on the fields NDROP itself used
screenSteps = {
    "NDROP retrieval (any QC)",                                hasValue
    "Cloud-base T > " + P.minCloudBaseTemp_K + " K",          N.cbt_K > P.minCloudBaseTemp_K
    "Cloud top < " + P.maxCloudTop_m / 1000 + " km",          N.cth_m < P.maxCloudTop_m
    "Optical depth > " + P.minTau,                             N.tau > P.minTau
    "LWP " + P.lwpRange_gm2(1) + "-" + P.lwpRange_gm2(2) + " g m^{-2}", N.lwp_gm2 > P.lwpRange_gm2(1) & N.lwp_gm2 < P.lwpRange_gm2(2)
    };
keepP = true(height(N), 1);
minutesP = zeros(size(screenSteps, 1) + 1, 1);
for ss = 1:size(screenSteps, 1)
    keepP = keepP & screenSteps{ss, 2};
    minutesP(ss) = numel(unique(iMin(keepP)));               % minutes with at least one passing sample
end

% the posted CCN at 0.1 % (30-min rows, already multiplied by Dedrick's leak factor)
C = read_posted_product(ccnFile);
ccn01 = C{:, 1};   tCcn = C.Properties.RowTimes;
assert(strcmp(C.Properties.VariableNames{1}, '0.1%'), 'The first column of the CCN file is not the 0.1 %% setpoint.');

% 2-h windows: N_d = mean of the screened samples; aerosol = mean of the values in the window
G = window_values(N.t, N.nd_cm3, keepP, t0, P.window_min, @mean);
G.ccn01_cm3 = window_mean_of(tCcn, ccn01, G.window, t0, P.window_min);
G.nacc_cm3  = window_mean_of(A.time, A.nacc_cm3, G.window, t0, P.window_min);
G.local_day = dateshift(G.time + hours(P.utcOffset_h), 'start', 'day');

% the last step of the cascade: minutes in a window that has a CCN value
windowOfMinute = floor(minutes(D.time - t0) / P.window_min + 1e-9) + 1;
minuteP = false(height(D), 1);  minuteP(unique(iMin(keepP))) = true;          % screened minutes
fitWindowP = ismember(windowOfMinute, G.window(isfinite(G.ccn01_cm3)));
minutesP(end) = nnz(minuteP & fitWindowP);
stepsP = [string(screenSteps(:, 1)); sprintf("In a 2-h window with CCN at 0.1 %%")];
cascP = make_cascade(stepsP, minutesP, NaN);   % NaN: the first step has no larger set to be cut from

fprintf('\nPelayo et al., rebuilt: the data behind the NDROP fits\n');
disp(cascP);

fits = [fits; fit_row("Pelayo rebuild | CCN 0.1 %", G.ccn01_cm3, G.nd_cm3, G.local_day, bootOptions)];
fits = [fits; fit_row("Pelayo rebuild | N_acc",     G.nacc_cm3,  G.nd_cm3, G.local_day, bootOptions)];

fprintf('\nThe fits (OLS of ln N_d on ln aerosol; interval from the day-block bootstrap)\n');
disp(fits);
fprintf('Pelayo et al., Table S7 (ground-based N_d, EPCAPE rows):\n');
disp(paper);
fprintf(['N_acc: the posted size-distribution fits used here exist for the Bimodal and Broad Aitken classes only,\n' ...
         'while Pelayo et al. fit an accumulation mode to every distribution, so fewer windows have an N_acc value here.\n']);

writetable(fits, fullfile(outFolder, 'pelayo_rebuild_fits.csv'));
G.time_utc = G.time;
writetable(G(:, {'time_utc', 'local_day', 'nd_cm3', 'n_samples', 'ccn01_cm3', 'nacc_cm3'}), ...
    fullfile(outFolder, 'pelayo_rebuild_windows_2h.csv'));



% ---------------------------------------------------------------------
% -- Part 5. Other ways of forming the window values (CCN at 0.1 %) ----
% ---------------------------------------------------------------------
% Each line changes one thing in the rebuild of Part 4. None was described in the paper; they
% are the obvious alternatives, tried to see whether any recovers a slope of 0.57.

variants = table();
variants = [variants; fit_row("Part 4 as is (mean of the samples)", G.ccn01_cm3, G.nd_cm3, G.local_day, bootOptions)];

% QC: only samples without Bad bits, or only samples with no flag at all
badBits = [1 2 3 4 6 7 9];                                % the bits ARM marks Bad, and 9 (N_d > valid_max)
noBad = true(height(N), 1);
for b = badBits, noBad = noBad & ~bitget(N.qc, b); end
Gq = window_values(N.t, N.nd_cm3, keepP & noBad, t0, P.window_min, @mean);
Gq.ccn = window_mean_of(tCcn, ccn01, Gq.window, t0, P.window_min);
variants = [variants; fit_row("QC: no Bad bits", Gq.ccn, Gq.nd_cm3, day_of(Gq, P), bootOptions)];
Gq = window_values(N.t, N.nd_cm3, keepP & N.qc == 0, t0, P.window_min, @mean);
Gq.ccn = window_mean_of(tCcn, ccn01, Gq.window, t0, P.window_min);
variants = [variants; fit_row("QC: no flag at all (qc = 0)", Gq.ccn, Gq.nd_cm3, day_of(Gq, P), bootOptions)];

% the window value: median or geometric mean of the samples instead of their mean
Gm = window_values(N.t, N.nd_cm3, keepP, t0, P.window_min, @median);
assert(isequal(Gm.window, G.window), 'The median windows differ from those of Part 4.');
variants = [variants; fit_row("median of the samples", G.ccn01_cm3, Gm.nd_cm3, G.local_day, bootOptions)];
Gg = window_values(N.t, N.nd_cm3, keepP & N.nd_cm3 > 0, t0, P.window_min, @(v) exp(mean(log(v))));
Gg.ccn = window_mean_of(tCcn, ccn01, Gg.window, t0, P.window_min);
variants = [variants; fit_row("geometric mean of the samples", Gg.ccn, Gg.nd_cm3, day_of(Gg, P), bootOptions)];

% NDROP's second droplet number, which assumes an adiabatic cloud (no beta correction)
okAd = keepP & isfinite(N.nd_adiabatic_cm3) & N.nd_adiabatic_cm3 >= 0;
Ga = window_values(N.t, N.nd_adiabatic_cm3, okAd, t0, P.window_min, @mean);
Ga.ccn = window_mean_of(tCcn, ccn01, Ga.window, t0, P.window_min);
variants = [variants; fit_row("drop_number_conc_adiabatic", Ga.ccn, Ga.nd_cm3, day_of(Ga, P), bootOptions)];

% windows that start on odd hours instead of even hours (UTC)
Go = window_values(N.t, N.nd_cm3, keepP, t0 + hours(1), P.window_min, @mean);
Go.ccn = window_mean_of(tCcn, ccn01, Go.window, t0 + hours(1), P.window_min);
variants = [variants; fit_row("windows start on odd hours (UTC)", Go.ccn, Go.nd_cm3, day_of(Go, P), bootOptions)];

% the screen applied to the window means of tau, LWP, cloud top and cloud-base T, not to each sample
Gw = window_values(N.t, N.nd_cm3, hasValue, t0, P.window_min, @mean);
wTau = window_mean_of(N.t, N.tau,     Gw.window, t0, P.window_min);
wLwp = window_mean_of(N.t, N.lwp_gm2, Gw.window, t0, P.window_min);
wCth = window_mean_of(N.t, N.cth_m,   Gw.window, t0, P.window_min);
wCbt = window_mean_of(N.t, N.cbt_K,   Gw.window, t0, P.window_min);
okW  = wTau > P.minTau & wLwp > P.lwpRange_gm2(1) & wLwp < P.lwpRange_gm2(2) & wCth < P.maxCloudTop_m & wCbt > P.minCloudBaseTemp_K;
Gw = Gw(okW, :);
Gw.ccn = window_mean_of(tCcn, ccn01, Gw.window, t0, P.window_min);
variants = [variants; fit_row("screen on the window means", Gw.ccn, Gw.nd_cm3, day_of(Gw, P), bootOptions)];

% no screen at all: every NDROP value
Gn = window_values(N.t, N.nd_cm3, hasValue, t0, P.window_min, @mean);
Gn.ccn = window_mean_of(tCcn, ccn01, Gn.window, t0, P.window_min);
variants = [variants; fit_row("no screen at all", Gn.ccn, Gn.nd_cm3, day_of(Gn, P), bootOptions)];

fprintf('\nVariants of the rebuild, NDROP vs CCN at 0.1 %% (Pelayo et al.: n 536, 147 days, R 0.29, slope 0.57)\n');
disp(variants);
writetable(variants, fullfile(outFolder, 'pelayo_rebuild_variants.csv'));



% ---------------------------------------------------------------------
% ----- Part 6. The ver2 pipeline with other rules for a scene ---------
% ---------------------------------------------------------------------
% Every ver2 filter stays as it is; only the rule for keeping a window changes
% (coverage_rule_sensitivity.m explains the rule and the four fits).

ge = char(8805);                                          % the "greater than or equal" sign
rules = table( ...
    ["30 min, " + ge + "15 min pass, N_d in " + ge + "50 % (ver2)"; ...
     "30 min, " + ge + "10 min pass, N_d in " + ge + "50 %"; ...
     "30 min, " + ge + "5 min pass, N_d in " + ge + "50 %"; ...
     "30 min, " + ge + "1 min pass, N_d in any"; ...
     "2 h, " + ge + "60 min pass, N_d in " + ge + "50 %"; ...
     "2 h, " + ge + "1 min pass, N_d in any"], ...
    [30; 30; 30; 30; 120; 120], [15; 10; 5; 1; 60; 1], [0.5; 0.5; 0.5; 0; 0.5; 0], ...
    'VariableNames', {'label', 'window_min', 'min_pass_min', 'min_nd_fraction'});

ruleOpt = struct('ccnColumn', ccnColumn, 'ccnName', "CCN 0.1 %", 'lowNd_cm3', lowNd_cm3, ...
    'minScenesPerDay', S.minScenesPerDay, 'bootOptions', {bootOptions});
[coverage, Ws] = coverage_rule_sensitivity(D, pass, M, H, A, S, rules, ruleOpt);   % Ws: the rebuilt scene tables

fprintf('\nThe ver2 pipeline with other rules for what counts as a scene\n');
disp(coverage(:, {'rule', 'aerosol', 'n_windows', 'n_days', 'median_pass_min', 'nd_p5_cm3', 'n_low', 'R', ...
    'slope', 'ci_low', 'ci_high', 'slope_no_low', 'slope_between', 'slope_within', 'n_days_within'}));
writetable(coverage, fullfile(outFolder, 'coverage_rule_sensitivity.csv'));


% ----- Part 6b. How robust is the split into between-day and within-day slopes? -----
% coverage_rule_sensitivity.m also splits each slope into a part between days (day means) and a
% part within days (departures from the day mean). Here that split is repeated with two minimum
% numbers of windows per day, with and without 3 Jul 2023, the day that dominates the within-day
% covariance (found on 4 Dec 2026). If the numbers move a lot, the split is not evidence.
dropDay  = datetime(2023, 7, 3);                          % local day left out in the second pass
checkRules = [1, 4, 6];                                   % rows of RULES: ver2, 30 min any, 2 h any
minPerDay  = [2, 4];                                      % fewest windows a day needs for the within-day fit
split = table();
for rr = checkRules
    Wr = Ws{rr};
    for aa = 1:2
        if aa == 1
            aerosol = Wr.ccn_cm3(:, ccnColumn);  aerosolName = "CCN 0.1 %";
        else
            aerosol = Wr.nacc_cm3;               aerosolName = "N_acc";
        end
        Z = [safe_log(Wr.nd_cm3), safe_log(aerosol)];     % [ln N_d, ln aerosol], one row per window
        used = all(isfinite(Z), 2);
        for leaveOut = [false, true]
            rows = used;
            if leaveOut, rows = rows & Wr.local_day ~= dropDay; end

            % between days: one point per day (day means of the logs)
            [~, Zday, dayList] = split_within_between(Z, Wr.local_day, rows, 1);
            fb = fit_linear_model_block_bootstrap(Zday(:, 1), Zday(:, 2), dayList, 'Names', "ln aerosol", bootOptions{:});
            [bBetween, ciBetween] = fit_coefficient(fb, "ln aerosol");

            for minN = minPerDay
                % within days: departures from the day means, on days with at least minN windows
                Zwithin = split_within_between(Z, Wr.local_day, rows, minN);
                fw = fit_linear_model_block_bootstrap(Zwithin(:, 1), Zwithin(:, 2), Wr.local_day, ...
                    'Names', "ln aerosol", bootOptions{:});
                [bWithin, ciWithin] = fit_coefficient(fw, "ln aerosol");
                split = [split; table(rules.label(rr), aerosolName, leaveOut, minN, ...
                    bBetween, ciBetween(1), ciBetween(2), fb.n, bWithin, ciWithin(1), ciWithin(2), fw.n_blocks, ...
                    'VariableNames', {'rule', 'aerosol', 'without_3Jul2023', 'min_windows_per_day', ...
                    'slope_between', 'ci_low_between', 'ci_high_between', 'n_days_between', ...
                    'slope_within', 'ci_low_within', 'ci_high_within', 'n_days_within'})]; %#ok<AGROW>
            end
        end
    end
end
fprintf('\nBetween-day and within-day slopes, with and without 3 Jul 2023\n');
disp(split);
writetable(split, fullfile(outFolder, 'between_within_robustness.csv'));



% ---------------------------------------------------------------------
% ------- Part 7. Figure 1: the two data selections, side by side ------
% ---------------------------------------------------------------------
% (a), (b) the hours of data left after each step of each selection; (c) in which months the
% NDROP data behind the CCN fit of each selection lie, and how many of those minutes are shared.

% the NDROP minutes behind each CCN fit
minutesBehindV = pass & isfinite(D.nd_cm3) & fitWindow;          % ver2: passing minutes with NDROP in fitted windows
minutesBehindP = minuteP & fitWindowP;                           % Pelayo rebuild: screened minutes in windows with CCN
minutesBoth    = minutesBehindV & minutesBehindP;

monthOfMinute = dateshift(D.time + hours(P.utcOffset_h), 'start', 'month');
months = unique(monthOfMinute(minutesBehindV | minutesBehindP));
monthly = table(months, zeros(size(months)), zeros(size(months)), zeros(size(months)), ...
    'VariableNames', {'month', 'ver2_h', 'pelayo_h', 'both_h'});
for mm = 1:numel(months)
    inMonth = monthOfMinute == months(mm);
    monthly.ver2_h(mm)   = nnz(minutesBehindV & inMonth) / 60;
    monthly.pelayo_h(mm) = nnz(minutesBehindP & inMonth) / 60;
    monthly.both_h(mm)   = nnz(minutesBoth & inMonth) / 60;
end

% where the minutes of the Pelayo rebuild go in the ver2 pipeline
fprintf('\nNDROP minutes behind the Pelayo CCN fit: %d (%.0f h)\n', nnz(minutesBehindP), nnz(minutesBehindP) / 60);
fprintf('   pass every ver2 filter                   : %5d (%.0f %%)\n', nnz(minutesBehindP & pass), 100 * nnz(minutesBehindP & pass) / nnz(minutesBehindP));
fprintf('   ... and lie in a kept ver2 window        : %5d (%.0f %%)\n', nnz(minutesBehindP & pass & keptWindow), 100 * nnz(minutesBehindP & pass & keptWindow) / nnz(minutesBehindP));
fprintf('   ... and are behind the ver2 CCN fit      : %5d (%.0f %%)\n', nnz(minutesBoth), 100 * nnz(minutesBoth) / nnz(minutesBehindP));
fprintf('NDROP minutes behind the ver2 CCN fit: %d (%.0f h); %.0f %% of them are also behind the Pelayo fit\n', ...
    nnz(minutesBehindV), nnz(minutesBehindV) / 60, 100 * nnz(minutesBoth) / nnz(minutesBehindV));

okV = isfinite(W.nd_cm3) & isfinite(W.ccn_sel_cm3);
okP = isfinite(G.nd_cm3) & isfinite(G.ccn01_cm3);
legendText = {sprintf('ver2: %d windows of %d min on %d days', nnz(okV), S.averageWindow_min, numel(unique(W.local_day(okV)))), ...
              sprintf('Pelayo et al., rebuilt: %d windows of 2 h on %d days', nnz(okP), numel(unique(G.local_day(okP)))), ...
              'minutes behind both fits'};

fig1 = fullfile(outFolder, 'fig1_data_selection_comparison.png');
plot_selection_comparison(cascV, cascP, monthly, legendText, style, fig1);
if showFigures, show_saved_png(fig1); end
fprintf('\nSaved %s\n', fig1);



% ---------------------------------------------------------------------
% ------------- Part 8. Figure 2: the slopes of Part 6 -----------------
% ---------------------------------------------------------------------

reference = struct('value', paper.slope', 'label', 'Pelayo et al., Table S7');
fig2 = fullfile(outFolder, 'fig2_coverage_rule_slopes.png');
plot_coverage_sensitivity(coverage, reference, lowNd_cm3, style, fig2);
if showFigures, show_saved_png(fig2); end
fprintf('Saved %s\n', fig2);

% the settings of this run, with the seed
settings = struct('P', P, 'ver2_changes', struct('szaMax_deg', S.szaMax_deg, 'maxCloudBase_m', S.maxCloudBase_m, ...
    'ccnSetpoint_pct', S.ccnSetpoint_pct), 'lowNd_cm3', lowNd_cm3, 'nBootstrap', S.nBootstrap, 'rngSeed', S.rngSeed, ...
    'run', string(datetime('now', 'Format', 'yyyy-MM-dd HH:mm')));
fid = fopen(fullfile(outFolder, 'pelayo2026_settings.json'), 'w');
fprintf(fid, '%s', jsonencode(settings, 'PrettyPrint', true));
fclose(fid);




%% ======================== Local functions ========================

function N = read_ndrop_samples(folder, cacheFile)
% Every 20-s NDROP retrieval of the campaign, with the fields Pelayo et al. screen on.
% Read once from the daily files and cached; the cache is reused while the list of files is
% the same. Units: N_d in cm-3 (the file has m-3), LWP in g m-2 (the file has kg m-2),
% cloud top in m, cloud-base temperature in K. -9999 (missing) becomes NaN.
files = dir(fullfile(folder, 'epcndropmfrsrM1.c1.*.nc'));
assert(~isempty(files), 'No NDROP files in %s', folder);
fileNames = string({files.name})';
if isfile(cacheFile)
    cached = load(cacheFile, 'N', 'fileNames');
    if isequal(cached.fileNames, fileNames)
        N = cached.N;
        fprintf('Loaded the NDROP samples from %s\n', cacheFile);
        return
    end
end
fprintf('Reading %d NDROP files ...\n', numel(files));
parts = cell(numel(files), 1);
for k = 1:numel(files)
    file = fullfile(files(k).folder, files(k).name);
    rd = @(name) double(ncread(file, name));
    t  = datetime(rd('base_time') + rd('time_offset'), 'ConvertFrom', 'posixtime');   % UTC
    parts{k} = table(t(:), rd('drop_number_conc') / 1e6, rd('qc_drop_number_conc'), ...
        rd('optical_depth_instantaneous'), rd('lwp_meas') * 1000, rd('cloud_top_height'), ...
        rd('cloud_base_temperature'), rd('drop_number_conc_adiabatic') / 1e6, ...
        'VariableNames', {'t', 'nd_cm3', 'qc', 'tau', 'lwp_gm2', 'cth_m', 'cbt_K', 'nd_adiabatic_cm3'});
end
N = vertcat(parts{:});
% missing values: -9999 in the file (after the unit conversions: -9999e-6 and -9999e3)
N.nd_cm3(N.nd_cm3 < 0)                     = NaN;
N.nd_adiabatic_cm3(N.nd_adiabatic_cm3 < 0) = NaN;
N.tau(N.tau == -9999)     = NaN;
N.lwp_gm2(N.lwp_gm2 < 0)  = NaN;
N.cth_m(N.cth_m == -9999) = NaN;
N.cbt_K(N.cbt_K == -9999) = NaN;
save(cacheFile, 'N', 'fileNames');
fprintf('Saved the NDROP samples to %s\n', cacheFile);
end


function G = window_values(t, values, keep, t0, window_min, statistic)
% One row per window [t0 + (w-1) window, t0 + w window) that holds at least one kept sample:
% the window number, its start time, the statistic of the kept values, and how many there are.
w = floor(minutes(t(keep) - t0) / window_min + 1e-9) + 1;
v = values(keep);
ok = w >= 1;
[g, window] = findgroups(w(ok));
nd_cm3    = splitapply(statistic, v(ok), g);
n_samples = splitapply(@numel, v(ok), g);
G = table(window, t0 + minutes((window - 1) * window_min), nd_cm3, n_samples, ...
    'VariableNames', {'window', 'time', 'nd_cm3', 'n_samples'});
end


function x = window_mean_of(t, values, windows, t0, window_min)
% The mean of the finite values whose time lies in each of the given windows (NaN if none).
w = floor(minutes(t - t0) / window_min + 1e-9) + 1;
ok = isfinite(values) & w >= 1 & ismember(w, windows);
[present, ~, g] = unique(w(ok));
means = accumarray(g, values(ok), [], @mean);
x = NaN(numel(windows), 1);
[found, loc] = ismember(windows, present);
x(found) = means(loc(found));
end


function day = day_of(G, P)
% the local day of each window (the bootstrap block, and the unit of "unique days")
day = dateshift(G.time + hours(P.utcOffset_h), 'start', 'day');
end


function row = fit_row(label, x_cm3, y_cm3, day, bootOptions)
% OLS of ln(y) on ln(x) over the rows where both are positive and finite: n, local days, Pearson
% R of the logs, slope with its day-block bootstrap interval, and the 5th percentile and median
% of y (the droplet number) and x (the aerosol), all in cm-3.
ok = isfinite(x_cm3) & isfinite(y_cm3) & x_cm3 > 0 & y_cm3 > 0;
lx = log(x_cm3(ok));  ly = log(y_cm3(ok));
fit = fit_linear_model_block_bootstrap(ly, lx, day(ok), 'Names', "ln aerosol", bootOptions{:});
[slope, ci] = fit_coefficient(fit, "ln aerosol");
row = table(string(label), nnz(ok), numel(unique(day(ok))), corr(lx, ly), slope, ci(1), ci(2), ...
    prctile(y_cm3(ok), 5), median(y_cm3(ok)), median(x_cm3(ok)), ...
    'VariableNames', {'case', 'n', 'days', 'R', 'slope', 'ci_low', 'ci_high', 'nd_p5_cm3', 'nd_median_cm3', 'aerosol_median_cm3'});
end


function casc = make_cascade(steps, minutes_left, minutes_before_first)
% hours left after each step, and the percentage each step removed from what was left before it
% (minutes_before_first = NaN gives NaN for the first step, which the figure then leaves unlabelled)
before = [minutes_before_first; minutes_left(1:end - 1)];
casc = table(steps(:), minutes_left(:), minutes_left(:) / 60, 100 * (before - minutes_left(:)) ./ max(before, 1), ...
    'VariableNames', {'step', 'minutes_left', 'hours_left', 'removed_pct'});
end
