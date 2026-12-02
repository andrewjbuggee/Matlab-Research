%% What SW transmittance signal should aerosol produce? A libRadtran calculation for the EPCAPE cloud scenes
% *Purpose.* The first script of this folder, |aci_exploration_sw_transmittance|,
% found that EPCAPE cloud scenes with more aerosol transmit less sunlight at the
% same liquid water path, and listed what to do next. This script does the first
% item on that list: a radiative transfer calculation of the signal to expect.
% It asks four questions.
%
% # *Closure.* Does a radiative transfer model of a simple cloud reproduce what
% the cloud scenes show, before any aerosol effect is considered?
% # *The Twomey signal.* By how much should the SW transmittance change when the
% droplet number changes at a fixed liquid water path?
% # *The droplet response.* How strongly would the droplet number have to follow
% the aerosol to produce the observed signal, and do the measured droplets do that?
% # *Aerosol extinction.* Could scattering or absorption by the aerosol particles
% themselves produce the signal?
%
% *How.* libRadtran (the program |uvspec|) computes the downwelling shortwave
% irradiance at the surface under a cloud and under a clear sky; their ratio is
% the SW transmittance that the pyranometer analysis uses. The cloud is the
% adiabatic cloud that is standard in droplet-number retrievals (Grosvenor et al.
% 2018): liquid water content rising linearly with height, the same droplet
% number at every height. It is described by two numbers, the liquid water path
% and the droplet number, so the calculation can be laid out on a grid of liquid
% water path, droplet number and sun angle (567 clouds) and then evaluated at the
% liquid water path and sun angle of every observed scene. Everything computed
% here is *simulated*; the measurements are the 1391 cloud scenes of the first
% script.
%
% *What this script finds* (run of 2 Dec 2026 with the settings below; the
% printed output under each part is always current, the numbers quoted in the
% text are from that run; square brackets hold 95 % confidence intervals)
%
% # *The model reproduces the scenes without tuning.* Fitting the regression of
% the first script to simulated scenes gives a liquid-water-path exponent of
% 0.80 and a sun-angle coefficient of -1.10. The observed values are 0.82
% [0.77, 0.86] and -1.11 [-1.20, -1.02]. The sun-angle term, which the first
% script added as an empirical correction, is what radiative transfer predicts.
% One small thing is left over: from a low to a high sun the scenes gain 0.015
% more transmittance than the model allows (Part 8).
% # *The level of the transmittance needs about 270 droplets per cubic
% centimetre.* The droplet number at which the model returns the measured
% transmittance (the "radiative droplet number", defined in Part 8) has a
% median of 269 $\mathrm{cm^{-3}}$. In the scenes that also have ARM's NDROP
% product the two medians are 286 and 287. The assumptions of the model
% (surface albedo, how adiabatic the cloud is, the width of the droplet size
% distribution) move this number by up to 10 to 25 % each.
% # *The Twomey signal is about 20 % larger than the two-stream estimate.* At a
% fixed liquid water path the model gives $d\ln\tau^{*}/d\ln N_d = 0.40$ for the
% scenes, not 1/3, and between 0.32 and 0.47 depending on the height of the sun.
% Most of the difference comes from one piece of physics that the two-stream
% argument leaves out: smaller droplets scatter less strongly forward. Doubling
% the droplet number lowers the transmittance by 0.066 at the reference point
% (liquid water path 70 $\mathrm{g\,m^{-2}}$, sun at 45 degrees), against 0.055
% from the two-stream relation.
% # *The upper limit of the aerosol coefficient is therefore 0.40, and the
% implied droplet response is smaller than the first script said.* The observed
% signal implies $ACI_N$ = 0.45 [0.20, 0.74] for CCN and 0.55 [0.33, 0.77] for
% the accumulation-mode number (first script: 0.55 and 0.63). From the changes
% within a day alone it is 0.46 [0.06, 0.87] and 0.36 [0.11, 0.62] (Part 8, with
% the sun angle kept as a predictor).
% # *The measured droplets still respond less than that.* The measured slopes
% (0.36 and 0.35 for the accumulation mode, 0.16 and 0.10 for CCN) would produce
% two-thirds of the observed signal for the accumulation mode and a fifth to a
% third for CCN. The intervals overlap, so this remains a tension, not a
% contradiction.
% # *Aerosol extinction is not the explanation.* An aerosol layer that only
% scatters lowers the transmittance by 0.003 for every 0.1 of optical depth, a
% tenth of the observed response to a doubling of the aerosol. Absorption would
% need an absorption optical depth of 0.04 to 0.05; the black carbon measured at
% the Pier gives 0.0002 to 0.0004.
%
% *What this means for the verdict of the first script (my assessment; Part 11).*
% The verdict stands: worth more time, as a hypothesis to test. The method is
% on firmer ground. I now have high confidence that the dependence of the
% transmittance on the liquid water path and on the sun is understood, and high
% confidence that extinction by the aerosol measured at the Pier does not
% produce the signal (smoke above the cloud is not tested). The size of the
% signal is the size the Twomey effect would have for a droplet response near
% one half. My confidence that it _is_ the Twomey effect stays low to moderate,
% for reasons the first script gave and this one cannot remove: the measured
% droplet response is weaker than required, and days differ in more than
% aerosol.
%
% *Confidence and sources.* As in the first script, statements about physics
% cite their source, and four labels mark what is not from a source: "(my
% derivation)" for algebra done here from cited equations, "(my inference)" for
% an interpretation, "(my choice)" for an analysis decision, and "(assumed)" for
% an input value that was not measured. "The review" is
% |ACI_Radiative_Impacts_Literature_Review_v4.docx|. Full references are in the
% Bibliography.
%
% *How to run.* Run the first script once, so that its table of cloud scenes
% exists in |output/|. Then open this file in MATLAB (R2024b), make its folder
% the current folder, and press Run. The radiative transfer results are cached
% in |output/|: with the cache a run takes well under a minute. Without it,
% |uvspec| is run about 1400 times, which took about 9 minutes on Andrew's Mac
% with six runs at a time (2 Dec 2026). libRadtran 2.0.6 must be installed;
% its folder is set in Part 2.

%% Part 1. What is calculated
% *The quantity.* The first script works with the SW transmittance
% $T_{SW}$ = measured downwelling SW irradiance / clear-sky estimate for the
% same minute (ARM RADFLUX; Long and Ackerman 2000). The model twin is
%
% $$T_{SW} = \frac{F^{\downarrow}_{cloud}}{F^{\downarrow}_{clear}}$$
%
% with $F^{\downarrow}$ the direct plus diffuse downwelling irradiance at the
% surface, integrated from 285 to 2800 nm, for the same atmosphere with and
% without the cloud. The clear-sky estimate of Long and Ackerman is fitted to
% clear periods, so it contains the usual aerosol of the site but knows nothing
% about the aerosol on the cloudy day. The model does the same: the clear-sky
% run holds a background aerosol, and aerosol added in Part 9 is put in the
% cloudy run only.
%
% *The cloud* (Grosvenor et al. 2018, Sec. 2.2; |adiabatic_cloud_profile.m|).
%
% * The liquid water content $L$ rises linearly with height $z$ above cloud
% base, at a fraction $f_{ad}$ of the adiabatic rate $c_w$:
% $L(z) = f_{ad}\,c_w\,z$ (their Eq. 9).
% * The droplet number $N_d$ is the same at every height.
% * The effective radius follows from $L$ and $N_d$:
% $r_e^3 = 3L/(4\pi\rho_w k N_d)$, with $k = (r_v/r_e)^3$ the ratio of the
% volume-mean to the effective radius, cubed (their Eqs. 7 and 8).
%
% Integrating the first relation gives the thickness of a cloud with a given
% liquid water path, $H = \sqrt{2\,LWP/(f_{ad}c_w)}$ (my derivation; an
% elementary integral that Grosvenor et al. do not write out). A cloud with
% 70 $\mathrm{g\,m^{-2}}$ is 270 m thick. Their Eq. 10 for the optical depth then becomes
% (my rearrangement)
%
% $$\tau \propto N_d^{1/3}\,LWP^{5/6}\,(f_{ad}c_w)^{-1/6}\,k^{1/3}$$
%
% which is Eq. 7.20 of the review with the constants kept. It shows which
% assumptions matter: a cloud that is less adiabatic, or has a wider droplet
% size distribution (smaller $k$), has a different optical depth at the same
% liquid water path and droplet number. Part 10 puts numbers on this.
%
% *The radiative transfer* (|write_uvspec_input_file.m| gives the details and
% the references). The solver is DISORT with 16 streams. The spectrum is
% integrated with the REPTRAN band model at its coarse resolution. The droplet
% optical properties come from libRadtran's Mie table, so the extinction
% efficiency, the single-scattering albedo and the phase function all change
% with droplet size and wavelength as Mie theory says. Gas absorption, Rayleigh
% scattering, the surface and a background aerosol are included.
%
% *The quantity that is analysed.* As in the first script,
%
% $$\tau^{*} \equiv \frac{1}{T_{SW}} - 1$$
%
% the "transmittance optical depth" (the first script's name and derivation).
% For the two-stream relation it equals $\tau(1-g)/2$, so that
% $\ln\tau^{*} = \mathrm{const} + \frac{5}{6}\ln LWP + \frac{1}{3}\ln N_d$. The
% first script fitted
%
% $$\ln\tau^{*} = b_0 + b_{LWP}\,\ln LWP + b_{a}\,\ln(\mathrm{aerosol}) + b_{\mu}\,\mu_0 + \mathrm{residual}$$
%
% and compared $b_{LWP}$ with 5/6 and $b_a$ with the range 0 to 1/3. This script
% replaces the two-stream numbers 5/6 and 1/3 by what the radiative transfer
% model gives, and supplies a prediction for $b_\mu$, which the two-stream
% relation does not have.
%
% *What the model leaves out.* The cloud is horizontally uniform and
% plane-parallel. Real cloud is patchy, and a patchy cloud transmits more than a
% uniform one with the same mean liquid water path (the plane-parallel bias;
% Cahalan et al. 1994, cited from memory). There is no drizzle, no cloud above
% the layer, and the surface is a uniform reflector. Each of these is a way in
% which a real scene can differ from its model twin.

%% Part 2. Settings
% Every number that defines the calculation is set here, with its units. The
% values marked "assumed" were not measured for the scenes; Part 10 shows how
% much each one matters.

clear variables


% ---------------------------------------------------------------------
% ----------------------------- libRadtran -----------------------------
% ---------------------------------------------------------------------

R.libradtranFolder = '/Users/andrewbuggee/Documents/libRadtran-2.0.6';     % holds bin/uvspec and data/
R.runFolder        = fullfile(R.libradtranFolder, 'EPCAPE_ACI_expected_signal');   % uvspec input and output files
R.nWorkers         = 6;          % uvspec runs at a time. One run needs about 0.6 GB of memory.
R.rerun            = false;      % true = ignore the cached results and run uvspec again


% ---------------------------------------------------------------------
% ------------------- Spectral integration and solver -------------------
% ---------------------------------------------------------------------

R.method        = "reptran_mie"; % REPTRAN coarse bands with the Mie table (write_uvspec_input_file.m)
R.wavelength_nm = [285 2800];    % spectral range (nm). This is the range of an Eppley PSP pyranometer
                                 % (from memory; I have not checked which pyranometer EPCAPE used).
                                 % T_SW is a ratio, so the exact limits matter little.
R.nStreams      = 16;            % number of streams of DISORT


% ---------------------------------------------------------------------
% ------------------------ Atmosphere and surface -----------------------
% ---------------------------------------------------------------------

R.atmosphere = "afglms";         % AFGL midlatitude summer profile (94 % of the scenes are April-September)
R.pwv_mm     = 20;               % precipitable water vapor (mm). Assumed: the retrieved water vapor of the
                                 % scenes is not in the files on disk.
R.albedo     = 0.06;             % surface albedo. Assumed: open ocean under diffuse light. The Pier has
                                 % ocean on one side and land on the other.


% ---------------------------------------------------------------------
% ------------------------------ The cloud ------------------------------
% ---------------------------------------------------------------------

R.cloudBase_km       = 0.34;     % cloud-base height (km). The median ceilometer base of the scenes is 342 m.
R.cloudTemperature_K = 287;      % temperature in the cloud (K), for the condensation rate c_w. Part 3
                                 % derives it from the surface temperature of the scenes.
R.cloudPressure_hPa  = 973;      % pressure in the cloud (hPa), for c_w; standard atmosphere at 342 m
R.fad                = 0.8;      % adiabatic fraction f_ad. Assumed. Grosvenor et al. (2018, Sec. 2.3.3) quote
                                 % about 0.8 for thin stratocumulus (Min et al. 2012) and a median of 0.66
                                 % from ground-based remote sensing (Merk et al. 2016).
R.k                  = 0.80;     % (r_v / r_e)^3. 0.80 for marine cloud (Martin et al. 1994, as quoted by
                                 % Grosvenor et al. 2018, Sec. 2.3.2)
R.nCloudLayers       = 20;       % number of layers the cloud is cut into
R.reLimits_um        = [1 25];   % range of effective radius of the Mie table (um)


% ---------------------------------------------------------------------
% ----------------------------- The aerosol -----------------------------
% ---------------------------------------------------------------------

% background aerosol, in the clear-sky and in the cloudy run (all assumed: no
% aerosol optical properties were measured for the scenes)
R.baseAod550   = 0.10;           % optical depth at 550 nm
R.baseAngstrom = 1.0;            % Angstrom exponent
R.baseSsa      = 0.97;           % single-scattering albedo
R.baseG        = 0.70;           % asymmetry parameter
R.baseTop_km   = 2.0;            % uniform from the surface to this height (km)

% the aerosol layers added in Part 9
R.addG                 = 0.70;   % asymmetry parameter
R.addAngstrom          = 1.0;    % Angstrom exponent
R.addAboveThickness_km = 1.0;    % thickness of a layer placed above the cloud (km)


% ---------------------------------------------------------------------
% --------------------- The grid of calculated clouds -------------------
% ---------------------------------------------------------------------

% The scenes have LWP 22-292 g m-2 and solar zenith angles 10-79 degrees; the
% grid reaches a little beyond both. Steps of 1.4-1.5 in LWP and 2 in N_d.
S.gridLwp_gm2   = [15 20 30 45 70 100 150 220 320];        % liquid water path (g m-2)
S.gridNd_cm3    = [25 50 100 200 400 800 1600];            % droplet number (cm-3)
S.gridSza_deg   = [0 10 20 30 40 50 60 70 80];             % solar zenith angle (degrees)
S.interpolation = "spline";      % how the grid is interpolated; Part 5 measures the error
S.nOffGrid      = 40;            % number of calculations at random points off the grid, for that test


% ---------------------------------------------------------------------
% ---------------------- Reference point and figures --------------------
% ---------------------------------------------------------------------

S.refLwp_gm2      = 70;          % reference liquid water path (g m-2), as in the first script
S.refSza_deg      = 45;          % reference solar zenith angle (degrees), as in the first script
S.refNd_cm3       = 200;         % reference droplet number (cm-3)
S.lwpBinEdges_gm2 = [20 30 40 55 75 100 140 200 300];      % LWP bins for the median curves (g m-2)
S.minBinCount     = 8;           % fewest scenes for a binned median to be drawn
S.nGroups         = 3;           % number of equal-count aerosol groups (3 = thirds)
S.nResponseBins   = 6;           % equal-count bins for the binned medians in the scatter plots


% ---------------------------------------------------------------------
% ------------------- The observed scenes and statistics ----------------
% ---------------------------------------------------------------------

S.maxNdExtrapolation = 4;        % the radiative droplet number may lie at most this factor beyond the grid
S.nBootstrap         = 2000;     % number of bootstrap samples   } the same values as in the first
S.rngSeed            = 20261201; % seed of the random generator  } script, so that its fits are
S.confidence_pct     = 95;       % confidence level (%)          } reproduced exactly


% ---------------------------------------------------------------------
% --------------------- Black carbon, for Part 9 ------------------------
% ---------------------------------------------------------------------

S.rBC_ngm3      = 42;            % refractory black carbon at the Pier (ng m-3): the largest of the three
                                 % class means of Dedrick et al. (2026, Table 2): 42, 26 and 14
S.bcMac_m2g     = 7.5;           % mass absorption cross-section of black carbon at 550 nm (m2 g-1);
                                 % Bond and Bergstrom (2006), quoted from memory
S.bcEnhancement = 2;             % allowance for absorption enhanced by coatings (assumed upper value)

% the options handed to every bootstrap fit
bootOptions = {'NBootstrap', S.nBootstrap, 'Seed', S.rngSeed, 'Confidence_pct', S.confidence_pct};

%% Part 3. The observed scenes, and the model cloud
% The cloud scenes come from the table that the first script saves. One row is
% one 30-min scene: SW transmittance, liquid water path, sun angle, aerosol and
% the ARM droplet number. Nothing is filtered again here.

% ----- folders -----

% this script's folder (run it with that folder as the current folder)
here = fileparts(which('aci_expected_signal_libradtran.mlx'));
if isempty(here), here = pwd; end
epcapeDir = fileparts(here);

addpath(fullfile(here, 'functions'));
addpath(fullfile(epcapeDir, 'supersaturation', 'functions'));       % new_figure, show_saved_png

outFolder     = fullfile(here, 'output');
R.cacheFolder = outFolder;                                          % the radiative transfer results are cached here

assert(isfile(fullfile(R.libradtranFolder, 'bin', 'uvspec')), ...
    'uvspec not found. Set R.libradtranFolder in Part 2 to your libRadtran installation.');


% ----- the cloud scenes and the settings of the first script -----

sceneCsv   = fullfile(outFolder, 'aci_cloud_scenes_30min.csv');
verdictCsv = fullfile(outFolder, 'aci_verdict_table.csv');
assert(isfile(sceneCsv) && isfile(verdictCsv), ...
    'Run aci_exploration_sw_transmittance first: it writes the table of cloud scenes and its table of fits to output/.');

W = readtimetable(sceneCsv);                                        % one row per cloud scene
firstScript  = jsondecode(fileread(fullfile(outFolder, 'aci_exploration_settings.json')));
firstVerdict = readtable(verdictCsv, 'TextType', 'string');         % the fits of the first script

nScenes = height(W);
W.ln_tau_star = safe_log(min(W.T_sw, firstScript.maxTswForLog) .^ -1 - 1);    % ln(1/T_SW - 1), as in the first script

fprintf('Cloud scenes: %d windows of %d min on %d days\n', nScenes, firstScript.averageWindow_min, numel(unique(W.local_day)));
fprintf('   LWP %.0f to %.0f g m-2 (median %.0f); solar zenith angle %.0f to %.0f deg (median %.0f); T_SW %.2f to %.2f (median %.2f)\n', ...
    min(W.lwp_gm2), max(W.lwp_gm2), median(W.lwp_gm2), min(W.sza_deg), max(W.sza_deg), median(W.sza_deg), ...
    min(W.T_sw), max(W.T_sw), median(W.T_sw));

style = aci_plot_style();

%%
% *The condensation rate.* The adiabatic rate $c_w$ depends on the temperature
% and, weakly, on the pressure in the cloud (Grosvenor et al. 2018, Eq. 14;
% |adiabatic_lwc_lapse_rate.m|). The values set in Part 2 are checked here
% against the scenes: the temperature at cloud base is estimated as the surface
% air temperature of the scene cooled at the dry adiabatic rate up to the
% median cloud base, and the pressure as that of a standard atmosphere at the
% same height (both my approximations; the optical depth goes as
% $c_w^{-1/6}$, so a few kelvin do not matter).

[cw_gm4, gammaMoist_Kkm] = adiabatic_lwc_lapse_rate(R.cloudTemperature_K, R.cloudPressure_hPa);

% rounded to two digits, so that the cached results stay valid if the
% temperature in Part 2 is changed by a fraction of a kelvin
R.cw_gm4 = round(cw_gm4, 2, 'significant');

fprintf('Condensation rate at %.0f K and %.0f hPa: c_w = %.2e g m-4 (moist adiabatic lapse rate %.2f K km-1)\n', ...
    R.cloudTemperature_K, R.cloudPressure_hPa, cw_gm4, gammaMoist_Kkm);
fprintf('   used in the model: c_w = %.1e g m-4, f_ad = %.1f, so dL/dz = %.2e g m-4\n', R.cw_gm4, R.fad, R.fad * R.cw_gm4);

% the surface temperature of the scenes, from the 1-min inputs of the first script
inputsCache = fullfile(outFolder, 'aci_exploration_inputs.mat');
if isfile(inputsCache)
    minuteData = load(inputsCache, 'D');
    [found, firstMinute] = ismember(W.time, minuteData.D.time);
    surfaceTemp_degC = NaN(nScenes, 1);
    for ii = find(found)'
        lastMinute = min(firstMinute(ii) + firstScript.averageWindow_min - 1, height(minuteData.D));
        surfaceTemp_degC(ii) = mean(minuteData.D.temp_degC(firstMinute(ii):lastMinute), 'omitnan');
    end
    base_m      = median(W.cbh_m, 'omitnan');
    baseTemp_K  = median(surfaceTemp_degC, 'omitnan') + 273.15 - 9.81 / 1004 * base_m;     % dry adiabat from the surface
    basePres_hPa = 1013.25 * exp(-base_m / 8400);                                          % scale height 8.4 km
    fprintf('Check against the scenes: median surface temperature %.1f C (5th-95th percentile %.1f to %.1f C), median cloud base %.0f m\n', ...
        median(surfaceTemp_degC, 'omitnan'), prctile(surfaceTemp_degC, [5 95]), base_m);
    fprintf('   -> about %.1f K and %.0f hPa at cloud base; c_w there = %.2e g m-4\n', ...
        baseTemp_K, basePres_hPa, adiabatic_lwc_lapse_rate(baseTemp_K, basePres_hPa));
    clear minuteData
else
    fprintf('The 1-min inputs of the first script are not in output/, so the cloud temperature was not checked against the scenes.\n');
end

%%
% *Examples of the model cloud.* The thickness depends only on the liquid water
% path. At a fixed liquid water path, more droplets mean smaller droplets and a
% larger optical depth. |tau_Q2| is the optical depth from Grosvenor et al.
% (2018, Eq. 10) with an extinction efficiency of 2; the Mie value near 550 nm
% is about 6 % larger.

exampleLwp_gm2 = [30 70 70 70 150]';
exampleNd_cm3  = [200 50 200 800 200]';

examples = table();
for ee = 1:numel(exampleLwp_gm2)
    cloud = adiabatic_cloud_profile(exampleLwp_gm2(ee), exampleNd_cm3(ee), R.cloudBase_km, R.fad * R.cw_gm4, R.k, R.nCloudLayers, R.reLimits_um);
    examples = [examples; table(exampleLwp_gm2(ee), exampleNd_cm3(ee), round(cloud.thickness_m), round(cloud.re_um(1), 1), ...
        round(cloud.re_top_um, 1), round(cloud.tau_analytic, 1), ...
        'VariableNames', {'LWP_gm2', 'Nd_cm3', 'thickness_m', 're_lowest_layer_um', 're_top_um', 'tau_Q2'})]; %#ok<AGROW>
end
disp(examples);

%% Part 4. The calculations
% Six sets of calculations are made, each by one call of
% |libradtran_sw_transmittance.m|. That function builds the cloud of every case,
% writes the files, runs |uvspec| and caches the result in |output/|.
%
% # *The grid*: every combination of 9 liquid water paths, 7 droplet numbers and
% 9 sun angles.
% # *The same grid with a different band model and droplet parameterization*
% (Kato et al. 1999 bands; Hu and Stamnes 1993), as a cross-check.
% # *Points off the grid*, to measure the interpolation error.
% # *Diagnostic runs* at the reference cloud, which switch pieces of the droplet
% physics off (Part 6).
% # *Assumption runs* at the reference cloud, which change one assumed input at
% a time (Part 10).
% # *Aerosol runs*, which add an aerosol layer to the reference cloud (Part 9).

% ----- 1. the grid -----

[gridLwp, gridNd, gridSza] = ndgrid(S.gridLwp_gm2, S.gridNd_cm3, S.gridSza_deg);
gridCases = table(gridLwp(:), gridNd(:), gridSza(:), 'VariableNames', {'lwp_gm2', 'nd_cm3', 'sza_deg'});

[G, infoGrid] = libradtran_sw_transmittance(gridCases, R, 'grid_reptran_mie');


% ----- 2. the same grid with the Kato bands and the Hu and Stamnes parameterization -----

fastCases = gridCases;
fastCases.method = repmat("kato2_hu", height(fastCases), 1);

[Gfast, infoFast] = libradtran_sw_transmittance(fastCases, R, 'grid_kato2_hu');


% ----- 3. points off the grid, drawn at random inside the range of the scenes -----

rng(S.rngSeed, 'twister');                 % seeded, so the same points are drawn every time
offCases = table();
offCases.lwp_gm2 = round(exp(log(22) + (log(290) - log(22)) * rand(S.nOffGrid, 1)), 3, 'significant');
offCases.nd_cm3  = round(exp(log(30) + (log(1200) - log(30)) * rand(S.nOffGrid, 1)), 3, 'significant');
offCases.sza_deg = round(acosd(0.20 + (0.98 - 0.20) * rand(S.nOffGrid, 1)), 2);

[offGrid, infoOff] = libradtran_sw_transmittance(offCases, R, 'offgrid');


% ----- 4. diagnostic runs: the reference cloud with pieces of the droplet physics switched off -----

diagnosticLabels = ["Mie table (the model used here)", "Hu and Stamnes parameterization", ...
                    "... with g fixed at 0.86", "... and droplets that do not absorb"];
diagnosticMethod = ["reptran_mie", "reptran_hu", "reptran_hu", "reptran_hu"];
diagnosticModify = ["", "", "gg set 0.86", "gg set 0.86; ssa set 1.0"];
diagnosticNd_cm3  = [100 200 400];
diagnosticSza_deg = [20 45 70];

[dVariant, dNd, dSza] = ndgrid(1:numel(diagnosticLabels), diagnosticNd_cm3, diagnosticSza_deg);
diagCases = table();
diagCases.lwp_gm2  = repmat(S.refLwp_gm2, numel(dVariant), 1);
diagCases.nd_cm3   = dNd(:);
diagCases.sza_deg  = dSza(:);
diagCases.method   = diagnosticMethod(dVariant(:))';
diagCases.wcModify = diagnosticModify(dVariant(:))';
diagCases.label    = diagnosticLabels(dVariant(:))';

[diagnostics, infoDiag] = libradtran_sw_transmittance(diagCases, R, 'diagnostics');


% ----- 5. assumption runs: one assumed input changed at a time -----

% label, the setting that is changed, its new value
assumptionList = {
    'reference',                                    '',             []
    'water vapor 10 mm',                            'pwv_mm',       10
    'water vapor 30 mm',                            'pwv_mm',       30
    'surface albedo 0.03',                          'albedo',       0.03
    'surface albedo 0.15',                          'albedo',       0.15
    'adiabatic fraction 0.6',                       'fad',          0.6
    'adiabatic fraction 1.0',                       'fad',          1.0
    'k = 0.67 (continental cloud)',                 'k',            0.67
    'k = 0.72 (the Mie table''s size distribution)', 'k',            0.72
    'cloud base at 0.15 km',                        'cloudBase_km', 0.15
    'cloud base at 0.80 km',                        'cloudBase_km', 0.80
    'no background aerosol',                        'baseAod550',   0
    'background aerosol optical depth 0.2',         'baseAod550',   0.2
    'midlatitude winter atmosphere',                'atmosphere',   "afglmw"
    '8 streams',                                    'nStreams',     8
    '32 streams',                                   'nStreams',     32
    '10 cloud layers',                              'nCloudLayers', 10
    '40 cloud layers',                              'nCloudLayers', 40
    'Kato bands with Hu and Stamnes',               'method',       "kato2_hu"};

nVariants      = size(assumptionList, 1);
assumptionNd   = [100 200 400]';                    % three droplet numbers per variant, for the slope
nPerVariant    = numel(assumptionNd);

assumeCases = table();
assumeCases.lwp_gm2 = repmat(S.refLwp_gm2, nVariants * nPerVariant, 1);
assumeCases.nd_cm3  = repmat(assumptionNd, nVariants, 1);
assumeCases.sza_deg = repmat(S.refSza_deg, nVariants * nPerVariant, 1);
assumeCases.label   = repelem(string(assumptionList(:, 1)), nPerVariant);

% start every changed setting at its default, then overwrite the rows of its variant
changedSettings = unique(string(assumptionList(2:end, 2)), 'stable');
for ss = 1:numel(changedSettings)
    assumeCases.(changedSettings(ss)) = repmat(R.(changedSettings(ss)), height(assumeCases), 1);
end
for vv = 2:nVariants
    rows = assumeCases.label == string(assumptionList{vv, 1});
    assumeCases.(assumptionList{vv, 2})(rows) = assumptionList{vv, 3};
end

[assumptions, infoAssume] = libradtran_sw_transmittance(assumeCases, R, 'assumptions');


% ----- 6. aerosol runs: a layer of aerosol added below, inside or above the reference cloud -----

aerosolPlacement = ["below" "inside" "above"];
aerosolSsa       = [1.00 0.95 0.90 0.80];           % single-scattering albedo of the added layer
aerosolAod550    = [0.05 0.10 0.20 0.40];           % its optical depth at 550 nm

[aPlace, aSsa, aAod] = ndgrid(1:numel(aerosolPlacement), 1:numel(aerosolSsa), 1:numel(aerosolAod550));
aerosolCases = table();
aerosolCases.lwp_gm2      = repmat(S.refLwp_gm2, numel(aPlace), 1);
aerosolCases.nd_cm3       = repmat(S.refNd_cm3, numel(aPlace), 1);
aerosolCases.sza_deg      = repmat(S.refSza_deg, numel(aPlace), 1);
aerosolCases.addPlacement = aerosolPlacement(aPlace(:))';
aerosolCases.addSsa       = aerosolSsa(aSsa(:))';
aerosolCases.addAod550    = aerosolAod550(aAod(:))';

% the same absorbing layer under a thinner and a thicker cloud
otherLwp_gm2 = [30 150];
otherCases = table();
otherCases.lwp_gm2      = repelem(otherLwp_gm2', numel(aerosolPlacement));
otherCases.nd_cm3       = repmat(S.refNd_cm3, height(otherCases), 1);
otherCases.sza_deg      = repmat(S.refSza_deg, height(otherCases), 1);
otherCases.addPlacement = repmat(aerosolPlacement', numel(otherLwp_gm2), 1);
otherCases.addSsa       = repmat(0.90, height(otherCases), 1);
otherCases.addAod550    = repmat(0.20, height(otherCases), 1);

% the three clouds without an added layer
cleanCases = table();
cleanCases.lwp_gm2      = [S.refLwp_gm2, otherLwp_gm2]';
cleanCases.nd_cm3       = repmat(S.refNd_cm3, 3, 1);
cleanCases.sza_deg      = repmat(S.refSza_deg, 3, 1);
cleanCases.addPlacement = repmat("none", 3, 1);
cleanCases.addSsa       = ones(3, 1);
cleanCases.addAod550    = zeros(3, 1);

[aerosol, infoAerosol] = libradtran_sw_transmittance([aerosolCases; otherCases; cleanCases], R, 'aerosol');

% change of T_SW caused by the added layer: each case minus the same cloud without the layer
isClean = aerosol.addPlacement == "none";
[~, cleanRow] = ismember(aerosol.lwp_gm2, aerosol.lwp_gm2(isClean));
cleanT = aerosol.T_sw(isClean);
aerosol.dT = aerosol.T_sw - cleanT(cleanRow);


% ----- what was run -----

runSets  = ["grid, REPTRAN + Mie"; "grid, Kato + Hu and Stamnes"; "points off the grid"; "diagnostic runs"; "assumption runs"; "aerosol runs"];
runInfos = [infoGrid; infoFast; infoOff; infoDiag; infoAssume; infoAerosol];
runTable = table(runSets, [runInfos.n_runs]', [runInfos.n_clear]', round([runInfos.seconds]'), string({runInfos.computed}'), [runInfos.from_cache]', ...
    'VariableNames', {'set', 'uvspec_runs', 'of_which_clear_sky', 'seconds', 'computed', 'read_from_cache'});
disp(runTable);
fprintf('Total: %d uvspec runs, %.1f minutes of wall-clock time with %d runs at a time.\n', ...
    sum(runTable.uvspec_runs), sum(runTable.seconds) / 60, R.nWorkers);
fprintf('Grid: T_SW from %.3f to %.3f. Layers whose effective radius had to be limited to the Mie table: %d.\n', ...
    min(G.T_sw), max(G.T_sw), sum(G.n_re_clipped));

%% Part 5. Can the calculation be trusted? Three checks
% *Interpolation.* The scenes fall between the grid points. The grid is
% interpolated as $\ln\tau^{*}$ in the coordinates $\ln LWP$, $\ln N_d$ and
% $\mu_0$, where the surface is nearly a plane (|transmittance_grid_interpolant.m|).
% The table compares three interpolation methods with the 40 calculations made
% at random points off the grid.

interpMethods = ["linear" "makima" "spline"];
interpCheck = table();
for mm = 1:numel(interpMethods)
    trial   = transmittance_grid_interpolant(G, interpMethods(mm));
    T_trial = trial.T_at(offGrid.lwp_gm2, offGrid.nd_cm3, cosd(offGrid.sza_deg));
    interpCheck = [interpCheck; table(interpMethods(mm), rms(T_trial - offGrid.T_sw), max(abs(T_trial - offGrid.T_sw)), ...
        'VariableNames', {'method', 'rms_error_T', 'largest_error_T'})]; %#ok<AGROW>
end
disp(interpCheck);

% the interpolant used from here on
rt = transmittance_grid_interpolant(G, S.interpolation);
fprintf('Using "%s": its largest error, %.4f in T_SW, is far below the change this script is about (0.03).\n', ...
    S.interpolation, interpCheck.largest_error_T(interpCheck.method == S.interpolation));

%%
% *Band model and droplet optics.* The whole grid was computed a second time
% with a different band model (the 32 bands of Kato et al. 1999 instead of
% REPTRAN) and a different treatment of the droplets (the parameterization of
% Hu and Stamnes 1993 instead of the Mie table). The two share the solver and
% the cloud model, so this checks the spectral integration and the droplet
% optical properties, not the cloud model.

dT_methods = Gfast.T_sw - G.T_sw;
[~, worst] = max(abs(dT_methods));
fprintf('Kato + Hu and Stamnes minus REPTRAN + Mie, over the %d grid clouds: T_SW differs by %.4f rms, %.4f at most\n', ...
    height(G), rms(dT_methods), max(abs(dT_methods)));
fprintf('   (largest at LWP %g g m-2, N_d %g cm-3, sun at %g deg, where the droplets are smallest).\n', ...
    G.lwp_gm2(worst), G.nd_cm3(worst), G.sza_deg(worst));

%%
% *Numerical settings.* Doubling or halving the number of streams and the
% number of cloud layers (rows of the assumption runs; the full table is in
% Part 10).

refRows = assumptions.label == "reference" & assumptions.nd_cm3 == S.refNd_cm3;
for label = ["8 streams" "32 streams" "10 cloud layers" "40 cloud layers"]
    rows = assumptions.label == label & assumptions.nd_cm3 == S.refNd_cm3;
    fprintf('   %-16s T_SW changes by %+.4f\n', label, assumptions.T_sw(rows) - assumptions.T_sw(refRows));
end

%% Part 6. The Twomey signal to expect
% *Figure 1.* The calculated SW transmittance along the three axes of the grid.
% Dashed: the two-stream relations of the first script, tied to the calculation
% at the reference point.

curveOptions = struct('refLwp_gm2', S.refLwp_gm2, 'refNd_cm3', S.refNd_cm3, 'refSza_deg', S.refSza_deg, ...
    'lwpLines_gm2', [30 70 150], 'ndLines_cm3', [50 200 800], 'szaLines_deg', [20 45 70], ...
    'mu0Range', prctile(W.mu0, [5 95]));

fig1 = fullfile(outFolder, 'rt_fig1_transmittance_curves.png');
plot_rt_transmittance_curves(rt, curveOptions, style, fig1);
show_saved_png(fig1);

%%
% *The two slopes.* Two numbers summarize how the model responds:
%
% * $S_N = d\ln\tau^{*}/d\ln N_d$ at a fixed liquid water path. It is the
% aerosol coefficient $b_a$ that the first script would find if every added
% particle became a droplet ($ACI_N$ = 1), so it is the upper limit of $b_a$ for
% the Twomey effect. The two-stream value is 1/3.
% * $S_L = d\ln\tau^{*}/d\ln LWP$ at a fixed droplet number, the twin of
% $b_{LWP}$. The two-stream value is 5/6.
%
% (The names $S_N$ and $S_L$ are mine.) Both are computed here for every scene,
% at its own liquid water path and sun angle, as finite differences of the
% interpolated grid around the reference droplet number: over a factor of 4 in
% $N_d$ and a factor of 2.25 in LWP.

lnTauStar = rt.ln_tau_star_at;                          % ln(tau*) at (LWP, N_d, mu0)
constant  = @(value) value + zeros(nScenes, 1);         % a column with one value per scene

S_N_scene = (lnTauStar(W.lwp_gm2, constant(2 * S.refNd_cm3), W.mu0) - lnTauStar(W.lwp_gm2, constant(S.refNd_cm3 / 2), W.mu0)) / log(4);

% the LWP step is shortened where it would leave the calculated grid
lwpHigh   = min(1.5 * W.lwp_gm2, S.gridLwp_gm2(end));
lwpLow    = max(W.lwp_gm2 / 1.5, S.gridLwp_gm2(1));
S_L_scene = (lnTauStar(lwpHigh, constant(S.refNd_cm3), W.mu0) - lnTauStar(lwpLow, constant(S.refNd_cm3), W.mu0)) ./ log(lwpHigh ./ lwpLow);

mu0Ref = cosd(S.refSza_deg);
S_N_ref = (lnTauStar(S.refLwp_gm2, 2 * S.refNd_cm3, mu0Ref) - lnTauStar(S.refLwp_gm2, S.refNd_cm3 / 2, mu0Ref)) / log(4);
S_L_ref = (lnTauStar(1.5 * S.refLwp_gm2, S.refNd_cm3, mu0Ref) - lnTauStar(S.refLwp_gm2 / 1.5, S.refNd_cm3, mu0Ref)) / log(2.25);

fprintf('At the reference point (LWP %g g m-2, N_d %g cm-3, sun at %g deg): S_N = %.3f (two-stream 0.333), S_L = %.3f (two-stream 0.833)\n', ...
    S.refLwp_gm2, S.refNd_cm3, S.refSza_deg, S_N_ref, S_L_ref);
fprintf('At the LWP and sun angle of the %d scenes: S_N median %.3f (5th-95th percentile %.3f to %.3f)\n', ...
    nScenes, median(S_N_scene), prctile(S_N_scene, [5 95]));
fprintf('                                           S_L median %.3f (5th-95th percentile %.3f to %.3f)\n', ...
    median(S_L_scene), prctile(S_L_scene, [5 95]));

% the Twomey signal in transmittance units: one doubling of N_d, centred on the reference
T_ref       = rt.T_at(S.refLwp_gm2, S.refNd_cm3, mu0Ref);
dT_doubling = rt.T_at(S.refLwp_gm2, S.refNd_cm3 * sqrt(2), mu0Ref) - rt.T_at(S.refLwp_gm2, S.refNd_cm3 / sqrt(2), mu0Ref);
dT_twoStream = -T_ref * (1 - T_ref) * log(2) / 3;

fprintf('Doubling N_d at the reference point (T_SW = %.3f) changes T_SW by %.4f; the two-stream relation -T(1-T)ln2/3 gives %.4f (ratio %.2f).\n', ...
    T_ref, dT_doubling, dT_twoStream, dT_doubling / dT_twoStream);

%%
% *Figure 2.* (a) and (b): the two slopes against the height of the sun. (c): the
% change of the transmittance for a doubling of the droplet number, against the
% liquid water path.

fig2 = fullfile(outFolder, 'rt_fig2_sensitivities.png');
plot_rt_sensitivities(rt, curveOptions, style, fig2);
show_saved_png(fig2);

%%
% *Why not 1/3?* The diagnostic runs repeat the reference cloud with pieces of
% the droplet physics switched off, at three sun angles. Two things move $S_N$
% away from 1/3.
%
% * _The asymmetry parameter changes with droplet size._ The two-stream
% argument holds $g$ fixed, so that $\tau^{*} \propto \tau$. In Mie theory
% smaller droplets scatter a little less strongly forward. More droplets at the
% same liquid water path therefore raise the optical depth _and_ lower $g$, and
% both make the cloud less transparent. Fixing $g$ in the model removes this
% (third row of the table).
% * _The height of the sun._ With $g$ fixed, $S_N$ still runs from about 0.38
% with a high sun to 0.29 with a low sun. This is what the Eddington
% approximation for a thick layer that does not absorb gives,
% $T = (2/3 + \mu_0)/(4/3 + (1-g)\tau)$ (written from memory of textbook
% treatments; I have not checked it against a source). Then
% $\tau^{*} = [(1-g)\tau + 2/3 - \mu_0]/(2/3 + \mu_0)$ and
%
% $$\frac{d\ln\tau^{*}}{d\ln N_d} = \frac{1}{3}\,\frac{(1-g)\tau}{(1-g)\tau + 2/3 - \mu_0}$$
%
% (my derivation from that expression). The last column of the table evaluates
% it for the reference cloud with $g$ = 0.86 and the optical depth for an
% extinction efficiency of 2. It agrees with the libRadtran runs that have $g$
% fixed and droplets that do not absorb to within 0.01, which is also a check
% of the formula.
%
% Absorption of near-infrared light by the droplets changes the transmittance
% (compare the last two rows) but hardly changes $S_N$.

referenceCloud = adiabatic_cloud_profile(S.refLwp_gm2, S.refNd_cm3, R.cloudBase_km, R.fad * R.cw_gm4, R.k, R.nCloudLayers, R.reLimits_um);
scaledTau      = (1 - 0.86) * referenceCloud.tau_analytic;                  % (1 - g) tau of the reference cloud

whyTable = table();
for vv = 1:numel(diagnosticLabels)
    row = table(diagnosticLabels(vv), 'VariableNames', {'droplet_optics'});
    for zz = 1:numel(diagnosticSza_deg)
        rows = diagnostics.label == diagnosticLabels(vv) & diagnostics.sza_deg == diagnosticSza_deg(zz);
        part = sortrows(diagnostics(rows, {'nd_cm3', 'T_sw'}), 'nd_cm3');
        y    = log(1 ./ part.T_sw - 1);
        row.(sprintf('S_N_sun_%d', diagnosticSza_deg(zz))) = round((y(end) - y(1)) / log(part.nd_cm3(end) / part.nd_cm3(1)), 3);
    end
    rows = diagnostics.label == diagnosticLabels(vv) & diagnostics.sza_deg == S.refSza_deg & diagnostics.nd_cm3 == S.refNd_cm3;
    row.(sprintf('T_SW_sun_%d', S.refSza_deg)) = round(diagnostics.T_sw(rows), 3);
    whyTable = [whyTable; row]; %#ok<AGROW>
end

% the Eddington expression of the text, for the same three sun angles (my derivation)
row = table("Eddington expression (see the text)", 'VariableNames', {'droplet_optics'});
for zz = 1:numel(diagnosticSza_deg)
    row.(sprintf('S_N_sun_%d', diagnosticSza_deg(zz))) = round(scaledTau / (scaledTau + 2/3 - cosd(diagnosticSza_deg(zz))) / 3, 3);
end
row.(sprintf('T_SW_sun_%d', S.refSza_deg)) = NaN;
whyTable = [whyTable; row];
disp(whyTable);

%% Part 7. The regression of the first script, applied to simulated scenes
% The cleanest way to compare the model with the first script is to give the
% model the same test. Each of the 1391 scenes is replaced by its model twin:
% the simulated transmittance at the scene's liquid water path and sun angle,
% for three droplet numbers (100, 200 and 400 $\mathrm{cm^{-3}}$), which makes 4173
% simulated scenes. The regression of the first script is then fitted to them,
% with the droplet number in the place of the aerosol,
%
% $$\ln\tau^{*} = b_0 + b_{LWP}\,\ln LWP + b_{N}\,\ln N_d + b_{\mu}\,\mu_0$$
%
% Because the simulated scenes have the liquid water paths and sun angles of the
% real ones, the fitted coefficients are what the first script should have found
% for $b_{LWP}$ and $b_\mu$ if the model is right, and $b_N$ is the largest
% $b_a$ the Twomey effect can produce in this set of scenes.

simNd_cm3 = [100 200 400];

simY = [];  simX = [];
for kk = 1:numel(simNd_cm3)
    simY = [simY; lnTauStar(W.lwp_gm2, constant(simNd_cm3(kk)), W.mu0)];                 %#ok<AGROW>
    simX = [simX; log(W.lwp_gm2), constant(log(simNd_cm3(kk))), W.mu0];                   %#ok<AGROW>
end
assert(all(isfinite(simY)), 'Some scenes lie outside the calculated grid.');

% ordinary least squares; the simulated scenes have no noise, so no interval is needed
design  = [ones(numel(simY), 1), simX];
simBeta = design \ simY;
simResidual = simY - design * simBeta;
simR2   = 1 - var(simResidual) / var(simY);

b_N_rt = simBeta(3);

% the same fits to the observations: the two fits of the first script, and one without aerosol
fitCcn  = fit_linear_model_block_bootstrap(W.ln_tau_star, [safe_log(W.lwp_gm2), safe_log(W.ccn_sel_cm3), W.mu0], W.local_day, ...
    'Names', ["ln LWP" "ln aerosol" "mu0"], bootOptions{:});
fitNacc = fit_linear_model_block_bootstrap(W.ln_tau_star, [safe_log(W.lwp_gm2), safe_log(W.nacc_cm3), W.mu0], W.local_day, ...
    'Names', ["ln LWP" "ln aerosol" "mu0"], bootOptions{:});
fitNone = fit_linear_model_block_bootstrap(W.ln_tau_star, [safe_log(W.lwp_gm2), W.mu0], W.local_day, ...
    'Names', ["ln LWP" "mu0"], bootOptions{:});

interval = @(fit, name) sprintf('%+.2f [%+.2f, %+.2f]', fit.beta(fit.names == name), fit.ci(fit.names == name, :));

comparison = table( ...
    ["b_LWP (liquid water path)"; "b_mu (sun angle)"; "b_N or b_a (droplets or aerosol)"], ...
    ["0.83"; "none"; "0 to 0.33"], ...
    [sprintf("%+.2f", simBeta(2)); sprintf("%+.2f", simBeta(4)); sprintf("0 to %.2f", b_N_rt)], ...
    [string(interval(fitNone, "ln LWP")); string(interval(fitNone, "mu0")); "-"], ...
    [string(interval(fitCcn, "ln LWP")); string(interval(fitCcn, "mu0")); string(interval(fitCcn, "ln aerosol"))], ...
    [string(interval(fitNacc, "ln LWP")); string(interval(fitNacc, "mu0")); string(interval(fitNacc, "ln aerosol"))], ...
    'VariableNames', {'coefficient', 'two_stream', 'libRadtran', 'observed_no_aerosol', 'observed_with_CCN', 'observed_with_N_acc'});
disp(comparison);
fprintf('The straight-line model explains %.1f %% of the variance of the simulated ln(tau*); rms residual %.3f.\n', 100 * simR2, rms(simResidual));
fprintf('Scenes in the observed fits: %d without aerosol, %d with CCN, %d with N_acc.\n', fitNone.n, fitCcn.n, fitNacc.n);

%%
% *Does anything remain after the model is subtracted?* If the model describes
% the dependence on liquid water path and sun angle correctly, the difference
% between the observed $\ln\tau^{*}$ and the model's $\ln\tau^{*}$ for a fixed
% droplet number should show no trend with either. The size of the difference is
% not a test: it depends on the droplet number chosen for the model, and its
% median says how far the scenes are from that choice. Part 8 repeats this test
% in a sharper form.

modelAtRef = lnTauStar(W.lwp_gm2, constant(S.refNd_cm3), W.mu0);
W.rt_residual = W.ln_tau_star - modelAtRef;             % observed minus simulated ln(tau*), at N_d = reference

fitResidual = fit_linear_model_block_bootstrap(W.rt_residual, [safe_log(W.lwp_gm2), W.mu0], W.local_day, ...
    'Names', ["ln LWP" "mu0"], bootOptions{:});

fprintf('Observed minus simulated ln(tau*), with %g cm-3 in the model, regressed on ln LWP and mu0 (%d scenes):\n', S.refNd_cm3, fitResidual.n);
fprintf('   slope with ln LWP: %s      slope with mu0: %s      R2 = %.3f\n', ...
    interval(fitResidual, "ln LWP"), interval(fitResidual, "mu0"), fitResidual.r2);
fprintf('   median difference: %+.3f, i.e. the scenes are optically thicker than the model with %g cm-3 by %.0f %%.\n', ...
    median(W.rt_residual, 'omitnan'), S.refNd_cm3, 100 * (exp(median(W.rt_residual, 'omitnan')) - 1));
fprintf('   spread of the difference (standard deviation): %.2f in ln(tau*)\n', std(W.rt_residual, 'omitnan'));

%% Part 8. The droplet number that the radiation implies
% *The radiative droplet number.* For one scene the transmittance, the liquid
% water path and the sun angle are measured. In the model, at that liquid water
% path and sun angle, the transmittance falls steadily as the droplet number
% rises, so there is exactly one droplet number at which the model returns the
% measured transmittance. I call it the _radiative droplet number_,
% $N_{rad}$ (my name; |radiative_droplet_number.m|).
%
% It is not an independent measurement of the droplets. It is the transmittance
% and the liquid water path, re-expressed in the units of a droplet number, and
% every way in which the real cloud differs from the model cloud ends up in it.
% It is the same idea as ARM's NDROP, which uses the MFRSR optical depth where
% this uses the pyranometer. Two things make it useful here. Its level can be
% compared with other droplet numbers, which tests the model in absolute terms.
% And its slope against the aerosol is the droplet response that the observed
% radiation signal requires, computed scene by scene with the full model
% instead of a single slope $S_N$.

[W.nrad_cm3, W.nrad_extrapolated] = radiative_droplet_number(rt, W.T_sw, W.lwp_gm2, W.mu0, S.maxNdExtrapolation);

hasNrad = isfinite(W.nrad_cm3);
fprintf('Radiative droplet number: defined for %d of %d scenes (%d of them beyond the calculated range of %g-%g cm-3)\n', ...
    nnz(hasNrad), nScenes, nnz(W.nrad_extrapolated), S.gridNd_cm3(1), S.gridNd_cm3(end));
fprintf('   median %.0f cm-3, middle half %.0f to %.0f, 5th-95th percentile %.0f to %.0f\n', ...
    median(W.nrad_cm3, 'omitnan'), prctile(W.nrad_cm3, [25 75]), prctile(W.nrad_cm3, [5 95]));

both = hasNrad & isfinite(W.nd_cm3);
fprintf('Scenes that also have NDROP (%d): median N_rad %.0f cm-3, median NDROP %.0f cm-3, median ratio N_rad / NDROP %.2f,\n', ...
    nnz(both), median(W.nrad_cm3(both)), median(W.nd_cm3(both)), median(W.nrad_cm3(both) ./ W.nd_cm3(both)));
fprintf('   correlation of their logarithms %.2f\n', corr(log(W.nrad_cm3(both)), log(W.nd_cm3(both))));

% the radiative droplet number against the CCN spectrum
ccnSetpoints_pct = [0.1 0.2 0.4 0.6 0.8 1.0];                       % the six setpoints of the Pier CCN counter (%)
ccnColumns       = "ccn_cm3_" + (1:6);
ratioTable = table();
for kk = 1:numel(ccnSetpoints_pct)
    ccn  = W.(ccnColumns(kk));
    rows = hasNrad & isfinite(ccn) & ccn > 0;
    ratioTable = [ratioTable; table(ccnSetpoints_pct(kk), round(median(ccn(rows))), round(median(W.nrad_cm3(rows) ./ ccn(rows)), 2), ...
        round(100 * mean(W.nrad_cm3(rows) < ccn(rows))), nnz(rows), ...
        'VariableNames', {'supersaturation_pct', 'median_CCN_cm3', 'median_Nrad_over_CCN', 'pct_scenes_Nrad_below_CCN', 'n_scenes'})]; %#ok<AGROW>
end
disp(ratioTable);

% save the radiative droplet number with the scene times, for later use
nradCsv = fullfile(outFolder, 'aci_radiative_droplet_number.csv');
writetimetable(W(:, {'T_sw', 'lwp_gm2', 'mu0', 'nrad_cm3', 'nrad_extrapolated', 'nd_cm3', 'ccn_sel_cm3', 'nacc_cm3'}), nradCsv);
fprintf('Saved the radiative droplet number of every scene to %s\n', nradCsv);

%%
% *A sharper test of closure.* If the model has the right dependence on the
% liquid water path and on the sun, and the droplets of the scenes do not
% themselves change with either, then the radiative droplet number has no trend
% with them. This repeats the test at the end of Part 7 in a form that does not
% depend on the droplet number chosen for the model. In Part 7 a small slope
% with $\mu_0$ is expected even from a perfect model, because $S_N$ changes with
% the height of the sun; the first line printed below gives its size.

% what the test of Part 7 returns for a perfect model in which every scene has the median radiative droplet number
medianNrad   = median(W.nrad_cm3, 'omitnan');
perfect      = lnTauStar(W.lwp_gm2, constant(medianNrad), W.mu0) - modelAtRef;
perfectSlope = [ones(nScenes, 1), log(W.lwp_gm2), W.mu0] \ perfect;
fprintf('The test of Part 7 for a perfect model with %.0f cm-3 in every scene: slope with ln LWP %+.2f, with mu0 %+.2f (found: %+.2f and %+.2f)\n', ...
    medianNrad, perfectSlope(2), perfectSlope(3), fit_coefficient(fitResidual, "ln LWP"), fit_coefficient(fitResidual, "mu0"));

% ln N_rad against the liquid water path and the sun angle, all scenes
fitNradTrend = fit_linear_model_block_bootstrap(safe_log(W.nrad_cm3), [safe_log(W.lwp_gm2), W.mu0], W.local_day, ...
    'Names', ["ln LWP" "mu0"], bootOptions{:});
trendMu0 = fit_coefficient(fitNradTrend, "mu0");

% the size of the sun-angle trend, over the sun angles of the middle 90 % of the scenes
mu0Span   = prctile(W.mu0, [5 95]);
nradRatio = exp(trendMu0 * diff(mu0Span));                    % N_rad with a high sun / N_rad with a low sun
trend_dT  = rt.T_at(S.refLwp_gm2, medianNrad * sqrt(nradRatio), mu0Ref) - rt.T_at(S.refLwp_gm2, medianNrad / sqrt(nradRatio), mu0Ref);

fprintf('ln N_rad regressed on ln LWP and mu0 (%d scenes): slope with ln LWP %s, slope with mu0 %s\n', ...
    fitNradTrend.n, interval(fitNradTrend, "ln LWP"), interval(fitNradTrend, "mu0"));
fprintf('   from a low to a high sun (mu0 %.2f to %.2f, the middle 90 %% of the scenes) that is %+.0f %% in N_rad,\n', mu0Span, 100 * (nradRatio - 1));
fprintf('   or %+.3f in T_SW at the reference point: with a high sun the scenes transmit that much more than a model\n', trend_dT);
fprintf('   with one droplet number for all sun angles says.\n');

%%
% *Figure 3.* The scenes in the plane of transmittance against liquid water
% path, on the model's curves of constant droplet number. Each scene has been
% moved to a sun angle of 45 degrees with the model: it is plotted at the
% transmittance the model gives for its liquid water path and its radiative
% droplet number with the sun at 45 degrees (my choice; this replaces the fitted
% sun-angle term of the first script). Markers are medians in bins of liquid
% water path for the lowest, middle and highest third of the aerosol; the thin
% bars span the middle half of each bin.

W.T_at_ref_sun = rt.T_at(W.lwp_gm2, W.nrad_cm3, constant(mu0Ref));          % NaN where N_rad lies outside the grid

clear panels
panels(1).name = sprintf('CCN at %.1f %%', firstScript.ccnSetpoint_pct);  panels(1).values = W.ccn_sel_cm3;
panels(2).name = 'accumulation-mode number';                              panels(2).values = W.nacc_cm3;
for pp = 1:numel(panels)
    panels(pp).lwp_gm2 = W.lwp_gm2;
    panels(pp).T_ref   = W.T_at_ref_sun;
    panels(pp).units   = 'cm^{-3}';
    [panels(pp).group, panels(pp).edges] = quantile_groups(panels(pp).values, S.nGroups, isfinite(panels(pp).values) & isfinite(W.T_at_ref_sun));
    panels(pp).median_nrad = arrayfun(@(gg) median(W.nrad_cm3(panels(pp).group == gg), 'omitnan'), 1:S.nGroups);
    fprintf('Thirds of %-26s median radiative droplet number %.0f, %.0f, %.0f cm-3 (low, middle, high)\n', ...
        panels(pp).name + ":", panels(pp).median_nrad);
end

isoOptions = struct('refSza_deg', S.refSza_deg, 'isoNd_cm3', [50 100 200 400 800], ...
    'lwpBinEdges_gm2', S.lwpBinEdges_gm2, 'minBinCount', S.minBinCount);

fig3 = fullfile(outFolder, 'rt_fig3_scenes_on_model_curves.png');
plot_scenes_on_rt_isolines(rt, panels, isoOptions, style, fig3);
show_saved_png(fig3);

%%
% *The droplet response that the radiation requires.* The slope of
% $\ln N_{rad}$ against $\ln(\mathrm{aerosol})$ is the $ACI_N$ that the Twomey
% effect would need to produce the observed signal by itself. It is fitted with
% and without the liquid water path and the sun angle as extra predictors. If
% the model removed their influence completely, the two fits agree and the
% extra coefficients are zero. The Aitken-mode number is the negative control
% of the first script.

clear aerosolMeasure
aerosolMeasure(1).name = sprintf('CCN at %.1f %%', firstScript.ccnSetpoint_pct);  aerosolMeasure(1).values = W.ccn_sel_cm3;
aerosolMeasure(2).name = 'accumulation-mode number';                              aerosolMeasure(2).values = W.nacc_cm3;
aerosolMeasure(3).name = 'Aitken-mode number (control)';                          aerosolMeasure(3).values = W.nait_cm3;

required = table();
for mm = 1:numel(aerosolMeasure)

    % ln N_rad on ln aerosol alone ...
    aerosolMeasure(mm).fitSimple = fit_linear_model_block_bootstrap(safe_log(W.nrad_cm3), safe_log(aerosolMeasure(mm).values), W.local_day, ...
        'Names', "ln aerosol", bootOptions{:});

    % ... and with the liquid water path and the sun angle as extra predictors
    aerosolMeasure(mm).fitFull = fit_linear_model_block_bootstrap(safe_log(W.nrad_cm3), ...
        [safe_log(aerosolMeasure(mm).values), safe_log(W.lwp_gm2), W.mu0], W.local_day, ...
        'Names', ["ln aerosol" "ln LWP" "mu0"], bootOptions{:});

    required = [required; table(string(aerosolMeasure(mm).name), string(interval(aerosolMeasure(mm).fitSimple, "ln aerosol")), ...
        string(interval(aerosolMeasure(mm).fitFull, "ln aerosol")), string(interval(aerosolMeasure(mm).fitFull, "ln LWP")), ...
        string(interval(aerosolMeasure(mm).fitFull, "mu0")), aerosolMeasure(mm).fitSimple.n, aerosolMeasure(mm).fitSimple.n_blocks, ...
        'VariableNames', {'aerosol', 'slope_alone', 'slope_with_LWP_and_sun', 'coefficient_ln_LWP', 'coefficient_mu0', 'n', 'n_days'})]; %#ok<AGROW>

end
disp(required);

% the same number from the single slope of Part 7: ACI_N = b_a / b_N
[bCcn, ciCcn]   = fit_coefficient(fitCcn, "ln aerosol");
[bNacc, ciNacc] = fit_coefficient(fitNacc, "ln aerosol");
fprintf('From the coefficients of Part 7, ACI_N = b_a / b_N with b_N = %.3f:\n', b_N_rt);
fprintf('   CCN: %.2f [%.2f, %.2f]      accumulation mode: %.2f [%.2f, %.2f]\n', bCcn / b_N_rt, ciCcn / b_N_rt, bNacc / b_N_rt, ciNacc / b_N_rt);
fprintf('   (the first script, with the two-stream 1/3: %.2f [%.2f, %.2f] and %.2f [%.2f, %.2f])\n', 3 * bCcn, 3 * ciCcn, 3 * bNacc, 3 * ciNacc);

%%
% *Within days and between days.* The first script found that the response to
% the accumulation-mode number between days was twice the response within
% days, which is what one expects if part of the signal is weather. The same
% split is made here for the required droplet response
% (|split_within_between.m|): the day means hold only the differences between
% days, and the departures from the day mean hold only the changes during a
% day. During a day the sun and the aerosol both follow the clock, so for the
% within-day rows the fit that keeps the sun angle as a predictor is the one to
% read.

splitNames = {'aerosol', 'part', 'slope_alone', 'slope_with_LWP_and_sun', 'coefficient_mu0', 'n_points', 'n_days'};
splitTable = table();
for mm = 1:numel(aerosolMeasure)

    % [ln N_rad, ln aerosol, ln LWP, mu0] side by side, so that every fit uses the same scenes
    Z = [safe_log(W.nrad_cm3), safe_log(aerosolMeasure(mm).values), safe_log(W.lwp_gm2), W.mu0];
    complete = all(isfinite(Z), 2);

    % a day needs firstScript.minScenesPerDay scenes to enter the within-day fits, as in the first script
    [Zwithin, Zday, dayList] = split_within_between(Z, W.local_day, complete, firstScript.minScenesPerDay);

    % between days: one point per day (its mean), so a block is one day
    betweenSimple = fit_linear_model_block_bootstrap(Zday(:, 1), Zday(:, 2),   dayList, 'Names', "ln aerosol", bootOptions{:});
    betweenFull   = fit_linear_model_block_bootstrap(Zday(:, 1), Zday(:, 2:4), dayList, 'Names', ["ln aerosol" "ln LWP" "mu0"], bootOptions{:});

    % within days: departures from the day mean, resampled by day as before
    withinSimple  = fit_linear_model_block_bootstrap(Zwithin(:, 1), Zwithin(:, 2),   W.local_day, 'Names', "ln aerosol", bootOptions{:});
    withinFull    = fit_linear_model_block_bootstrap(Zwithin(:, 1), Zwithin(:, 2:4), W.local_day, 'Names', ["ln aerosol" "ln LWP" "mu0"], bootOptions{:});

    splitTable = [splitTable; ...
        table(string(aerosolMeasure(mm).name), "between days (day means)", string(interval(betweenSimple, "ln aerosol")), ...
              string(interval(betweenFull, "ln aerosol")), string(interval(betweenFull, "mu0")), betweenSimple.n, betweenSimple.n, 'VariableNames', splitNames); ...
        table(string(aerosolMeasure(mm).name), "within days", string(interval(withinSimple, "ln aerosol")), ...
              string(interval(withinFull, "ln aerosol")), string(interval(withinFull, "mu0")), withinSimple.n, withinSimple.n_blocks, 'VariableNames', splitNames)]; %#ok<AGROW>
end
disp(splitTable);

%%
% *Figure 4.* The radiative droplet number against (a) the NDROP droplet number,
% (b) CCN, (c) the accumulation-mode number and (d) the Aitken-mode number. The
% dashed line has slope 1.

fitNdrop = fit_linear_model_block_bootstrap(safe_log(W.nrad_cm3), safe_log(W.nd_cm3), W.local_day, 'Names', "ln aerosol", bootOptions{:});

clear relation
relation(1).x = W.nd_cm3;       relation(1).fit = fitNdrop;
relation(1).x_label = 'NDROP droplet number (cm^{-3})';                          relation(1).title = '(a) against NDROP (not independent)';
relation(2).x = W.ccn_sel_cm3;  relation(2).fit = aerosolMeasure(1).fitSimple;
relation(2).x_label = sprintf('CCN at %.1f %% supersaturation (cm^{-3})', firstScript.ccnSetpoint_pct);   relation(2).title = '(b) against CCN';
relation(3).x = W.nacc_cm3;     relation(3).fit = aerosolMeasure(2).fitSimple;
relation(3).x_label = 'Accumulation-mode number N_{acc} (cm^{-3})';              relation(3).title = '(c) against N_{acc}';
relation(4).x = W.nait_cm3;     relation(4).fit = aerosolMeasure(3).fitSimple;
relation(4).x_label = 'Aitken-mode number (cm^{-3})';                            relation(4).title = '(d) against the Aitken mode (control)';
[relation.y]               = deal(W.nrad_cm3);
[relation.y_label]         = deal('Radiative droplet number N_{rad} (cm^{-3})');
[relation.unit_name]       = deal('scenes');
[relation.reference_slope] = deal(1);

relationOptions = struct('n_bins', S.nResponseBins, 'n_cols', 2, 'reference_label', 'slope 1');

fig4 = fullfile(outFolder, 'rt_fig4_radiative_droplet_number.png');
plot_loglog_relation(relation, relationOptions, style, fig4);
show_saved_png(fig4);

%%
% *Do the measured droplets respond that much?* The first script measured the
% droplet response in two ways: the FM-120 cloud probe at Mt. Soledad and the
% NDROP product, each against CCN and against the accumulation-mode number
% (its Part 7; read here from the table it saves). Multiplying a measured
% $ACI_N$ by $b_N$ gives the aerosol coefficient $b_a$ that this droplet
% response would produce through the Twomey effect (my derivation: the chain
% rule, $b_a = b_N \cdot ACI_N$, the same step that gave $b_a = ACI_N/3$ in the
% first script). Figure 5 sets these next to the observed $b_a$.

measured = firstVerdict(firstVerdict.section == "activation", :);
pick     = @(text) measured(contains(measured.label, text), :);

clear group
group(1).section = sprintf('CCN at %.1f %%', firstScript.ccnSetpoint_pct);   group(1).fit = fitCcn;
group(1).fm = pick("FM-120 N_d vs CCN");      group(1).ndrop = pick("NDROP N_d vs CCN");
group(2).section = "Accumulation-mode number";                               group(2).fit = fitNacc;
group(2).fm = pick("FM-120 N_d vs N_acc");    group(2).ndrop = pick("NDROP N_d vs N_acc");

rows = table();
for gg = 1:numel(group)
    rows = add_summary_row(rows, group(gg).section, "observed coefficient b_a", group(gg).fit, "ln aerosol");
    for source = ["fm" "ndrop"]
        m = group(gg).(source);
        if source == "fm", sourceName = "FM-120"; else, sourceName = "NDROP"; end
        rows = [rows; table(string(group(gg).section), "expected from the " + sourceName + " droplet response", ...
            b_N_rt * m.estimate, b_N_rt * m.ci_low, b_N_rt * m.ci_high, m.n, m.n_days, ...
            'VariableNames', {'section', 'label', 'estimate', 'ci_low', 'ci_high', 'n', 'n_days'})]; %#ok<AGROW>
        fprintf('%-26s measured ACI_N (%s) = %.2f [%.2f, %.2f] -> expected b_a = %.2f [%.2f, %.2f]; observed b_a = %s; expected / observed = %.2f\n', ...
            group(gg).section + ":", sourceName, m.estimate, m.ci_low, m.ci_high, b_N_rt * m.estimate, b_N_rt * m.ci_low, b_N_rt * m.ci_high, ...
            interval(group(gg).fit, "ln aerosol"), b_N_rt * m.estimate / fit_coefficient(group(gg).fit, "ln aerosol"));
    end
end

forestOptions = struct('x_label', 'Coefficient of ln(aerosol) in ln \tau*, at a fixed liquid water path', ...
    'band', [0 b_N_rt], 'band_label', sprintf('Twomey effect, libRadtran: 0 to %.2f', b_N_rt), 'x_limits', [-0.15 0.5], ...
    'title', 'Observed aerosol coefficient, and what the measured droplet response would produce');

fig5 = fullfile(outFolder, 'rt_fig5_expected_vs_observed.png');
plot_response_summary(rows, forestOptions, style, fig5);
show_saved_png(fig5);

%% Part 9. Could the aerosol particles themselves dim the surface?
% The clear-sky irradiance that normalizes the transmittance does not know how
% much aerosol was present on the cloudy day (Part 1). Extra aerosol therefore
% lowers the transmittance directly, by scattering some light back to space and
% by absorbing some. The aerosol runs add a layer of aerosol to the cloudy run
% of the reference cloud, below the cloud, inside it, or above it, with four
% single-scattering albedos (1 = no absorption) and four optical depths.
%
% *Figure 6.* The change of the SW transmittance against the optical depth of
% the added layer. The dashed line is the observed response to a doubling of
% the aerosol.

% the observed response in transmittance units: the fitted b_a applied at the reference point
T_start     = rt.T_at(S.refLwp_gm2, median(W.nrad_cm3, 'omitnan'), mu0Ref);        % the model at the median radiative droplet number
tauStart    = 1 / T_start - 1;
observed_dT = [1 / (1 + tauStart * 2 ^ bCcn), 1 / (1 + tauStart * 2 ^ bNacc)] - T_start;

fprintf('Observed response at LWP %g g m-2, sun at %g deg, starting from T_SW = %.3f:\n', S.refLwp_gm2, S.refSza_deg, T_start);
fprintf('   doubling CCN changes T_SW by %+.3f, doubling the accumulation-mode number by %+.3f\n', observed_dT);

aerosolOptions = struct('observed_dT', mean(observed_dT), 'observed_label', 'observed, per doubling of the aerosol', ...
    'cloud_label', sprintf('Reference cloud: LWP %g g m^{-2}, N_d %g cm^{-3}, sun at %g%s', S.refLwp_gm2, S.refNd_cm3, S.refSza_deg, char(176)));

fig6 = fullfile(outFolder, 'rt_fig6_aerosol_layer.png');
plot_rt_aerosol_effect(aerosol(aerosol.lwp_gm2 == S.refLwp_gm2 & ~isClean, :), aerosolOptions, style, fig6);
show_saved_png(fig6);

%%
% *The two sensitivities.* The runs are summarized by two slopes for each
% position of the layer (my reduction of the runs):
%
% * the change of $T_{SW}$ per unit optical depth of an aerosol that only
% scatters, from the runs with a single-scattering albedo of 1;
% * the further change per unit _absorption_ optical depth,
% $\tau_{abs} = (1 - \omega_0)\,\tau_{aer}$, from the difference between the
% runs with absorption and the runs without, at the same optical depth.
%
% Both are fitted through the origin over all optical depths of the runs. The
% last two columns turn the slopes around: the optical depth an added layer
% would need to produce the observed response by itself.

needed_dT = mean(observed_dT);

slopeTable = table();
for pp = 1:numel(aerosolPlacement)

    atRef = aerosol.lwp_gm2 == S.refLwp_gm2 & aerosol.addPlacement == aerosolPlacement(pp);

    % scattering only
    scat = aerosol(atRef & aerosol.addSsa == 1, :);
    slopeScatter = scat.addAod550 \ scat.dT;                                      % least squares through the origin

    % absorption: each absorbing run minus the scattering-only run of the same optical depth
    absorbing = aerosol(atRef & aerosol.addSsa < 1, :);
    [~, twin] = ismember(absorbing.addAod550, scat.addAod550);
    tauAbs    = (1 - absorbing.addSsa) .* absorbing.addAod550;
    slopeAbsorb = tauAbs \ (absorbing.dT - scat.dT(twin));

    slopeTable = [slopeTable; table(aerosolPlacement(pp), round(slopeScatter, 3), round(slopeAbsorb, 2), ...
        round(needed_dT / slopeScatter, 1), round(needed_dT / slopeAbsorb, 3), ...
        'VariableNames', {'layer', 'dT_per_scattering_optical_depth', 'dT_per_absorption_optical_depth', ...
                          'scattering_optical_depth_needed', 'absorption_optical_depth_needed'})]; %#ok<AGROW>
end
disp(slopeTable);

% the same absorbing layer (optical depth 0.2, single-scattering albedo 0.9) under a thinner and a thicker cloud
other = aerosol(aerosol.addSsa == 0.90 & aerosol.addAod550 == 0.20, {'lwp_gm2', 'addPlacement', 'T_sw', 'dT'});
other = sortrows(other, {'lwp_gm2', 'addPlacement'});
other.T_sw = round(other.T_sw, 3);  other.dT = round(other.dT, 4);
disp(other);

%%
% *How much absorption does the measured black carbon give?* Dedrick et al.
% (2026, Table 2) report refractory black carbon at the Pier of 42, 26 and 14
% $\mathrm{ng\,m^{-3}}$ for the three aerosol classes. Multiplying a mass
% concentration by the mass absorption cross-section of black carbon and by the
% depth of the layer gives an absorption optical depth (my estimate: it assumes
% that the surface value holds up to cloud top, and it does not see a layer of
% smoke above the cloud).

layerDepth_m = 1000 * referenceCloud.z_km(end);                                         % surface to cloud top (m)
tauAbsBc     = S.rBC_ngm3 * 1e-9 * S.bcMac_m2g * layerDepth_m;                          % g m-3 * m2 g-1 * m
largestSlope = min(slopeTable.dT_per_absorption_optical_depth);                         % the most sensitive position

fprintf('Black carbon %g ng m-3 x %g m2 g-1 x %.0f m = absorption optical depth %.1e (%.1e with a coating enhancement of %g)\n', ...
    S.rBC_ngm3, S.bcMac_m2g, layerDepth_m, tauAbsBc, S.bcEnhancement * tauAbsBc, S.bcEnhancement);
fprintf('   -> change of T_SW at most %+.5f, which is %.1f %% of the observed response of %+.3f\n', ...
    largestSlope * S.bcEnhancement * tauAbsBc, 100 * largestSlope * S.bcEnhancement * tauAbsBc / needed_dT, needed_dT);
fprintf('Scattering: doubling an aerosol optical depth of %.2f adds %.2f; T_SW changes by %+.4f, %.0f %% of the observed response\n', ...
    R.baseAod550, R.baseAod550, slopeTable.dT_per_scattering_optical_depth(1) * R.baseAod550, ...
    100 * slopeTable.dT_per_scattering_optical_depth(1) * R.baseAod550 / needed_dT);

%% Part 10. How much do the assumed inputs matter?
% Each row changes one input of the reference calculation and leaves the rest.
% Three numbers are given for each:
%
% * |dT_SW|: the change of the transmittance at the reference point;
% * |S_N|: the response to the droplet number, from the runs with 100 and 400
% $\mathrm{cm^{-3}}$;
% * |Nrad_change_pct|: by how much the radiative droplet number of Part 8 would
% change if this row were the truth, computed as $\exp(-\Delta\ln\tau^{*}/S_N) - 1$
% (my derivation: a cloud that transmits more for the same droplets needs more
% droplets to match a given measurement).

referenceRuns = sortrows(assumptions(assumptions.label == "reference", :), 'nd_cm3');
yReference    = log(1 ./ referenceRuns.T_sw - 1);
S_N_reference = (yReference(end) - yReference(1)) / log(referenceRuns.nd_cm3(end) / referenceRuns.nd_cm3(1));
middle        = referenceRuns.nd_cm3 == S.refNd_cm3;

assumptionTable = table();
for vv = 1:nVariants
    runs = sortrows(assumptions(assumptions.label == string(assumptionList{vv, 1}), :), 'nd_cm3');
    y    = log(1 ./ runs.T_sw - 1);
    assumptionTable = [assumptionTable; table(string(assumptionList{vv, 1}), round(runs.T_sw(middle), 4), ...
        round(runs.T_sw(middle) - referenceRuns.T_sw(middle), 4), ...
        round((y(end) - y(1)) / log(runs.nd_cm3(end) / runs.nd_cm3(1)), 3), ...
        round(100 * (exp(-(y(middle) - yReference(middle)) / S_N_reference) - 1), 1), ...
        round(runs.sw_down_clear_Wm2(middle), 1), ...
        'VariableNames', {'changed_input', 'T_SW', 'dT_SW', 'S_N', 'Nrad_change_pct', 'clear_sky_Wm2'})]; %#ok<AGROW>
end
disp(assumptionTable);

% the numbers of this run, in one small file
summary = table( ...
    ["b_LWP, libRadtran"; "b_mu, libRadtran"; "b_N, libRadtran (upper limit of b_a)"; "S_N at the reference point"; ...
     "dT_SW per doubling of N_d at the reference point"; "median radiative droplet number (cm-3)"; ...
     "required ACI_N, CCN"; "required ACI_N, accumulation mode"; "required ACI_N, Aitken mode (control)"], ...
    [simBeta(2); simBeta(4); b_N_rt; S_N_ref; dT_doubling; median(W.nrad_cm3, 'omitnan'); ...
     fit_coefficient(aerosolMeasure(1).fitSimple, "ln aerosol"); fit_coefficient(aerosolMeasure(2).fitSimple, "ln aerosol"); ...
     fit_coefficient(aerosolMeasure(3).fitSimple, "ln aerosol")], ...
    'VariableNames', {'quantity', 'value'});
summaryCsv = fullfile(outFolder, 'aci_expected_signal_summary.csv');
writetable(summary, summaryCsv);

% record the settings of this run, including the random seed
settingsFile = fullfile(outFolder, 'aci_expected_signal_settings.json');
fid = fopen(settingsFile, 'w');
fprintf(fid, '%s\n', jsonencode(struct('S', S, 'R', R), 'PrettyPrint', true));
fclose(fid);
fprintf('Summary saved to %s\nSettings of this run (seed %d) saved to %s\n', summaryCsv, S.rngSeed, settingsFile);

%% Part 11. What this changes in the verdict of the first script
% Everything in this part is my assessment. The numbers are from the run of
% 2 Dec 2026, and each is printed in the part named next to it. The four items
% answer the four questions of the introduction.
%
% *1. Closure: yes (high confidence).*
%
% * No input of the model was adjusted to the transmittance of the scenes. The
% inputs are values from the literature, values measured for the scenes (cloud
% base, surface temperature) or stated assumptions (Part 2).
% * The regression of the first script, fitted to simulated scenes, returns
% $b_{LWP}$ = 0.80 and $b_\mu$ = -1.10. The scenes give 0.82 [0.77, 0.86] and
% -1.11 [-1.20, -1.02] (Part 7). The sun-angle term was an empirical correction
% in the first script. It is now a prediction, and the data meet it.
% * The radiative droplet number has no trend with the liquid water path:
% +0.03 [-0.07, +0.14] (Part 8).
% * It has a weak trend with the sun: -0.21 [-0.42, -0.00] per unit of $\mu_0$.
% From a low to a high sun the scenes need 14 % fewer droplets, which is 0.015
% in transmittance at the reference point. Within days the trend is stronger
% (-0.4). I do not know its cause. Candidates, none of them tested (my
% speculation): a daily cycle of the cloud, such as patchier cloud near midday,
% which transmits more at the same liquid water path; three-dimensional effects
% when the sun is low; the clear-sky estimate at a low sun; the angular
% response of the pyranometer.
%
% *2. The Twomey signal: the upper limit of the aerosol coefficient is 0.40, not
% 1/3 (high confidence, for a horizontally uniform adiabatic cloud).*
%
% * $S_N$ is 0.40 for the median scene and 0.32 to 0.47 for the middle 90 % of
% the scenes. The regression on simulated scenes gives $b_N$ = 0.40 (Parts 6
% and 7).
% * The result does not hang on the details of the calculation. The other band
% model with the other droplet parameterization gives 0.39. The number of
% streams and of cloud layers changes it by 0.001 or less, and no assumed
% input changes it by more than 0.003 (Part 10).
% * The reason is understood (Part 6). The asymmetry parameter rises with
% droplet size, which adds 0.06. The height of the sun moves $S_N$ around 1/3:
% with $g$ fixed it is 0.29 with the sun at 70 degrees and 0.38 at 20 degrees.
% * In transmittance, doubling the droplet number lowers $T_{SW}$ by 0.066 at
% the reference point. The two-stream estimate of the first script was 0.055.
%
% *3. The droplet response that the signal requires is about one half, and the
% measured response is smaller.*
%
% * All scenes: $ACI_N$ = 0.45 [0.20, 0.74] for CCN and 0.55 [0.33, 0.77] for
% the accumulation-mode number. The Aitken mode, the negative control, gives
% 0.00 [-0.09, +0.11] (Part 8). The first script, with 1/3, had 0.55 and 0.63.
% * Within days, with the sun angle kept as a predictor: 0.46 [0.06, 0.87] for
% CCN and 0.36 [0.11, 0.62] for the accumulation mode; control 0.08
% [-0.03, 0.18]. Between days: 0.39 [-0.14, 0.82] and 0.57 [0.17, 0.90];
% control -0.06 [-0.31, 0.18]. For the accumulation mode the within-day
% response is about 60 % of the between-day response; in the first script it
% was about half. A caution: without the sun-angle term the control gives 0.11
% [0.01, 0.21] within days, so the daily cycle that the sun and the aerosol
% share can by itself produce within-day slopes of about 0.1.
% * The measured droplet responses are smaller: 0.36 and 0.35 for the
% accumulation mode and 0.16 and 0.10 for CCN (first script, Part 7). Through
% the Twomey effect they would give an aerosol coefficient of 0.14 where 0.21
% is observed (two-thirds), and 0.06 or 0.04 where 0.18 is observed (a third
% and a fifth). The intervals overlap (Figure 5).
% * The level of the droplet number is plausible. The median radiative droplet
% number is 269 $\mathrm{cm^{-3}}$. In the scenes that also have NDROP it is 286,
% and NDROP has 287. The FM-120 at Mt. Soledad measured a median of 149 in
% cloud (first script; another place and mostly other hours). NDROP is also computed from transmitted
% sunlight and the liquid water path, so its agreement shows that two
% calculations of one kind agree, not that either is right. The assumed inputs
% move the radiative number by up to 25 % each (Part 10), and cloud that is
% patchy inside a scene lowers it below the true number (my inference from the
% plane-parallel bias; size not estimated).
% * The radiative droplet number is below the CCN number at 0.1 %
% supersaturation in 65 % of the scenes, and below CCN at 0.2 % in 90 %. CCN
% numbers fall toward lower supersaturation, so for most scenes the
% supersaturation at which CCN equals the radiative droplet number is below
% 0.1 % (my inference). Dedrick et al. (2026, abstract) retrieved 0.03 % to
% 0.13 % at EPCAPE with other methods.
%
% *4. Aerosol extinction: not the explanation (high confidence for the aerosol
% measured at the surface; not tested for smoke above the cloud).*
%
% * An aerosol that only scatters changes $T_{SW}$ by -0.027 to -0.029 per unit
% of optical depth. Doubling an optical depth of 0.1 gives -0.003, which is 9 % of
% the observed response to a doubling of the aerosol (-0.031). To produce that
% response alone, scattering would need 1.1 to 1.2 of optical depth; the first
% script estimated 1.5 to 1.8.
% * Absorption changes $T_{SW}$ by -0.6 per unit of absorption optical depth
% below or above the cloud and by -0.8 inside it, so 0.04 to 0.05 would be
% needed; the first script estimated 0.05 to 0.06 below the cloud. The black
% carbon measured at the Pier gives 0.0002 to 0.0004, which is 1 % of the
% observed response.
% * The limit of this statement: the black carbon was measured at the surface.
% A smoke layer above the cloud with an optical depth of 0.2 and a
% single-scattering albedo of 0.9 would lower $T_{SW}$ by 0.02 (Part 9), and
% the surface instruments would not see it. I have not looked for such layers
% in the EPCAPE data. To explain the signal, a layer aloft would also have to
% be present when the aerosol at the surface is high.
%
% *What this does to the verdict.* The verdict of the first script stands:
% worth more time, as a hypothesis to test. Three things are firmer than they
% were.
%
% * _The method._ The first script could say that the liquid-water-path
% exponent matched 5/6. Now a model with no adjusted input reproduces the
% dependence on both the liquid water path and the sun.
% * _The size of the signal._ The observed coefficients, 0.18 and 0.21, are
% about half of the largest value the Twomey effect allows (0.40). Against 1/3
% they looked like more than half.
% * _One alternative is removed:_ extinction by the aerosol that the Pier
% instruments measure.
%
% What does not change is why my confidence that the signal is the Twomey
% effect stays low to moderate.
%
% * The measured droplets respond less than the signal requires (item 3), and
% neither droplet measurement is a good test: NDROP is not independent of the
% transmittance, and the FM-120 is at another place.
% * Days differ in more than aerosol. The model cloud is horizontally uniform.
% It cannot say whether polluted days have more uniform cloud, which would
% produce the same signal with no change in the droplets (first script,
% Part 11).
% * The sun-angle remainder of item 1 shows that something changes through the
% day that the model does not hold. It is half the size of the aerosol signal.
% * This calculation says nothing new about the response with the liquid water
% path left free, which is what the surface feels. In the first script it was
% +0.01 [-0.17, +0.18] for CCN.
%
% *What I would do next (my suggestions; the list of the first script, updated).*
%
% # *Estimate the plane-parallel bias scene by scene.* The model can be
% evaluated at the liquid water path of every minute of a scene. The mean of
% those transmittances, compared with the transmittance at the mean liquid
% water path, estimates how much the patchiness of that scene raises its
% transmittance (the independent-pixel approximation of Cahalan et al. 1994,
% cited from memory; applying it here with the 1-min liquid water path that the
% first script already loads is my suggestion). If the correction differs
% between clean and polluted scenes, part of the signal is cloud structure.
% The same numbers would show whether patchiness explains the sun-angle
% remainder.
% # *Bring in the weather*, as before: back-trajectory clusters, wind
% direction, inversion strength and cloud-top height as covariates.
% # *Get a droplet number that does not come from the radiation*, as before.
% # *Get an aerosol number that covers all three classes*, as before.
% # *Pin down the inputs that matter.* Part 10 ranks them: the surface albedo
% around the Pier first, then the adiabatic fraction and $k$. Water vapor, the
% background aerosol and the height of the cloud base hardly matter. A look
% for aerosol layers above the cloud, with a lidar or the ceilometer, would
% close the question that item 4 leaves open.
% # *Then the albedo.* The same calculation gives the top-of-atmosphere albedo
% of each model cloud if |zout toa| is added to the |uvspec| input, which now
% asks for the surface only (|write_uvspec_input_file.m|).

%% Bibliography
% Where a reference was not read for this script, the entry says where its
% details come from.
%
% *Project documents*
%
% * The first script: |aci_exploration_sw_transmittance.mlx| in this folder, with
% its own bibliography.
% * The review: |ACI_Radiative_Impacts_Literature_Review_v4.docx| (Scripps - UCSD /
% EPCAPE / Meeting Notes). Equations 7.20 and 7.21; Section 12.3 (Candidate D).
%
% *The cloud model*
%
% * Bolton, D., 1980: The computation of equivalent potential temperature.
% _Mon. Wea. Rev._, 108, 1046-1053. (Saturation vapor pressure in
% |adiabatic_lwc_lapse_rate.m|. Formula and details from memory.)
% * Grosvenor, D. P., and coauthors, 2018: Remote sensing of droplet number
% concentration in warm clouds: A review of the current state of knowledge and
% perspectives. _Rev. Geophys._, 56, 409-453, doi:10.1029/2017RG000593. (Read
% for this script: Sections 2.2 and 2.3 with Eqs. 6 to 10, 13, 14 and 17.)
% * Martin, G. M., D. W. Johnson, and A. Spice, 1994: The measurement and
% parameterization of effective radius of droplets in warm stratocumulus
% clouds. _J. Atmos. Sci._, 51, 1823-1842. (The value $k$ = 0.80, as quoted by
% Grosvenor et al. 2018. Details from their reference list; not read.)
% * Merk, D., H. Deneke, B. Pospichal, and P. Seifert, 2016: Investigation of
% the adiabatic assumption for estimating cloud micro- and macrophysical
% properties from satellite and ground observations. _Atmos. Chem. Phys._, 16,
% 933-952, doi:10.5194/acp-16-933-2016. (As quoted by Grosvenor et al. 2018.
% Details from their reference list; not read.)
% * Min, Q., and coauthors, 2012: Comparison of MODIS cloud microphysical
% properties with in-situ measurements over the Southeast Pacific. _Atmos.
% Chem. Phys._, 12, 11261-11273, doi:10.5194/acp-12-11261-2012. (As quoted by
% Grosvenor et al. 2018. Details from their reference list; not read.)
%
% *Radiative transfer* (details as listed in the user's guide that comes with
% libRadtran 2.0.6, unless noted)
%
% * Anderson, G., S. Clough, F. Kneizys, J. Chetwynd, and E. Shettle, 1986: AFGL
% atmospheric constituent profiles (0-120 km). Tech. Rep. AFGL-TR-86-0110, Air
% Force Geophysics Laboratory. (The midlatitude summer and winter atmospheres.)
% * Buras, R., T. Dowling, and C. Emde, 2011: New secondary-scattering
% correction in DISORT with increased efficiency for forward scattering.
% _J. Quant. Spectrosc. Radiat. Transfer_, 112, 2028-2034. (The intensity
% correction that is switched off here; |write_uvspec_input_file.m| says why.)
% * Emde, C., and coauthors, 2016: The libRadtran software package for radiative
% transfer calculations (version 2.0.1). _Geosci. Model Dev._, 9, 1647-1672,
% doi:10.5194/gmd-9-1647-2016. (Details from memory.)
% * Gasteiger, J., C. Emde, B. Mayer, R. Buras, S. A. Buehler, and O. Lemke, 2014:
% Representative wavelengths absorption parameterization applied to satellite
% channels and spectral bands. _J. Quant. Spectrosc. Radiat. Transfer_, 148,
% 99-115, doi:10.1016/j.jqsrt.2014.06.024. (The REPTRAN band model.)
% * Hu, Y. X., and K. Stamnes, 1993: An accurate parameterization of the
% radiative properties of water clouds suitable for use in climate models.
% _J. Climate_, 6, 728-742.
% * Kato, S., T. P. Ackerman, J. H. Mather, and E. Clothiaux, 1999: The
% k-distribution method and correlated-k approximation for a shortwave
% radiative transfer model. _J. Quant. Spectrosc. Radiat. Transfer_, 62, 109-121.
% * Mayer, B., and A. Kylling, 2005: Technical note: The libRadtran software
% package for radiative transfer calculations - description and examples of
% use. _Atmos. Chem. Phys._, 5, 1855-1877.
% * Stamnes, K., S.-C. Tsay, W. Wiscombe, and K. Jayaweera, 1988: Numerically
% stable algorithm for discrete-ordinate-method radiative transfer in multiple
% scattering and emitting layered media. _Appl. Opt._, 27, 2502-2509. (DISORT.
% Details from memory; the user's guide lists the 2000 report by Stamnes, Tsay,
% Wiscombe and Laszlo.)
%
% *Observations and aerosol*
%
% * Bond, T. C., and R. W. Bergstrom, 2006: Light absorption by carbonaceous
% particles: An investigative review. _Aerosol Sci. Technol._, 40, 27-67. (Mass
% absorption cross-section of black carbon, 7.5 $\mathrm{m^2\,g^{-1}}$ at 550 nm.
% Value and details from memory; check before citing.)
% * Cahalan, R. F., W. Ridgway, W. J. Wiscombe, T. L. Bell, and J. B. Snider,
% 1994: The albedo of fractal stratocumulus clouds. _J. Atmos. Sci._, 51,
% 2434-2455. (Plane-parallel bias and independent-pixel approximation. Details
% from memory.)
% * Dedrick, J. L., and coauthors, 2026: Quantitative estimates of upwind and
% on-site particle scavenging and retrieved cloud supersaturations from urban
% coastal stratocumulus during EPCAPE. _J. Atmos. Sci._, 83, 1061-1082,
% doi:10.1175/JAS-D-26-0004.1. (Used here: the abstract and Table 2.)
% * Long, C. N., and T. P. Ackerman, 2000: Identification of clear skies from
% broadband pyranometer measurements and calculation of downwelling shortwave
% cloud effects. _J. Geophys. Res._, 105, 15609-15626, doi:10.1029/2000JD900077.
% (Details from memory.)
%
% *Not from a source.* The Eddington expression for the transmittance in Part 6
% is written from memory of textbook treatments and has no reference attached.
% Its agreement with the libRadtran runs, to within 0.01 in $S_N$, is the only
% check made of it.
