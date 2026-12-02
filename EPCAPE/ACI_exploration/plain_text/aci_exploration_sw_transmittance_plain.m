%% Aerosol, cloud droplets and shortwave transmittance at EPCAPE: is there a signal worth pursuing?
% *Purpose.* This live script is a first test, not a finished analysis. The
% question is whether the EPCAPE data show any simple relationship between the
% aerosol, the cloud droplets, and the sunlight that reaches the surface under
% cloud, and whether that relationship is clear enough to justify more work. It
% uses the shortwave (SW) transmittance, because that is already available; cloud
% albedo is left for later.
%
% *Approach.* The script
%
% # finds every *single-layer, non-precipitating, overcast, liquid cloud scene*
% over the Scripps Pier in daylight during the EPCAPE year (Parts 3-5);
% # asks whether the *droplet number* follows the aerosol (Part 7);
% # *groups the scenes* by CCN concentration, by accumulation-mode aerosol number
% and by droplet number, and compares the SW transmittance of the groups *at the
% same liquid water path* (Part 8);
% # asks whether the *droplet size* responds (Part 9);
% # repeats the main test in the subsets suggested by Section 12.3 of the ACI
% literature review (coupled and decoupled cloud, the three aerosol
% size-distribution classes) and in checks of my own: changes within a day
% only, morning and afternoon, seasons, and other scene definitions (Part 10);
% # gives a verdict with its caveats (Part 11).
%
% *What this script finds* (run of 1 Dec 2026 with the settings below; the printed
% output under each part is always current, the numbers quoted in the text are
% from that run; square brackets hold 95 % confidence intervals)
%
% # *The scenes.* 1391 half-hour cloud scenes (696 h) on 164 days pass the
% filters, most of them between April and September. 922 have a CCN value and
% 1043 an accumulation-mode aerosol number.
% # *The liquid water path controls the transmittance, as it should.* The model
% of Part 1 explains 84 to 85 % of the variance of $\ln\tau^{*}$, and the fitted
% exponent of the liquid water path is 0.82 [0.77, 0.87], against 5/6 = 0.83 for
% an adiabatic cloud. Until the liquid water path is held fixed nothing shows:
% the rank correlation between transmittance and CCN is +0.04.
% # *At a fixed liquid water path, scenes with more aerosol transmit less
% sunlight.* The aerosol coefficient $b_a$ is +0.18 [+0.07, +0.32] for CCN at
% 0.2 % and +0.21 [+0.13, +0.30] for the accumulation-mode number, inside the
% range of 0 to 1/3 that the Twomey effect allows. Doubling either one lowers
% the transmittance by about 0.03 (for CCN from 0.38 to 0.35, at 70 $\mathrm{g\,m^{-2}}$
% and a solar zenith angle of 45 degrees). The Aitken-mode number, used as a
% negative control, shows nothing: -0.02 [-0.07, +0.03].
% # *The sign is robust; the size is not well determined.* All 38 fits with CCN
% or the accumulation-mode number at a fixed liquid water path are positive
% (0.09 to 0.31), and 30 of the 38 intervals exclude zero. The fits cover coupled
% and decoupled cloud, the aerosol classes, seasons, sun angle, morning and
% afternoon, the scene definition, and changes within a day only.
% # *The droplets respond less than the radiation does.* The droplet number
% rises with the accumulation-mode number with a slope of 0.36 [0.12, 0.53]
% (FM-120, in cloud at Mt. Soledad) and 0.35 [0.10, 0.60] (NDROP). With CCN the
% slopes, 0.16 [-0.16, 0.40] and 0.10 [-0.16, 0.37], cannot be told from zero.
% If the dimming were all Twomey effect it would need slopes of 0.55 to 0.63 (my
% derivation, Part 1). The in situ droplet size decreases with aerosol, as
% expected, but not by an amount that can be told from zero.
% # *With the liquid water path free, CCN shows no net effect.* Scenes with more
% CCN have a lower liquid water path (slope -0.21 [-0.40, -0.02]), and this
% cancels the dimming: the total response is +0.01 [-0.17, +0.18]. For the
% accumulation-mode number it is +0.13 [-0.00, +0.27].
% # *The contrasts asked for in Section 12.3 are not resolved.* The response is
% larger for coupled than for decoupled cloud, and larger in the Bimodal aerosol
% class than in the two broad classes, which is the direction the review
% predicts for the classes. But the differences are much smaller than their
% intervals.
% # *The accumulation-mode number does not cover all of the aerosol.* Mode fits
% exist for the Bimodal and Broad Aitken classes only, which is how Dedrick et
% al. (2026) made them. The accumulation-mode results therefore leave out most
% of the Broad Accumulation class, about a fifth of the scenes (Part 3).
%
% *Verdict (my assessment; Part 11 gives the reasons).* Worth pursuing. I am
% moderately confident that an aerosol-linked signal exists in the transmittance
% at a fixed liquid water path. I have low confidence that it is the Twomey
% effect: the droplet link is weak, days differ in more than aerosol, and
% absorbing aerosol has not been ruled out. The first next step is a radiative
% transfer calculation of the signal to expect.
%
% *Update, 2 Dec 2026: that calculation is done.* The companion script
% |aci_expected_signal_libradtran.mlx| computes the signal to expect with
% libRadtran. It changes three statements of this script, which are left below
% as they were written on 1 Dec. (1) The Twomey effect allows $b_a$ from 0 to
% 0.40, not 0 to 1/3, so the droplet response that the signal requires is 0.45
% to 0.55, not 0.55 to 0.63. (2) The sun-angle term $b_\mu$, added here as an
% empirical correction, is what the calculation predicts: -1.10, against the
% fitted -1.11. (3) Extinction by the aerosol measured at the Pier does not
% explain the signal: its scattering gives about a tenth of the observed
% response and its black carbon about 1 %. The verdict is unchanged.
%
% *Confidence and sources.* Statements about physics cite their source. Three
% labels mark what is not from a source: "(my derivation)" for algebra done here
% from cited equations, "(my inference)" for an interpretation, and "(my
% choice)" for an analysis decision. "The review" is the document
% |ACI_Radiative_Impacts_Literature_Review_v4.docx|; equation and section numbers
% such as Eq. 7.20 refer to it. Papers that I know only through the review are
% cited as the review summarizes them. Full references are in the Bibliography.
%
% *How to run.* Open this file in MATLAB (R2024b), make its folder the current
% folder, and press Run. With the cache in |output/| a run takes about 20 s
% (timed in batch mode on Andrew's Mac, MATLAB start-up included). Without it
% the inputs are read again: a few seconds more when the caches of the
% |SW_trans_vs_CCN| scripts exist, several minutes when the 1-min grid has to be
% built from the netCDF files (that case was not timed here). The functions are
% in |functions/|; figures, the table of cloud scenes and the cache are written
% to |output/|. The figures start from MATLAB's factory graphics defaults
% (|new_figure.m|), so a dark |startup.m| theme does not affect them.

%% Part 1. The physics in brief, and what is being tested
% *The chain.* More aerosol particles that can act as cloud condensation nuclei
% (CCN) give more cloud droplets. If the cloud holds the same amount of liquid
% water, the droplets must be smaller, their combined cross-section is larger,
% the cloud's optical depth is larger, and the cloud reflects more sunlight and
% transmits less to the surface. This is the Twomey effect (Twomey 1977; the
% review, Secs. 2 and 7.1). Each link can fail in real clouds, and the liquid
% water does not have to stay the same, so the chain has to be tested link by link.
%
% *Three relations from the literature.*
%
% * _Activation._ The droplet number $N_d$ rises with the aerosol number $N_a$ as
% a power law, $N_d \propto N_a^{ACI_N}$, with
% $ACI_N = d\ln N_d / d\ln N_a$ between 0 (aerosol makes no difference) and 1
% (every added particle becomes a droplet). At Point Reyes, California, the
% average was 0.48, with values between 0.18 and 0.69 depending on the method
% (McComiskey et al. 2009, as summarized in the review, Sec. 4.2).
% * _Optical depth._ For a cloud whose liquid water increases linearly with
% height (an adiabatic cloud), $\tau \propto N_d^{1/3}\,LWP^{5/6}$ (the review,
% Eq. 7.20; the review notes that this derivation is its own and should be
% checked against Grosvenor et al. 2018).
% * _Transmittance._ A cloud layer that does not absorb, over a dark surface,
% transmits $T = 1/[1 + \tau(1-g)/2]$, where $g \approx 0.85$ is the asymmetry
% parameter of cloud droplets (the review, Eq. 7.21, which quotes the two-stream
% result of Bohren and Clothiaux 2006, Eqs. 5.51-5.52; I have not checked the book).
%
% *Combining them (my derivation).* Solving the transmittance relation for the
% optical depth gives a quantity that can be computed from the measured
% transmittance alone,
%
% $$\tau^{*} \equiv \frac{1}{T} - 1 = \frac{\tau\,(1-g)}{2}$$
%
% I call $\tau^{*}$ the _transmittance optical depth_ (my name). Taking the
% logarithm and inserting the other two relations,
%
% $$\ln\tau^{*} = \mathrm{const} + \frac{5}{6}\ln LWP + \frac{1}{3}\ln N_d = \mathrm{const} + \frac{5}{6}\ln LWP + \frac{ACI_N}{3}\ln N_a$$
%
% So a straight-line fit of $\ln\tau^{*}$ on $\ln LWP$ and $\ln N_a$ tests the
% whole chain at once, and the theory predicts both slopes: *5/6 = 0.83 for the
% liquid water path*, and *between 0 and 1/3 for the aerosol* (0 if the aerosol
% does nothing, 1/3 if every added particle becomes a droplet). McComiskey et
% al. (2009) write the same bound as $ACI_\tau = ACI_N/3$ (as I recall their
% paper; the review quotes only the 0-1 range of $ACI_N$).
%
% *In transmittance units (my derivation).* Differentiating the transmittance
% relation, $dT/d\ln\tau = -T(1-T)$, so at fixed liquid water path
% $dT/d\ln N_d = -T(1-T)/3$. This is the transmittance twin of the albedo
% susceptibility $\alpha(1-\alpha)/3$ (the review, Eq. 7.24, attributed there to
% Platnick and Twomey 1994), because $T = 1 - \alpha$ for a cloud that does not
% absorb over a dark surface. It is also the fixed-LWP case of the expression in
% Sec. 8 of the review, which the review labels as its own extrapolation.
%
% *The model fitted in this script (my choice).*
%
% $$\ln\tau^{*} = b_0 + b_{LWP}\,\ln LWP + b_{a}\,\ln(\mathrm{aerosol}) + b_{\mu}\,\mu_0 + \mathrm{residual}$$
%
% The last term is not part of the theory above. The two-stream relation has no
% sun angle in it, but a real cloud transmits a larger fraction of the sunlight
% when the sun is high, even after dividing by the clear-sky irradiance. A
% linear term in $\mu_0$, the cosine of the solar zenith angle, is an empirical
% correction for that (my choice; Part 10 checks that a curved term does not
% change the result).
%
% *What is, and what is not, an independent measurement.* This decides how much
% each result can be trusted, so it is stated before any data are shown.
%
% * The *SW transmittance* (pyranometer) and the *liquid water path* (microwave
% radiometer) are independent of each other.
% * The *MFRSR cloud optical depth* is also derived from transmitted sunlight (at
% 415 nm). It is a second measurement of nearly the same thing as the SW
% transmittance.
% * The *MFRSR effective radius* is computed from that optical depth and the
% liquid water path. In the 20-s product, $\ln r_e$ regresses on $\ln\tau$ and
% $\ln LWP$ with slopes -1.01 and +0.94 and $R^2$ = 0.90 (my check on the file,
% 1 Dec 2026), as expected from $r_e \propto LWP/\tau$ (the review, Eq. 7.17).
% * The *NDROP droplet number* is computed from the same optical depth and
% liquid water path with an adiabatic cloud model (the review, Sec. 12.3;
% Zhang et al. 2023 evaluate the product). For an adiabatic cloud
% $N_d \propto \tau^{3}\,LWP^{-5/2}$ (my derivation, from the adiabatic relations
% in Sec. 7.7 of the review).
%
% So at a fixed liquid water path, a cloud that transmits less sunlight is
% assigned a larger optical depth, a smaller effective radius and more droplets
% *by construction*. A relationship between the SW transmittance and the NDROP
% droplet number or the MFRSR effective radius is therefore partly built in, and
% cannot by itself show an aerosol effect (the review calls this the main risk
% of its Candidate A, Sec. 12.3). The measurements that are independent of the
% radiation are the *in situ aerosol at the Pier* (the CCN counter and the fitted
% aerosol size distributions) and the *in situ cloud probe at Mt. Soledad* (the
% FM-120). The tests in this script that carry weight use those.
%
% *Cautions from the meeting with Dan Lubin (5 Oct 2026) and how each is handled.*
%
% * Aerosol optical depth cannot be measured under cloud: the aerosol here is
% measured in situ at the surface (CCN, size distributions).
% * Hold the liquid water path fixed: it is a predictor in every fit, and the
% groups are compared at the same liquid water path.
% * Screen the scenes first (single layer, overcast, no drizzle, LWP 20-300
% $\mathrm{g\,m^{-2}}$, daylight): Part 4.
% * Hours within one cloud event are not independent: every confidence interval
% comes from resampling whole days (Part 2).
% * A null result needs a detection limit: Part 8 states the smallest response
% this data set could have detected.
% * A model that fits shows consistency, not proof: the verdict in Part 11 is
% worded accordingly.

%% Part 2. Settings
% Every number that defines the analysis is set here, with its units. Change a
% value and run the script again to see how the results respond.
%
% *Confidence intervals.* All intervals in this script are 95 % intervals from a
% _day-block bootstrap_ (|fit_linear_model_block_bootstrap.m|): whole local days
% are drawn at random with replacement and the fit is repeated. Cloud scenes of
% one day share the same air mass, and the hourly CCN value is shared by the
% windows of one hour, so the scenes are not independent samples. Resampling days
% makes the interval reflect the number of independent days instead of the
% number of scenes. The random number generator is seeded (|S.rngSeed|), so the
% script gives the same numbers every time it is run.

clear variables


% ---------------------------------------------------------------------
% ----- Which minutes count as a cloud scene (find_cloud_scenes.m) -----
% ---------------------------------------------------------------------

S.applyDaytime          = true;
S.szaMax_deg            = 80;        % largest solar zenith angle (degrees). Nearer the horizon both
                                     % irradiances are small and the transmittance is noisy.

S.applyLwp              = true;
S.lwpMin_gm2            = 20;        % smallest liquid water path (g m-2). The microwave-radiometer
                                     % uncertainty is largest below ~30 g m-2 (the review, Sec. 8).
S.lwpMax_gm2            = 300;       % largest liquid water path (g m-2). 20-300 is the range in the
                                     % notes of the 5 Oct 2026 meeting with Dan Lubin.

S.applyNoPrecip         = true;
S.rainWindow_min        = 15;        % no rain within +/- this many minutes
S.rainSites             = "Pier";    % which disdrometer(s): "Pier", "Soledad" or both

S.applySingleLayer      = true;      % at most one radar (KAZR-ARSCL) layer, no second ceilometer base
S.requireArscl          = false;     % true = also drop minutes without ARSCL data

S.applyLiquid           = true;      % proxy for liquid phase: the cloud is low
S.maxCloudTop_m         = 3000;      % highest cloud top (m above ground)
S.maxCloudBase_m        = 3000;      % highest cloud base (m above ground)

S.applyPersistence      = true;      % the ceilometer sees cloud overhead for most of the surrounding minutes
S.persistenceSites      = "Pier";
S.persistHalfWindow_min = 10;        % half-width of the surrounding window (minutes)
S.persistMinFraction    = 0.9;       % fraction of that window that must be cloudy
S.persistMinCoverage    = 0.5;       % fraction of that window that must have ceilometer data

S.applyOvercast         = true;      % the whole sky dome is cloudy (the pyranometer sees the whole dome)
S.minSkyCover           = 0.9;       % smallest MFRSR sky cover (0-1)

S.applyCoupled          = false;     % true = keep only cloud coupled to the surface air.
                                     % false = keep both; Part 10 compares them.
S.maxCbhAboveLcl_m      = 150;       % coupled if the cloud base is less than this far above the LCL (m);
                                     % Jones et al. (2011), as used by Dedrick et al. (2026)
S.coupledSmooth_min     = 10;        % moving-median window for (cloud base - LCL) (minutes)


% ---------------------------------------------------------------------
% ----------- How the minutes are averaged into scene windows ----------
% ---------------------------------------------------------------------

S.averageWindow_min     = 30;        % length of one scene window (minutes). The Pier CCN is hourly, so a
                                     % shorter window adds scenes but no aerosol information.
S.minPassFraction       = 0.5;       % fraction of the window's minutes that must pass every filter
S.minCoverage           = 0.5;       % fraction of the passing minutes that must have a value, for the
                                     % variables with gaps (NDROP, MFRSR, cloud base, LCL)
S.utcOffset_h           = -8;        % local standard time - UTC (hours); defines the local day (PST)
S.maxTswForLog          = 0.98;      % cap on T_SW before ln(1/T_SW - 1), so the logarithm stays finite


% ---------------------------------------------------------------------
% ------------------------------ Aerosol -------------------------------
% ---------------------------------------------------------------------

S.ccnSetpoint_pct       = 0.2;       % CCN-counter supersaturation used as the main aerosol measure (%).
                                     % It is close to the cloud supersaturations of 0.03-0.13 % that
                                     % Dedrick et al. (2026) retrieve (the review, Sec. 12.1). Part 10
                                     % repeats the main test at all six setpoints.
S.nGroups               = 3;         % number of equal-count groups (3 = thirds)


% ---------------------------------------------------------------------
% -------------------- In situ cloud probe (FM-120) --------------------
% ---------------------------------------------------------------------

S.fmCloudLwc_gm3        = 0.01;      % Mt. Soledad is in cloud when the FM-120 LWC exceeds this (g m-3)
S.fmMinIntervals        = 6;         % fewest in-cloud 5-min intervals for an hour to count (6 = half)
S.fmExcludeRain         = true;      % leave out hours with rain at the Mt. Soledad disdrometer


% ---------------------------------------------------------------------
% ----------------------------- Statistics -----------------------------
% ---------------------------------------------------------------------

S.nBootstrap            = 2000;      % number of bootstrap samples
S.rngSeed               = 20261201;  % seed of the random number generator (recorded in the output)
S.confidence_pct        = 95;        % confidence level of every interval (%)
S.minScenesPerDay       = 4;         % fewest scenes a day needs to enter the within-day fits of Part 10


% ---------------------------------------------------------------------
% ------------------------------- Figures ------------------------------
% ---------------------------------------------------------------------

S.refLwp_gm2            = 70;        % reference liquid water path for the adjusted transmittance (g m-2)
S.refSza_deg            = 45;        % reference solar zenith angle for the adjusted transmittance (degrees)
S.lwpBinEdges_gm2       = [20 30 40 55 75 100 140 200 300];   % LWP bins for the median curves (g m-2)
S.minBinCount           = 8;         % fewest scenes for a binned median to be drawn
S.minCellCount          = 15;        % fewest scenes for a heat-map cell to be shown
S.nResponseBins         = 6;         % equal-count bins for the binned medians in the scatter plots


% ---------------------------------------------------------------------
% -------------------------------- Data --------------------------------
% ---------------------------------------------------------------------

S.rebuildCache          = false;     % true = read every netCDF file again
S.ndropQc               = "strict";  % NDROP quality control: "strict" (qc == 0) or "bad" (reject Bad bits only)
S.mfrsrQc               = "strict";  % the same for the MFRSR optical depth product

% the options handed to every bootstrap fit
bootOptions = {'NBootstrap', S.nBootstrap, 'Seed', S.rngSeed, 'Confidence_pct', S.confidence_pct};

%% Part 3. The data
% All measurements are from the EPCAPE year, 15 Feb 2023 to 14 Feb 2024.
%
% *At the Scripps Pier (ARM site M1), every minute:*
%
% * SW transmittance $T_{SW}$ = measured downwelling SW irradiance divided by
% the clear-sky estimate for the same minute (ARM RADFLUX; Long and Ackerman
% 2000). It is about 1 under a clear sky.
% * Liquid water path, from the microwave radiometer (ARM MWRRET v2).
% * Cloud base (ceilometer), cloud layers (KAZR-ARSCL radar product) and rain
% (laser disdrometer), for the scene filters.
% * Cloud optical depth, effective radius and sky cover from the MFRSR (ARM
% MFRSRCLDOD; Min and Harrison 1996), and the droplet number from ARM NDROP.
% * Surface temperature and humidity (ARM MET), which give the lifting
% condensation level (LCL) for the coupled / decoupled test. *These were
% downloaded for this script on 1 Dec 2026* (product |met_M1| in the Python
% project's |config.yaml|).
%
% *Aerosol at the Pier, every hour* (the data products of Dedrick et al. 2026,
% posted by Berta et al. 2025, doi:10.6075/J0WM1DSC):
%
% * CCN number at six supersaturations, 0.1 to 1.0 % (from 23 May 2023).
% * The class of the aerosol size distribution: Broad Accumulation, Bimodal or
% Broad Aitken.
% * Fitted modes of the size distribution: accumulation-mode number $N_{acc}$
% and Aitken-mode number $N_{ait}$. *The posted file holds mode fits for the
% Bimodal and Broad Aitken classes only; the Broad Accumulation class has none*
% (my count on the file, 1 Dec 2026). This is how the fits were made. Dedrick et
% al. (2026) count the two peaks of a Broad Accumulation distribution as one
% accumulation mode, because there is no clear gap between them (their
% supplement, Text S2), and their Table 2 gives that class no Aitken mode and no
% Hoppel minimum. Jeramy Dedrick's code keeps the fits of the other two classes
% only (the step it calls "Filter by bimodality"). So every result that uses
% $N_{acc}$ leaves out most Broad Accumulation aerosol, about a fifth of the
% cloud scenes. The CCN counter has no such gap.
% * Not every fit is used. In 15 % of the fits the number of a mode sits on 0,
% 500 or 8000 $\mathrm{cm^{-3}}$ (to within 0.01). I read these as bounds and a starting
% value of the fitting routine, not as fitted values (my inference; the read-me,
% the paper and its supplement give no bounds for the number), and leave those
% fits out. |hourly_pier_size_distribution.m| gives the counts and the sources
% for both points.
%
% *In cloud at Mt. Soledad:* droplet number, liquid water content and effective
% diameter from the FM-120 cloud probe, every 5 minutes.
%
% Everything is put on one 1-min grid and cached (|load_epcape_aci_inputs.m|).

% ----- folders -----

% this script's folder (run it with that folder as the current folder)
here = fileparts(which('aci_exploration_sw_transmittance.mlx'));
if isempty(here), here = pwd; end
epcapeDir = fileparts(here);

addpath(fullfile(here, 'functions'));
addpath(fullfile(epcapeDir, 'SW_trans_vs_CCN', 'functions'));       % 1-min grid, filters, window averages
addpath(fullfile(epcapeDir, 'SW_transmittance'));                   % SW transmittance, window_mean
addpath(fullfile(epcapeDir, 'Dedrick_2026_coupled_cases'));         % Mt. Soledad cloud condition
addpath(fullfile(epcapeDir, 'supersaturation', 'functions'));       % posted products, FM-120, new_figure

outFolder = fullfile(here, 'output');
if ~isfolder(outFolder), mkdir(outFolder); end

% the EPCAPE data of the Python project (edit if your copy lives elsewhere)
dataDir   = "/Users/andrewbuggee/Documents/VS_CODE/Python-Research/EPCAPE/data";
processed = fullfile(dataDir, "processed");
assert(isfolder(processed), 'Data folder not found: %s', processed);


% ----- files -----

paths.cacheFile   = fullfile(outFolder, 'aci_exploration_inputs.mat');
paths.baseCache   = fullfile(epcapeDir, 'SW_trans_vs_CCN', 'output', 'epcape_1min_inputs.mat');
paths.ndropCache  = fullfile(epcapeDir, 'SW_trans_vs_CCN', 'output', "ndrop_1min_" + S.ndropQc + ".mat");
paths.ndropFolder = fullfile(dataDir, "arm", "epcndropmfrsrM1.c1");
paths.mfrsr       = fullfile(processed, "cod_mfrsr_M1_20230215_20240214.nc");
paths.met         = fullfile(processed, "met_M1_20230215_20240214.nc");
paths.products    = fullfile(processed, "Aerosol Quantification Products");
paths.psdFits     = fullfile(paths.products, "bb2743661p_32_1_PSD_fits.txt");

% only read if the base cache of the SW_trans_vs_CCN scripts does not exist
paths.files.radflux      = fullfile(processed, "radflux_M1_20230215_20240214.nc");
paths.files.mwrret2      = fullfile(processed, "lwp_mwrret2_M1_20230215_20240214.nc");
paths.files.ceil         = fullfile(processed, "cbh_ceil_M1_20230215_20240214.nc");
paths.files.arscl        = fullfile(processed, "cloud_arscl_M1_20230215_20240214.nc");
paths.files.rain_pier    = fullfile(processed, "rain_ld_M1_20230215_20240214.nc");
paths.files.rain_soledad = fullfile(processed, "rain_ld_S2_20230215_20240214.nc");
paths.files.visibility   = [fullfile(processed, "msd_visibility_20230224-20230719.csv"), ...
                            fullfile(processed, "msd_visibility_20230719-20240214.csv")];
paths.files.fm120_folder = fullfile(processed, "FM120", "Daily Averaged FM-120 FIles");


% ----- load -----

% D: 1-min timetable at the Pier | H: hourly CCN | A: hourly size-distribution fits | fm: FM-120
[D, H, A, fm] = load_epcape_aci_inputs(paths, S);

% the column of the CCN spectrum nearest the chosen supersaturation
ccnSetpoints_pct = H.Properties.UserData.ccnSetpoints_pct;
[~, ccnColumn] = min(abs(ccnSetpoints_pct - S.ccnSetpoint_pct));

fprintf('\n1-min grid: %s to %s (UTC), %d minutes\n', string(D.time(1)), string(D.time(end)), height(D));
fprintf('CCN setpoint used: %.1f %% (column %d of the spectrum)\n', ccnSetpoints_pct(ccnColumn), ccnColumn);
fprintf('Bootstrap: %d samples, seed %d, %g %% intervals\n', S.nBootstrap, S.rngSeed, S.confidence_pct);

style = aci_plot_style();

%% Part 4. Finding the cloud scenes
% A minute counts as a cloud scene when it passes every filter that is switched on
% in the settings (|find_cloud_scenes.m|). The filters, in order, with their
% default values:
%
% * *daytime:* the sun is more than 10 degrees above the horizon;
% * *valid SW:* the irradiance passed quality control;
% * *LWP in range:* 20 to 300 $\mathrm{g\,m^{-2}}$;
% * *no rain* at the Pier within 15 minutes;
% * *single layer:* one radar cloud layer and no second ceilometer cloud base;
% * *liquid:* cloud top and base below 3 km. This is a proxy. There are too few
% soundings on disk to test the cloud-top temperature;
% * *persistent:* the ceilometer sees cloud overhead in at least 90 % of the
% surrounding 20 minutes;
% * *overcast:* the MFRSR sky cover is at least 0.9. The ceilometer looks straight
% up, but the pyranometer collects light from the whole sky, so gaps away from the
% zenith raise the transmittance without changing the zenith liquid water path.
% One-dimensional reasoning about transmittance needs overcast sky (Gristey et
% al. 2020, as summarized in the review, Sec. 8). This filter was added after a
% first look at the data (my choice), so Part 10 repeats the main test without
% it and with a stricter limit of 0.99. The aerosol coefficient is 0.21 without
% the filter, 0.18 with it and 0.18 with the stricter limit.
%
% The coupled / decoupled test is computed for every minute but is not used as a
% filter by default, so that the two can be compared in Part 10.

[pass, M, cascade] = find_cloud_scenes(D, S);

disp(cascade(:, {'filter', 'description', 'hours_left', 'removed_pct'}));

%% One row per cloud scene
% The passing minutes are averaged over consecutive 30-min windows
% (|build_scene_windows.m|). A window becomes a _cloud scene_, one data point of
% the analysis, when at least half of its minutes pass every filter. All averages
% use only the passing minutes, so the transmittance, the liquid water path, the
% droplet number and the aerosol of one scene describe the same minutes.

W = build_scene_windows(D, pass, M, H, A, S);

% the CCN at the chosen supersaturation, as its own column
W.ccn_sel_cm3 = W.ccn_cm3(:, ccnColumn);

nScenes = height(W);
count_days = @(rows) numel(unique(W.local_day(rows)));

fprintf('\nCloud scenes: %d windows of %d min (%.0f h) on %d days\n', nScenes, S.averageWindow_min, ...
    nScenes * S.averageWindow_min / 60, count_days(true(nScenes, 1)));
fprintf('  with Pier CCN at %.1f %%        : %4d scenes on %3d days\n', S.ccnSetpoint_pct, ...
    nnz(isfinite(W.ccn_sel_cm3)), count_days(isfinite(W.ccn_sel_cm3)));
fprintf('  with accumulation-mode number : %4d scenes on %3d days\n', nnz(isfinite(W.nacc_cm3)), count_days(isfinite(W.nacc_cm3)));
fprintf('  with NDROP droplet number     : %4d scenes on %3d days\n', nnz(isfinite(W.nd_cm3)), count_days(isfinite(W.nd_cm3)));
fprintf('  with MFRSR optical depth      : %4d scenes\n', nnz(isfinite(W.tau_mfrsr)));
fprintf('  with MFRSR effective radius   : %4d scenes\n', nnz(isfinite(W.re_um)));
fprintf('  coupled / decoupled / unknown : %d / %d / %d scenes\n', nnz(W.coupled), nnz(W.decoupled), ...
    nnz(~W.coupled & ~W.decoupled));
fprintf('  in a Dedrick low-cloud period : %d scenes\n', nnz(W.low_cloud_period));
fprintf('  size-distribution class       : %d Broad Accumulation, %d Bimodal, %d Broad Aitken, %d without a class\n', ...
    nnz(W.psd_class == 1), nnz(W.psd_class == 2), nnz(W.psd_class == 3), nnz(isnan(W.psd_class)));
fprintf('  T_SW above the cap of %.2f     : %d scenes\n', S.maxTswForLog, nnz(W.T_sw > S.maxTswForLog));

% save the scene table (the six CCN setpoints become six columns)
sceneCsv = fullfile(outFolder, sprintf('aci_cloud_scenes_%dmin.csv', S.averageWindow_min));
writetimetable(W, sceneCsv);
fprintf('Saved the scene table to %s\n', sceneCsv);

%%
% *Figure 1.* (a) The hours of data left after each filter. (b) When the cloud
% scenes occur.

fig1 = fullfile(outFolder, 'fig1_scene_inventory.png');
plot_scene_inventory(cascade, W, S, style, fig1);
show_saved_png(fig1);

%% Part 5. What the cloud scenes look like
% The first rows of the scene table, and the distribution of each variable.

disp(head(W(:, {'T_sw', 'lwp_gm2', 'sza_deg', 'n_pass', 'nd_cm3', 'tau_mfrsr', 're_um', 'ccn_sel_cm3', 'nacc_cm3', 'cbh_minus_lcl_m'}), 8));

%%
% *Figure 2.* Histograms of the scene variables. The dashed line is the median.

clear panels
panels(1).values = W.T_sw;             panels(1).label = 'SW transmittance T_{SW}';                 panels(1).log_scale = false;
panels(2).values = W.lwp_gm2;          panels(2).label = 'Liquid water path (g m^{-2})';            panels(2).log_scale = true;
panels(3).values = W.sza_deg;          panels(3).label = 'Solar zenith angle (deg)';                panels(3).log_scale = false;
panels(4).values = W.cbh_minus_lcl_m;  panels(4).label = 'Cloud base - LCL (m)';                    panels(4).log_scale = false;
panels(5).values = W.ccn_sel_cm3;      panels(5).label = sprintf('CCN at %.1f %% (cm^{-3})', S.ccnSetpoint_pct);   panels(5).log_scale = true;
panels(6).values = W.nacc_cm3;         panels(6).label = 'Accumulation-mode number (cm^{-3})';      panels(6).log_scale = true;
panels(7).values = W.nd_cm3;           panels(7).label = 'NDROP droplet number (cm^{-3})';          panels(7).log_scale = true;
panels(8).values = W.re_um;            panels(8).label = 'MFRSR effective radius (\mum)';           panels(8).log_scale = false;

fig2 = fullfile(outFolder, 'fig2_scene_distributions.png');
plot_scene_distributions(panels, style, fig2);
show_saved_png(fig2);

%% Raw rank correlations, and a check of what is independent
% Before any model: the Spearman rank correlation of the SW transmittance with
% every other variable, over the scenes that have both. No variable is held
% fixed here, so these numbers mix every effect together.

names_to_test = ["lwp_gm2" "tau_mfrsr" "re_um" "nd_cm3" "ccn_sel_cm3" "nacc_cm3" "nait_cm3"];
labels_to_test = ["liquid water path" "MFRSR optical depth" "MFRSR effective radius" "NDROP droplet number" ...
                  "CCN at " + S.ccnSetpoint_pct + " %" "accumulation-mode number" "Aitken-mode number"];

rank_corr = nan(numel(names_to_test), 1);
n_pairs   = zeros(numel(names_to_test), 1);
for vv = 1:numel(names_to_test)
    x = W.(names_to_test(vv));
    both = isfinite(x) & isfinite(W.T_sw);
    rank_corr(vv) = corr(W.T_sw(both), x(both), 'Type', 'Spearman');
    n_pairs(vv) = nnz(both);
end

disp(table(labels_to_test', round(rank_corr, 2), n_pairs, 'VariableNames', {'variable', 'rank_correlation_with_T_SW', 'n_scenes'}));

%%
% *Two checks of the statements in Part 1* (the numbers printed below).
%
% * _Is_ $\ln\tau^{*}$ _a good stand-in for the optical depth?_ If the
% transmittance optical depth behaves like an optical depth, $\ln\tau^{*}$
% should rise one-for-one with the logarithm of the MFRSR optical depth, an
% independent instrument at one wavelength.
% * _How much of the NDROP droplet number is the optical depth and the liquid
% water path?_ For an adiabatic cloud the exponents would be +3 and -2.5.

y = safe_log(W.tau_star);                    % the response used throughout: ln(1/T_SW - 1)
W.ln_tau_star = y;

fitTau = fit_linear_model_block_bootstrap(y, [safe_log(W.tau_mfrsr), W.mu0], W.local_day, ...
    'Names', ["ln tau_MFRSR" "mu0"], bootOptions{:});
[b, ci] = fit_coefficient(fitTau, "ln tau_MFRSR");
fprintf('ln(tau*) against ln(MFRSR optical depth) and mu0: slope %.2f [%.2f, %.2f], R^2 = %.2f, %d scenes\n', ...
    b, ci, fitTau.r2, fitTau.n);

fitBuiltIn = fit_linear_model_block_bootstrap(safe_log(W.nd_cm3), [safe_log(W.tau_mfrsr), safe_log(W.lwp_gm2)], ...
    W.local_day, 'Names', ["ln tau_MFRSR" "ln LWP"], bootOptions{:});
[bTau, ciTau] = fit_coefficient(fitBuiltIn, "ln tau_MFRSR");
[bLwp, ciLwp] = fit_coefficient(fitBuiltIn, "ln LWP");
fprintf('ln(NDROP N_d) against ln(MFRSR optical depth) and ln(LWP): exponents %+.2f [%+.2f, %+.2f] and %+.2f [%+.2f, %+.2f], R^2 = %.2f\n', ...
    bTau, ciTau, bLwp, ciLwp, fitBuiltIn.r2);

%% Part 6. How large a signal to expect
% The size of the Twomey effect can be worked out before looking for it, from the
% relation $dT/d\ln N_d = -T(1-T)/3$ (my derivation, Part 1) at the median
% transmittance of the scenes. It is compared with the scatter that the
% uncertainty of the liquid water path alone puts on a single scene: from the
% same relations, an error $\delta LWP$ changes the transmittance by
% $T(1-T)\,(5/6)\,\delta LWP/LWP$ (my derivation). The microwave-radiometer
% uncertainty is taken as 20 $\mathrm{g\,m^{-2}}$ (my choice). The notes of the 5 Oct 2026
% meeting use 20 to 30 $\mathrm{g\,m^{-2}}$ and say that the number is a recollection of
% Turner et al. (2007); I have not verified it.

lwpUncertainty_gm2 = 20;                     % assumed 1-sigma LWP uncertainty of one scene (g m-2); see the text

T_median   = median(W.T_sw);
lwp_median = median(W.lwp_gm2);

dT_dlnNd      = -T_median * (1 - T_median) / 3;              % Twomey effect, per unit ln(N_d), at fixed LWP
dT_doubling   = dT_dlnNd * log(2);                            % ... per doubling of N_d
dT_lwp_noise  = T_median * (1 - T_median) * (5/6) * lwpUncertainty_gm2 / lwp_median;

fprintf('Median scene: T_SW = %.2f, LWP = %.0f g m-2\n', T_median, lwp_median);
fprintf('Twomey effect at fixed LWP, if every added particle became a droplet (ACI_N = 1):\n');
fprintf('   dT_SW/dln(N_d) = %.3f, i.e. %.3f per doubling of the droplet number\n', dT_dlnNd, dT_doubling);
fprintf('   with ACI_N = 0.5 (Point Reyes average): %.3f per doubling of the aerosol\n', 0.5 * dT_doubling);
fprintf('Scatter of ONE scene from a %g g m-2 LWP error: %.3f in T_SW\n', lwpUncertainty_gm2, dT_lwp_noise);
fprintf('   -> the signal is %.1f times smaller than the single-scene scatter, so it can only be seen statistically.\n', ...
    dT_lwp_noise / abs(0.5 * dT_doubling));

%% Part 7. Step 1: does the droplet number follow the aerosol?
% This is the first link of the chain. The slope of $\ln N_d$ against
% $\ln(\mathrm{aerosol})$ is $ACI_N$, expected between 0 and 1 (Part 1). Two
% droplet numbers are available, and neither is ideal:
%
% * *NDROP at the Pier*, for the cloud scenes themselves. It is derived from the
% optical depth and the liquid water path (Part 1), so it is noisy, but the
% aerosol it is compared with here is an independent in situ measurement.
% * *FM-120 at Mt. Soledad*, a direct count of droplets inside the cloud, by day
% and by night. It is independent of every radiation measurement, but it samples
% one fixed height, about 250 m above the sea, wherever that falls inside the
% cloud, in hours that are mostly not the daytime scenes at the Pier.
%
% The aerosol is measured at the Pier in both cases: the CCN number at the
% chosen supersaturation and the accumulation-mode number $N_{acc}$.

% ----- NDROP droplet number of the cloud scenes at the Pier -----

fitNdrop_ccn  = fit_linear_model_block_bootstrap(safe_log(W.nd_cm3), safe_log(W.ccn_sel_cm3), W.local_day, ...
    'Names', "ln aerosol", bootOptions{:});
fitNdrop_nacc = fit_linear_model_block_bootstrap(safe_log(W.nd_cm3), safe_log(W.nacc_cm3), W.local_day, ...
    'Names', "ln aerosol", bootOptions{:});


% ----- FM-120 at Mt. Soledad: hourly in-cloud means, paired with the hour's Pier aerosol -----

C = hourly_fm120_in_cloud(fm, H.time, D, 'CloudLwc_gm3', S.fmCloudLwc_gm3, 'MinIntervals', S.fmMinIntervals);

C.ccn_sel_cm3 = H.ccn_cm3(:, ccnColumn);                            % H, A and C share one hourly grid
C.nacc_cm3    = A.nacc_cm3;
C.local_day   = dateshift(C.time + hours(S.utcOffset_h), 'start', 'day');

fmRows = isfinite(C.nd_cm3);                                        % hours with Mt. Soledad in cloud
if S.fmExcludeRain
    fmRows = fmRows & ~C.rain;                                      % ... and no rain there
end

fitFm_ccn  = fit_linear_model_block_bootstrap(safe_log(C.nd_cm3), safe_log(C.ccn_sel_cm3), C.local_day, ...
    'Names', "ln aerosol", 'Rows', fmRows, bootOptions{:});
fitFm_nacc = fit_linear_model_block_bootstrap(safe_log(C.nd_cm3), safe_log(C.nacc_cm3), C.local_day, ...
    'Names', "ln aerosol", 'Rows', fmRows, bootOptions{:});

fprintf('FM-120: %d in-cloud hours at Mt. Soledad (%d after removing hours with rain)\n', nnz(isfinite(C.nd_cm3)), nnz(fmRows));
fprintf('Median droplet number: NDROP %.0f cm-3 (Pier scenes), FM-120 %.0f cm-3 (Mt. Soledad)\n', ...
    median(W.nd_cm3, 'omitnan'), median(C.nd_cm3(fmRows)));


% ----- the four slopes -----

activationFits   = {fitNdrop_ccn, fitNdrop_nacc, fitFm_ccn, fitFm_nacc};
activationLabels = ["NDROP N_d vs CCN"; "NDROP N_d vs N_acc"; "FM-120 N_d vs CCN"; "FM-120 N_d vs N_acc"];

activation = table();
for ff = 1:numel(activationFits)
    [slope, ci] = fit_coefficient(activationFits{ff}, "ln aerosol");
    activation = [activation; table(activationLabels(ff), slope, ci(1), ci(2), activationFits{ff}.n, activationFits{ff}.n_blocks, ...
        'VariableNames', {'relationship', 'ACI_N', 'ci_low', 'ci_high', 'n', 'n_days'})]; %#ok<AGROW>
end
disp(activation);

%%
% *Figure 3.* Droplet number against aerosol, on logarithmic axes. The dashed line
% has slope 1 (every added particle becomes a droplet), the upper limit.

ccnLabel = sprintf('CCN at %.1f %% supersaturation (cm^{-3})', S.ccnSetpoint_pct);

clear panels
panels(1).x = W.ccn_sel_cm3;  panels(1).y = W.nd_cm3;  panels(1).fit = fitNdrop_ccn;
panels(1).x_label = ccnLabel;  panels(1).y_label = 'NDROP droplet number (cm^{-3})';
panels(1).title = '(a) NDROP at the Pier vs CCN';  panels(1).unit_name = 'scenes';

panels(2).x = W.nacc_cm3;  panels(2).y = W.nd_cm3;  panels(2).fit = fitNdrop_nacc;
panels(2).x_label = 'Accumulation-mode number N_{acc} (cm^{-3})';  panels(2).y_label = 'NDROP droplet number (cm^{-3})';
panels(2).title = '(b) NDROP at the Pier vs N_{acc}';  panels(2).unit_name = 'scenes';

panels(3).x = C.ccn_sel_cm3;  panels(3).y = C.nd_cm3;  panels(3).fit = fitFm_ccn;
panels(3).x_label = ccnLabel;  panels(3).y_label = 'FM-120 droplet number (cm^{-3})';
panels(3).title = '(c) FM-120 at Mt. Soledad vs CCN';  panels(3).unit_name = 'hours';

panels(4).x = C.nacc_cm3;  panels(4).y = C.nd_cm3;  panels(4).fit = fitFm_nacc;
panels(4).x_label = 'Accumulation-mode number N_{acc} (cm^{-3})';  panels(4).y_label = 'FM-120 droplet number (cm^{-3})';
panels(4).title = '(d) FM-120 at Mt. Soledad vs N_{acc}';  panels(4).unit_name = 'hours';

[panels.reference_slope] = deal(1);

opt = struct('n_bins', S.nResponseBins, 'n_cols', 2, ...
    'reference_label', 'slope 1: every added particle becomes a droplet');

fig3 = fullfile(outFolder, 'fig3_droplet_number_vs_aerosol.png');
plot_loglog_relation(panels, opt, style, fig3);
show_saved_png(fig3);

%% Part 8. Step 2: SW transmittance of the scenes, grouped by aerosol and by droplet number
% This is the main test. The scenes are split into equal-count groups (thirds) of
%
% * the *CCN* number at the chosen supersaturation,
% * the *accumulation-mode aerosol number* $N_{acc}$, which covers the whole year
% (the CCN counter started on 23 May 2023) but exists for Bimodal and Broad
% Aitken size distributions only (Part 3), and
% * the *NDROP droplet number*, as requested, with the warning from Part 1 that
% this one is not independent of the transmittance.
%
% For each of the three, the model of Part 1 is fitted with that variable as the
% "aerosol",
%
% $$\ln\tau^{*} = b_0 + b_{LWP}\,\ln LWP + b_{a}\,\ln(\mathrm{aerosol}) + b_{\mu}\,\mu_0 + \mathrm{residual}$$
%
% and the fitted dependence on liquid water path and sun angle is used to move
% every scene to the same reference conditions (|adjust_for_covariates.m|), so
% that the groups can be compared as if all scenes had the same liquid water path
% and the same sun.

y = W.ln_tau_star;                                   % response: ln(1/T_SW - 1)

% the three variables the scenes are grouped by
clear measure
measure(1).values = W.ccn_sel_cm3;
measure(1).name   = sprintf('CCN at %.1f %%', S.ccnSetpoint_pct);
measure(1).units  = 'cm^{-3}';

measure(2).values = W.nacc_cm3;
measure(2).name   = 'accumulation-mode number';
measure(2).units  = 'cm^{-3}';

measure(3).values = W.nd_cm3;
measure(3).name   = 'NDROP droplet number';
measure(3).units  = 'cm^{-3}';

% reference conditions for the adjusted transmittance, in the units of the
% predictors [ln LWP, ln aerosol, mu0]; NaN = not adjusted (the aerosol is kept)
referencePoint = [log(S.refLwp_gm2), NaN, cosd(S.refSza_deg)];
aerosolColumn  = 2;                                  % the column of X that holds ln(aerosol)

for mm = 1:numel(measure)

    % ----- fit the model -----
    X = [safe_log(W.lwp_gm2), safe_log(measure(mm).values), W.mu0];

    measure(mm).fit = fit_linear_model_block_bootstrap(y, X, W.local_day, ...
        'Names', ["ln LWP" "ln aerosol" "mu0"], bootOptions{:});

    % ----- move every scene to the reference LWP and sun angle -----
    [measure(mm).y_adjusted, measure(mm).line] = adjust_for_covariates(measure(mm).fit, y, X, aerosolColumn, referencePoint);

    % back from ln(tau*) to transmittance: T = 1 / (1 + tau*)
    measure(mm).T_adjusted = 1 ./ (1 + exp(measure(mm).y_adjusted));

    % ----- equal-count groups, and the mean adjusted transmittance of each -----
    [measure(mm).group, measure(mm).edges] = quantile_groups(measure(mm).values, S.nGroups, measure(mm).fit.used);

    measure(mm).stats = summarize_groups(measure(mm).T_adjusted, measure(mm).group, W.local_day, S.nGroups, bootOptions{:});

end

%%
% *The fitted coefficients.* |b_LWP| should be near 5/6 = 0.83. |b_aerosol| is
% the quantity of interest: 0 means no effect, 1/3 is the largest value the
% Twomey effect allows. |detectable| is the smallest |b_aerosol| that this data
% set could have distinguished from zero, taken as 1.96 bootstrap standard
% errors (my definition): the detection limit that a null result would need.

coefficients = table();
for mm = 1:numel(measure)

    thisFit = measure(mm).fit;
    [bLwp, ciLwp]        = fit_coefficient(thisFit, "ln LWP");
    [bAer, ciAer, seAer] = fit_coefficient(thisFit, "ln aerosol");
    bSun                 = fit_coefficient(thisFit, "mu0");

    coefficients = [coefficients; table(string(measure(mm).name), thisFit.n, thisFit.n_blocks, round(thisFit.r2, 2), ...
        string(sprintf('%.2f [%.2f, %.2f]', bLwp, ciLwp)), string(sprintf('%+.2f [%+.2f, %+.2f]', bAer, ciAer)), ...
        round(bSun, 2), round(1.96 * seAer, 2), ...
        'VariableNames', {'aerosol', 'n', 'n_days', 'R2', 'b_LWP', 'b_aerosol', 'b_mu0', 'detectable'})]; %#ok<AGROW>

end
disp(coefficients);

%%
% *Figure 4.* The grouped transmittance. Left: $T_{SW}$ against liquid water
% path, one color per third (light = lowest, dark = highest); the connected
% markers are medians in bins of liquid water path. Right: the mean transmittance
% of each third after adjustment to the same liquid water path and sun angle,
% with its 95 % interval.

fig4 = fullfile(outFolder, 'fig4_transmittance_by_group.png');
plot_transmittance_by_group(W, measure, S, style, fig4);
show_saved_png(fig4);

%%
% *Figure 5.* The same adjusted transmittance against the grouping variable
% itself. The orange line is the fit. The grey lines show what "no effect" and
% "the largest possible Twomey effect" would look like through the same point.

clear panels
panelLetters = 'abc';
capitalize   = @(name) [upper(name(1)), name(2:end)];        % 'accumulation ...' -> 'Accumulation ...'
for mm = 1:numel(measure)

    [bAer, ciAer] = fit_coefficient(measure(mm).fit, "ln aerosol");

    panels(mm).x          = measure(mm).values;
    panels(mm).y_adjusted = measure(mm).y_adjusted;
    panels(mm).line       = measure(mm).line;
    panels(mm).y_back     = @(y_model) 1 ./ (1 + exp(y_model));     % ln(tau*) -> T_SW
    panels(mm).x_label    = sprintf('%s (%s)', capitalize(measure(mm).name), measure(mm).units);
    panels(mm).y_label    = sprintf('T_{SW} at LWP = %g g m^{-2}, SZA = %g%s', S.refLwp_gm2, S.refSza_deg, char(176));
    panels(mm).title      = sprintf('(%s) %s', panelLetters(mm), capitalize(measure(mm).name));
    panels(mm).note       = sprintf('b_{aerosol} = %+.2f  [%+.2f, %+.2f]\n%d scenes on %d days', ...
                                    bAer, ciAer, measure(mm).fit.n, measure(mm).fit.n_blocks);
    panels(mm).reference_slopes = [0, 1/3];
    panels(mm).y_limits   = [0.1 0.8];

end

opt = struct('n_bins', S.nResponseBins, 'n_cols', 3, 'y_log', false);
opt.reference_labels = {'no effect (b = 0)', 'largest Twomey effect (b = 1/3)'};

fig5 = fullfile(outFolder, 'fig5_adjusted_transmittance.png');
plot_adjusted_response(panels, opt, style, fig5);
show_saved_png(fig5);

%% CCN and droplet number together
% The scenes that have both a CCN and an NDROP value are split into thirds of
% each, giving a 3 x 3 grid. The model now holds both variables,
% $\ln\tau^{*} = b_0 + b_{LWP}\ln LWP + b_{\mu}\mu_0 + b_{CCN}\ln CCN + b_{N_d}\ln N_d$,
% and the transmittance is again adjusted to the reference liquid water path and
% sun angle. If the aerosol acted only through the droplet number, and the
% droplet number were measured perfectly, the cells would change from left to
% right and not from bottom to top.

X = [safe_log(W.lwp_gm2), W.mu0, safe_log(W.ccn_sel_cm3), safe_log(W.nd_cm3)];
fitBoth = fit_linear_model_block_bootstrap(y, X, W.local_day, 'Names', ["ln LWP" "mu0" "ln CCN" "ln Nd"], bootOptions{:});

y_adjusted_both = adjust_for_covariates(fitBoth, y, X, [3 4], [log(S.refLwp_gm2), cosd(S.refSza_deg), NaN, NaN]);
T_adjusted_both = 1 ./ (1 + exp(y_adjusted_both));

rowVar = struct('name', measure(1).name, 'units', 'cm^{-3}');
colVar = struct('name', measure(3).name, 'units', 'cm^{-3}');
[rowVar.group, rowVar.edges] = quantile_groups(W.ccn_sel_cm3, S.nGroups, fitBoth.used);
[colVar.group, colVar.edges] = quantile_groups(W.nd_cm3,      S.nGroups, fitBoth.used);

[bCcn, ciCcn] = fit_coefficient(fitBoth, "ln CCN");
[bNd,  ciNd]  = fit_coefficient(fitBoth, "ln Nd");
fprintf('Both in the model (%d scenes on %d days): b_CCN = %+.2f [%+.2f, %+.2f], b_Nd = %+.2f [%+.2f, %+.2f]\n', ...
    fitBoth.n, fitBoth.n_blocks, bCcn, ciCcn, bNd, ciNd);

%%
% *Figure 6.* Mean adjusted transmittance in each cell of the CCN by droplet-number grid.

fig6 = fullfile(outFolder, 'fig6_ccn_by_droplet_number.png');
cells = plot_group_heatmap(T_adjusted_both, rowVar, colVar, S.minCellCount, style, fig6);
show_saved_png(fig6);

%% In transmittance units, and two checks on the result
% *The size of the fitted response.* The coefficient |b_aerosol| is turned into a
% change of transmittance for a doubling of the aerosol, at the reference liquid
% water path and sun angle and at the median aerosol of the scenes.
%
% *Are the scenes independent?* The lag-1 autocorrelation of the residuals of
% consecutive scenes within a day. A value near 0 would mean independent scenes;
% a value near 1 means that the scenes of one day carry little more information
% than one scene, which is why the intervals come from resampling days.
%
% *Could aerosol extinction itself explain it (my estimate)?* The clear-sky
% irradiance used to normalize the transmittance does not know how much aerosol
% was present on a cloudy day, so extra aerosol below the cloud dims the surface
% directly. Two rough numbers put a scale on this: the extra aerosol optical
% depth that would produce the fitted response if the aerosol only scattered
% (from the two-stream relation, with an assumed aerosol asymmetry parameter of
% 0.7), and the extra absorption optical depth that would produce it if the
% aerosol absorbed (from $\Delta\ln T = -1.66\,\tau_{abs}$, where 1.66 is the usual
% diffusivity factor for diffuse light, quoted from memory). Both are my own
% back-of-envelope estimates, not radiative transfer calculations. The second
% one is for aerosol below the cloud; absorbing aerosol inside the cloud would
% need less, because multiple scattering lengthens the path of the light there
% (my inference, not estimated here).

aerosolAsymmetry  = 0.7;        % assumed asymmetry parameter of the aerosol (no site value at hand)
diffusivityFactor = 1.66;       % mean slant-path factor of diffuse light (from memory)

for mm = 1:2                    % the two in situ aerosol measures

    fitLine = measure(mm).line;                     % the fitted line at the reference LWP and sun angle
    [bAer, ciAer] = fit_coefficient(measure(mm).fit, "ln aerosol");

    % transmittance on the fitted line at the median aerosol, and at twice that
    T_at    = @(slope) 1 ./ (1 + exp(fitLine.y_center + slope * log(2)));
    T_start = 1 / (1 + exp(fitLine.y_center));
    dT      = T_at(bAer) - T_start;
    dT_ci   = sort(T_at(ciAer) - T_start);

    % extra optical depths that would mimic the response (see the text)
    tau_star_start = exp(fitLine.y_center);
    d_tau_star     = tau_star_start * (2 ^ bAer - 1);
    d_aod_scatter  = 2 * d_tau_star / (1 - aerosolAsymmetry);
    d_aod_absorb   = -log(T_at(bAer) / T_start) / diffusivityFactor;

    fprintf('%s: doubling it changes T_SW by %+.3f [%+.3f, %+.3f] (from %.3f), i.e. %+.0f %%\n', ...
        measure(mm).name, dT, dT_ci, T_start, 100 * dT / T_start);
    fprintf('    implied ACI_N = 3 b = %.2f [%.2f, %.2f]\n', 3 * bAer, 3 * ciAer);
    fprintf('    to mimic it: +%.1f aerosol optical depth if only scattering, or +%.2f absorption optical depth\n', ...
        d_aod_scatter, d_aod_absorb);

end

% lag-1 autocorrelation of the residuals of the CCN model, within days
residual = measure(1).fit.residual;
follows  = [false; diff(W.time) == minutes(S.averageWindow_min) & W.local_day(2:end) == W.local_day(1:end - 1)];
pairRows = find(follows & isfinite(residual) & [false; isfinite(residual(1:end - 1))]);
lag1 = corr(residual(pairRows), residual(pairRows - 1));
fprintf('Lag-1 autocorrelation of the residuals within a day: %.2f (%d pairs of consecutive scenes)\n', lag1, numel(pairRows));

%% Part 9. Step 3: does the droplet size respond?
% More droplets sharing the same water must be smaller. Two droplet sizes are
% available, and only the second is independent evidence.
%
% * *MFRSR effective radius at the Pier.* For an adiabatic cloud
% $r_e \propto LWP^{1/6}\,N_d^{-1/3}$ (my derivation, combining
% $LWP = \frac{5}{9}\rho_w\tau r_e$ and $\tau \propto N_d^{1/3}LWP^{5/6}$ from Sec. 7.7 of
% the review), so in a fit of $\ln r_e$ on $\ln LWP$ and $\ln(\mathrm{aerosol})$
% the aerosol coefficient should lie between -1/3 and 0. *But this effective
% radius is computed from the optical depth and the liquid water path (Part 1).
% At a fixed liquid water path it is the transmittance result of Part 8 in other
% units, not a second piece of evidence.*
% * *FM-120 effective diameter at Mt. Soledad*, measured directly on the
% droplets. At a fixed liquid water content $L$, the droplet diameter scales as
% $(L/N_d)^{1/3}$ (my derivation, from $L = \frac{4}{3}\pi\rho_w N_d r^3$, Eq. 7.16
% of the review; it assumes that the shape of the droplet spectrum does not
% change). In a fit of $\ln D_e$ on $\ln L$ and $\ln(\mathrm{aerosol})$ the
% coefficient of the aerosol should lie between -1/3 and 0. The coefficient of
% $\ln L$ would be +1/3 only if the droplet number did not change with the liquid
% water content; it comes out smaller when hours with more liquid water also
% have more droplets.

sizeNames = ["ln water" "ln aerosol"];               % predictors: ln(LWP or LWC), ln(aerosol)

% ----- MFRSR effective radius of the Pier scenes -----
X_re_ccn  = [safe_log(W.lwp_gm2), safe_log(W.ccn_sel_cm3)];
X_re_nacc = [safe_log(W.lwp_gm2), safe_log(W.nacc_cm3)];

fitRe_ccn  = fit_linear_model_block_bootstrap(safe_log(W.re_um), X_re_ccn,  W.local_day, 'Names', sizeNames, bootOptions{:});
fitRe_nacc = fit_linear_model_block_bootstrap(safe_log(W.re_um), X_re_nacc, W.local_day, 'Names', sizeNames, bootOptions{:});

% ----- FM-120 effective diameter at Mt. Soledad -----
X_de_ccn  = [safe_log(C.lwc_gm3), safe_log(C.ccn_sel_cm3)];
X_de_nacc = [safe_log(C.lwc_gm3), safe_log(C.nacc_cm3)];

fitDe_ccn  = fit_linear_model_block_bootstrap(safe_log(C.ed_um), X_de_ccn,  C.local_day, 'Names', sizeNames, 'Rows', fmRows, bootOptions{:});
fitDe_nacc = fit_linear_model_block_bootstrap(safe_log(C.ed_um), X_de_nacc, C.local_day, 'Names', sizeNames, 'Rows', fmRows, bootOptions{:});

% ----- the coefficients -----
sizeFits   = {fitRe_ccn, fitRe_nacc, fitDe_ccn, fitDe_nacc};
sizeLabels = ["MFRSR r_e vs CCN, fixed LWP"; "MFRSR r_e vs N_acc, fixed LWP"; ...
              "FM-120 D_e vs CCN, fixed LWC"; "FM-120 D_e vs N_acc, fixed LWC"];

sizeTable = table();
for ff = 1:numel(sizeFits)
    [bWater, ciWater] = fit_coefficient(sizeFits{ff}, "ln water");
    [bAer, ciAer]     = fit_coefficient(sizeFits{ff}, "ln aerosol");
    sizeTable = [sizeTable; table(sizeLabels(ff), sizeFits{ff}.n, sizeFits{ff}.n_blocks, ...
        string(sprintf('%+.2f [%+.2f, %+.2f]', bWater, ciWater)), string(sprintf('%+.2f [%+.2f, %+.2f]', bAer, ciAer)), ...
        'VariableNames', {'relationship', 'n', 'n_days', 'b_water', 'b_aerosol'})]; %#ok<AGROW>
end
disp(sizeTable);

%%
% *Figure 7.* Droplet size against aerosol, after adjustment to a common liquid
% water path (top row, MFRSR at the Pier) or liquid water content (bottom row,
% FM-120 at Mt. Soledad). The grey lines show "no effect" and the steepest
% decrease the Twomey effect allows.

sizeY       = {safe_log(W.re_um), safe_log(W.re_um), safe_log(C.ed_um), safe_log(C.ed_um)};
sizeX       = {X_re_ccn, X_re_nacc, X_de_ccn, X_de_nacc};
sizeAerosol = {W.ccn_sel_cm3, W.nacc_cm3, C.ccn_sel_cm3, C.nacc_cm3};
sizeRef     = {[log(S.refLwp_gm2), NaN], [log(S.refLwp_gm2), NaN], [NaN NaN], [NaN NaN]};   % NaN = the median
sizeXLabel  = {ccnLabel, 'Accumulation-mode number N_{acc} (cm^{-3})', ccnLabel, 'Accumulation-mode number N_{acc} (cm^{-3})'};
sizeYLabel  = {sprintf('MFRSR r_e at LWP = %g g m^{-2} (\\mum)', S.refLwp_gm2), sprintf('MFRSR r_e at LWP = %g g m^{-2} (\\mum)', S.refLwp_gm2), ...
               'FM-120 D_e at the median LWC (\mum)', 'FM-120 D_e at the median LWC (\mum)'};
sizeTitle   = {'(a) Pier, MFRSR r_e vs CCN  [not independent]', '(b) Pier, MFRSR r_e vs N_{acc}  [not independent]', ...
               '(c) Mt. Soledad, FM-120 D_e vs CCN', '(d) Mt. Soledad, FM-120 D_e vs N_{acc}'};

clear panels
for ff = 1:numel(sizeFits)

    [y_adjusted, fitLine] = adjust_for_covariates(sizeFits{ff}, sizeY{ff}, sizeX{ff}, 2, sizeRef{ff});
    [bAer, ciAer] = fit_coefficient(sizeFits{ff}, "ln aerosol");

    panels(ff).x          = sizeAerosol{ff};
    panels(ff).y_adjusted = y_adjusted;
    panels(ff).line       = fitLine;
    panels(ff).y_back     = @exp;                                  % ln(size) -> size
    panels(ff).x_label    = sizeXLabel{ff};
    panels(ff).y_label    = sizeYLabel{ff};
    panels(ff).title      = sizeTitle{ff};
    panels(ff).note       = sprintf('b_{aerosol} = %+.2f  [%+.2f, %+.2f]\n%d samples on %d days', ...
                                    bAer, ciAer, sizeFits{ff}.n, sizeFits{ff}.n_blocks);
    panels(ff).reference_slopes = [0, -1/3];
    panels(ff).y_limits   = [];

end

opt = struct('n_bins', S.nResponseBins, 'n_cols', 2, 'y_log', true);
opt.reference_labels = {'no effect (b = 0)', 'largest Twomey effect (b = -1/3)'};

fig7 = fullfile(outFolder, 'fig7_droplet_size_vs_aerosol.png');
plot_adjusted_response(panels, opt, style, fig7);
show_saved_png(fig7);

%% Part 10. Step 4: does the result hold in subsets? (the questions of Section 12.3)
% Section 12.3 of the review asks whether the response differs between aerosol
% regimes and between coupled and decoupled cloud (Candidate A), and whether an
% aerosol signal is detectable in the surface SW transmission at all (Candidate
% D). The model of Part 8 is refitted here to subsets of the scenes and with
% other aerosol measures. Each line of Figure 8 is the aerosol coefficient
% $b_a$ of one fit.
%
% * *Aerosol measure.* All six CCN supersaturations, the accumulation mode, and
% the *Aitken mode as a negative control*: Aitken-mode particles are mostly too
% small to activate at these low supersaturations (my inference from the
% retrieved supersaturations of about 0.1 %, the review, Sec. 12.1), so a real
% cloud effect should show little or no dependence on them, while a spurious
% dependence on "more particles of any kind" would show up here too.
% * *Coupling.* The aerosol is measured at the surface. If it changes the cloud,
% the effect should be clearer when the cloud is coupled to the surface air
% (cloud base within 150 m of the LCL) than when it is decoupled (my inference).
% * *Aerosol size-distribution class* of Dedrick et al. (2026). The review's
% prediction (its own inference, Sec. 12.3) is a weaker response in the polluted
% broad-mode classes than in the bimodal class. The classes are compared with
% the CCN number, which exists for all three, and with $N_{acc}$ for the two
% classes that have mode fits (Part 3).
% * *Within days and between days (my choice of test).* A difference between a
% polluted day and a clean day can come from the weather that brought the
% polluted air. Two fits separate the two sources of contrast
% (|split_within_between.m|): one uses only the day means, so only differences
% _between_ days; the other subtracts each day's mean from every variable, so
% only changes _within_ a day, which removes everything that stays the same
% during a day, measured or not. If the aerosol itself changes the cloud, the
% two should agree. The within-day fit cannot remove a daily cycle shared by
% the aerosol and the cloud.
% * *Morning and afternoon (my choice of test).* The liquid water path and the
% aerosol both change through the day, and $\mu_0$ is the same before and after
% noon, so a daily cycle could pass for an aerosol effect. The model is fitted
% to the morning and the afternoon scenes separately, and once more with a term
% for the time of day (hours from local noon).
% * *Season, sun angle, and the definition of a scene* (stricter filters, and the
% overcast filter switched off), to see whether one part of the data or one
% analysis choice carries the result.
% * *Other model forms:* a curved sun-angle term, 60-min scenes, the droplet
% number added to the model, and the liquid water path NOT held fixed.
%
% *Caution.* The figure holds about 45 fits of overlapping subsets. A few
% intervals will exclude zero, or include it, by chance. The useful reading is
% whether the sign and size are consistent, not how many lines are "significant".

% the standard model of Part 8, fitted to a subset of the scenes with any aerosol measure
standard_model = @(aerosol_cm3, subset) fit_linear_model_block_bootstrap( ...
    y, [safe_log(W.lwp_gm2), safe_log(aerosol_cm3), W.mu0], W.local_day, ...
    'Names', ["ln LWP" "ln aerosol" "mu0"], 'Rows', subset, bootOptions{:});

allScenes = true(nScenes, 1);
ccn  = W.ccn_sel_cm3;
nacc = W.nacc_cm3;

rows = table();


% ----- which aerosol measure -----
section = "Aerosol measure (all scenes)";
for jj = 1:numel(ccnSetpoints_pct)
    rows = add_summary_row(rows, section, sprintf('CCN at %.1f %%', ccnSetpoints_pct(jj)), ...
        standard_model(W.ccn_cm3(:, jj), allScenes), "ln aerosol");
end
rows = add_summary_row(rows, section, "Accumulation-mode number", standard_model(nacc, allScenes), "ln aerosol");
rows = add_summary_row(rows, section, "Aitken-mode number (control)", standard_model(W.nait_cm3, allScenes), "ln aerosol");


% ----- coupled or decoupled from the surface air -----
section = "Coupling to the surface air";
rows = add_summary_row(rows, section, "CCN, coupled",     standard_model(ccn,  W.coupled),   "ln aerosol");
rows = add_summary_row(rows, section, "CCN, decoupled",   standard_model(ccn,  W.decoupled), "ln aerosol");
rows = add_summary_row(rows, section, "N_{acc}, coupled",   standard_model(nacc, W.coupled),   "ln aerosol");
rows = add_summary_row(rows, section, "N_{acc}, decoupled", standard_model(nacc, W.decoupled), "ln aerosol");
rows = add_summary_row(rows, section, "CCN, Dedrick low-cloud periods", standard_model(ccn, W.low_cloud_period), "ln aerosol");


% ----- aerosol size-distribution class (Dedrick et al. 2026) -----
classNames = ["Broad Accumulation" "Bimodal" "Broad Aitken"];       % classes 1, 2, 3 of the posted file

section = "Size-distribution class (CCN)";
for cc = 1:numel(classNames)
    rows = add_summary_row(rows, section, classNames(cc), standard_model(ccn, W.psd_class == cc), "ln aerosol");
end

section = "Size-distribution class (N_{acc})";
for cc = 2:numel(classNames)                                         % no mode fits for class 1 (Part 3)
    rows = add_summary_row(rows, section, classNames(cc), standard_model(nacc, W.psd_class == cc), "ln aerosol");
end


% ----- within days and between days -----
section = "Within days and between days";
dayMeasure = {ccn, nacc, W.nait_cm3};
dayLabel   = ["CCN" "N_{acc}" "Aitken (control)"];
modelNames = ["ln LWP" "ln aerosol" "mu0"];

fitsBetween = cell(size(dayMeasure));                % kept for the verdict table of Part 11
fitsWithin  = cell(size(dayMeasure));

for mm = 1:numel(dayMeasure)

    % the response and the three predictors side by side, so that the same
    % scenes are used for all four: [ln tau*, ln LWP, ln aerosol, mu0]
    Z = [y, safe_log(W.lwp_gm2), safe_log(dayMeasure{mm}), W.mu0];
    complete = all(isfinite(Z), 2);

    [Zwithin, Zday, dayList] = split_within_between(Z, W.local_day, complete, S.minScenesPerDay);

    % between days: one point per day (its mean), so a block is one day
    fitsBetween{mm} = fit_linear_model_block_bootstrap(Zday(:, 1), Zday(:, 2:4), dayList, 'Names', modelNames, bootOptions{:});

    % within days: departures from the day mean, resampled by day as before
    fitsWithin{mm} = fit_linear_model_block_bootstrap(Zwithin(:, 1), Zwithin(:, 2:4), W.local_day, 'Names', modelNames, bootOptions{:});

    rows = add_summary_row(rows, section, dayLabel(mm) + ", between days (day means)", fitsBetween{mm}, "ln aerosol");
    rows = add_summary_row(rows, section, dayLabel(mm) + ", within days", fitsWithin{mm}, "ln aerosol");

end


% ----- morning and afternoon -----
section = "Morning and afternoon";

% hours after local noon (PST) at the middle of each scene window; negative = morning
sceneMiddleLocal = W.time + hours(S.utcOffset_h) + minutes(S.averageWindow_min / 2);
hoursFromNoon    = hours(timeofday(sceneMiddleLocal)) - 12;

rows = add_summary_row(rows, section, "CCN, morning",       standard_model(ccn,  hoursFromNoon <  0), "ln aerosol");
rows = add_summary_row(rows, section, "CCN, afternoon",     standard_model(ccn,  hoursFromNoon >= 0), "ln aerosol");
rows = add_summary_row(rows, section, "N_{acc}, morning",   standard_model(nacc, hoursFromNoon <  0), "ln aerosol");
rows = add_summary_row(rows, section, "N_{acc}, afternoon", standard_model(nacc, hoursFromNoon >= 0), "ln aerosol");


% ----- season -----
section = "Season (CCN)";
monthOfScene = month(W.local_day);
rows = add_summary_row(rows, section, "April - June (CCN from 23 May)", standard_model(ccn, ismember(monthOfScene, 4:6)), "ln aerosol");
rows = add_summary_row(rows, section, "July - September",  standard_model(ccn, ismember(monthOfScene, 7:9)), "ln aerosol");
rows = add_summary_row(rows, section, "October - March",   standard_model(ccn, ismember(monthOfScene, [10:12, 1:3])), "ln aerosol");


% ----- sun angle and the definition of a scene -----
section = "Sun angle and scene definition (CCN)";
rows = add_summary_row(rows, section, "Sun high (SZA < 45 deg)",     standard_model(ccn, W.sza_deg <  45), "ln aerosol");
rows = add_summary_row(rows, section, "Sun low (SZA >= 45 deg)",     standard_model(ccn, W.sza_deg >= 45), "ln aerosol");
rows = add_summary_row(rows, section, "Sky cover >= 0.99",            standard_model(ccn, W.sky_cover >= 0.99), "ln aerosol");
rows = add_summary_row(rows, section, "LWP >= 40 g m^{-2}",           standard_model(ccn, W.lwp_gm2 >= 40), "ln aerosol");
rows = add_summary_row(rows, section, "Scenes with an NDROP value",   standard_model(ccn, isfinite(W.nd_cm3)), "ln aerosol");
rows = add_summary_row(rows, section, "Scenes without an NDROP value", standard_model(ccn, ~isfinite(W.nd_cm3)), "ln aerosol");

% the scenes found WITHOUT the overcast filter (see Part 4: the filter was added after a first look at the data)
Sopen = S;
Sopen.applyOvercast = false;
[passOpen, Mopen] = find_cloud_scenes(D, Sopen);
Wopen   = build_scene_windows(D, passOpen, Mopen, H, A, Sopen);
fitOpen = fit_linear_model_block_bootstrap(safe_log(Wopen.tau_star), ...
    [safe_log(Wopen.lwp_gm2), safe_log(Wopen.ccn_cm3(:, ccnColumn)), Wopen.mu0], Wopen.local_day, ...
    'Names', ["ln LWP" "ln aerosol" "mu0"], bootOptions{:});
rows = add_summary_row(rows, section, "Without the overcast filter", fitOpen, "ln aerosol");


% ----- other model forms -----
section = "Other model forms (CCN)";

% a curved dependence on the sun angle
fitCurved = fit_linear_model_block_bootstrap(y, [safe_log(W.lwp_gm2), safe_log(ccn), W.mu0, W.mu0 .^ 2], W.local_day, ...
    'Names', ["ln LWP" "ln aerosol" "mu0" "mu0^2"], bootOptions{:});
rows = add_summary_row(rows, section, "With a \mu_0^2 term", fitCurved, "ln aerosol");

% a term for the time of day (morning and afternoon differ at the same sun angle)
fitTimeOfDay = fit_linear_model_block_bootstrap(y, [safe_log(W.lwp_gm2), safe_log(ccn), W.mu0, hoursFromNoon], W.local_day, ...
    'Names', ["ln LWP" "ln aerosol" "mu0" "hours from noon"], bootOptions{:});
rows = add_summary_row(rows, section, "With a time-of-day term", fitTimeOfDay, "ln aerosol");

% 60-min scenes instead of 30-min scenes
S60 = S;
S60.averageWindow_min = 60;
W60 = build_scene_windows(D, pass, M, H, A, S60);
fit60 = fit_linear_model_block_bootstrap(safe_log(W60.tau_star), ...
    [safe_log(W60.lwp_gm2), safe_log(W60.ccn_cm3(:, ccnColumn)), W60.mu0], W60.local_day, ...
    'Names', ["ln LWP" "ln aerosol" "mu0"], bootOptions{:});
rows = add_summary_row(rows, section, "60-min scenes", fit60, "ln aerosol");

% the droplet number also in the model (Part 8)
rows = add_summary_row(rows, section, "NDROP N_d also in the model", fitBoth, "ln CCN");

% the liquid water path NOT held fixed: the total response
fitTotal_ccn = fit_linear_model_block_bootstrap(y, [safe_log(ccn), W.mu0], W.local_day, ...
    'Names', ["ln aerosol" "mu0"], bootOptions{:});
rows = add_summary_row(rows, section, "LWP NOT held fixed", fitTotal_ccn, "ln aerosol");

fitTotal_nacc = fit_linear_model_block_bootstrap(y, [safe_log(nacc), W.mu0], W.local_day, ...
    'Names', ["ln aerosol" "mu0"], bootOptions{:});
rows = add_summary_row(rows, section, "LWP NOT held fixed (N_{acc})", fitTotal_nacc, "ln aerosol");


% ----- the droplet number in place of the aerosol -----
section = "Droplet number in place of aerosol";
rows = add_summary_row(rows, section, "NDROP N_d  [partly built in]", measure(3).fit, "ln aerosol");


disp(rows);

summaryCsv = fullfile(outFolder, 'aci_response_summary.csv');
writetable(rows, summaryCsv);

% how consistent are the fits of the main test: CCN or N_acc as the aerosol, LWP held fixed?
% (every row except the Aitken control, the fits with LWP free, and the fits that hold N_d)
isMainTest = ~contains(rows.label, ["(control)", "NOT held fixed", "NDROP N_d"]);
nMainTest  = nnz(isMainTest);

fprintf('\nFits with CCN or N_acc as the aerosol and the LWP held fixed: %d\n', nMainTest);
fprintf('   positive coefficient          : %d of %d\n', nnz(rows.estimate(isMainTest) > 0), nMainTest);
fprintf('   interval excludes zero        : %d of %d\n', nnz(rows.ci_low(isMainTest) > 0), nMainTest);
fprintf('   smallest and largest estimate : %+.2f and %+.2f\n', min(rows.estimate(isMainTest)), max(rows.estimate(isMainTest)));

%%
% *Figure 8.* The aerosol coefficient $b_a$ of every fit, with its 95 % interval.
% The shaded band is the range the Twomey effect allows, from 0 to 1/3.

opt = struct();
opt.x_label    = 'b_{aerosol} = d ln \tau* / d ln(aerosol), at fixed LWP and sun angle';
opt.band       = [0, 1/3];
opt.band_label = 'Twomey range';
opt.x_limits   = [-0.5 0.8];
opt.title      = 'Response of the transmittance optical depth to aerosol';

fig8 = fullfile(outFolder, 'fig8_response_summary.png');
plot_response_summary(rows, opt, style, fig8);
show_saved_png(fig8);

%% Does the liquid water path itself change with the aerosol?
% In Parts 8-10 the liquid water path is held fixed. The last two "other model
% forms" lines of Figure 8 let it vary, and so measure the _total_ difference in
% transmittance between scenes of low and high aerosol. The two fits below show
% how the liquid water path itself differs with the aerosol. *A difference here
% is not evidence that aerosol changes the liquid water path:* polluted and
% clean air masses can bring different clouds for meteorological reasons.

fitLwp_ccn  = fit_linear_model_block_bootstrap(safe_log(W.lwp_gm2), [safe_log(ccn),  W.mu0], W.local_day, 'Names', ["ln aerosol" "mu0"], bootOptions{:});
fitLwp_nacc = fit_linear_model_block_bootstrap(safe_log(W.lwp_gm2), [safe_log(nacc), W.mu0], W.local_day, 'Names', ["ln aerosol" "mu0"], bootOptions{:});

[bLwpCcn,  ciLwpCcn]  = fit_coefficient(fitLwp_ccn,  "ln aerosol");
[bLwpNacc, ciLwpNacc] = fit_coefficient(fitLwp_nacc, "ln aerosol");
[bTotCcn,  ciTotCcn]  = fit_coefficient(fitTotal_ccn,  "ln aerosol");
[bTotNacc, ciTotNacc] = fit_coefficient(fitTotal_nacc, "ln aerosol");

fprintf('d ln(LWP) / d ln(CCN)   = %+.2f [%+.2f, %+.2f]\n', bLwpCcn, ciLwpCcn);
fprintf('d ln(LWP) / d ln(N_acc) = %+.2f [%+.2f, %+.2f]\n', bLwpNacc, ciLwpNacc);
fprintf('Total response of ln(tau*), LWP free: CCN %+.2f [%+.2f, %+.2f];  N_acc %+.2f [%+.2f, %+.2f]\n', ...
    bTotCcn, ciTotCcn, bTotNacc, ciTotNacc);

%% Part 11. Verdict: is this worth pursuing?
% The numbers that the verdict rests on, collected in one table. |expected| is
% the range that the physics of Part 1 allows for each quantity.

verdict = table();
verdict = add_summary_row(verdict, "activation", "FM-120 N_d vs N_acc  (ACI_N)",           fitFm_nacc,     "ln aerosol");
verdict = add_summary_row(verdict, "activation", "FM-120 N_d vs CCN  (ACI_N)",             fitFm_ccn,      "ln aerosol");
verdict = add_summary_row(verdict, "activation", "NDROP N_d vs N_acc  (ACI_N)",            fitNdrop_nacc,  "ln aerosol");
verdict = add_summary_row(verdict, "activation", "NDROP N_d vs CCN  (ACI_N)",              fitNdrop_ccn,   "ln aerosol");
verdict = add_summary_row(verdict, "radiation",  "ln tau* vs CCN, fixed LWP",              measure(1).fit, "ln aerosol");
verdict = add_summary_row(verdict, "radiation",  "ln tau* vs N_acc, fixed LWP",            measure(2).fit, "ln aerosol");
verdict = add_summary_row(verdict, "radiation",  "ln tau* vs Aitken number (control)",     standard_model(W.nait_cm3, allScenes), "ln aerosol");
verdict = add_summary_row(verdict, "radiation",  "ln tau* vs CCN, within days",            fitsWithin{1},  "ln aerosol");
verdict = add_summary_row(verdict, "radiation",  "ln tau* vs N_acc, within days",          fitsWithin{2},  "ln aerosol");
verdict = add_summary_row(verdict, "radiation",  "ln tau* vs CCN, LWP free",               fitTotal_ccn,   "ln aerosol");
verdict = add_summary_row(verdict, "radiation",  "ln tau* vs N_acc, LWP free",             fitTotal_nacc,  "ln aerosol");
verdict = add_summary_row(verdict, "size",       "FM-120 D_e vs N_acc, fixed LWC",         fitDe_nacc,     "ln aerosol");
verdict = add_summary_row(verdict, "size",       "FM-120 D_e vs CCN, fixed LWC",           fitDe_ccn,      "ln aerosol");

verdict.expected = ["0 to 1"; "0 to 1"; "0 to 1"; "0 to 1"; "0 to 0.33"; "0 to 0.33"; "0"; "0 to 0.33"; "0 to 0.33"; "any"; "any"; "-0.33 to 0"; "-0.33 to 0"];
verdict.excludes_zero = verdict.ci_low > 0 | verdict.ci_high < 0;

% save the table at full precision; the companion script
% aci_expected_signal_libradtran reads the measured droplet responses from it
verdictCsv = fullfile(outFolder, 'aci_verdict_table.csv');
writetable(verdict, verdictCsv);

verdict.estimate = round(verdict.estimate, 2);
verdict.ci_low   = round(verdict.ci_low, 2);
verdict.ci_high  = round(verdict.ci_high, 2);

disp(verdict(:, {'label', 'estimate', 'ci_low', 'ci_high', 'expected', 'excludes_zero', 'n', 'n_days'}));

% record the settings of this run, including the random seed
settingsFile = fullfile(outFolder, 'aci_exploration_settings.json');
fid = fopen(settingsFile, 'w');
fprintf(fid, '%s\n', jsonencode(S, 'PrettyPrint', true));
fclose(fid);
fprintf('Settings of this run (seed %d) saved to %s\n', S.rngSeed, settingsFile);

%%
% *Verdict (my assessment): yes, this is worth more time, as a hypothesis to
% test further and not yet as a result.*
%
% *What I am confident of.*
%
% * _High confidence: the method works._ The transmittance optical depth follows
% the MFRSR optical depth, a separate instrument, one for one (slope 1.05
% [1.03, 1.07], $R^2$ = 0.98), and its dependence on the liquid water path, 0.82
% [0.77, 0.87], matches the adiabatic prediction of 5/6.
% * _Moderately confident: at a fixed liquid water path, cloud scenes with more
% aerosol at the surface transmit less sunlight._ The three measurements
% involved come from independent instruments (pyranometer, microwave
% radiometer, in situ aerosol). The response has the sign and the size that the
% Twomey effect allows (0.18 and 0.21, inside 0 to 1/3). It appears with the CCN
% counter and with the size-distribution fits. These are two instruments
% looking at the same aerosol, so this shows that the result does not hang on
% one instrument, not that it was found twice. It is absent for the Aitken
% mode. It is positive in all 38 subsets and model variants: in the morning and
% in the afternoon, with the overcast filter on or off, and when only the
% changes within a day are used (0.11 [0.00, 0.21] for the accumulation mode).
% * _What keeps this from "high"._ The scenes are far from independent (lag-1
% autocorrelation of the residuals 0.79), so the evidence is about 110 to 125
% days, not 1000 scenes. The lower end of the CCN interval is 0.07, and with
% CCN neither the between-day nor the within-day fit excludes zero on its own.
% The filters, the 30-min window and the form of the model were also chosen
% while looking at these data.
%
% *What I am not confident of: that this is the Twomey effect.*
%
% * _The droplets respond too little._ If the dimming came only from more
% droplets, the droplet number would have to rise with the aerosol with a slope
% $ACI_N = 3\,b_a$ of 0.55 [0.22, 0.95] for CCN and 0.63 [0.39, 0.89] for the
% accumulation mode (my derivation, Part 1). The measured slopes are 0.36
% [0.12, 0.53] and 0.35 [0.10, 0.60] for the accumulation mode, about half, and
% 0.16 and 0.10 for CCN, with intervals that include zero. The intervals
% overlap, so this is a tension and not a contradiction. Both droplet numbers
% are weak evidence: NDROP is derived from the optical depth and the liquid
% water path, and the FM-120 samples another place and mostly other hours.
% * _The in situ droplet size_ decreases with aerosol at a fixed liquid water
% content, as it should, but by an amount that cannot be told from zero (-0.07
% [-0.15, +0.01] with the accumulation mode, -0.05 [-0.16, +0.05] with CCN).
% * _Days differ in more than aerosol._ For the accumulation mode the response
% between days (0.24) is twice the response within days (0.11). My inference:
% part of the between-day contrast is weather or air mass. One way this could
% happen: a horizontally uniform cloud transmits less than a patchy cloud with
% the same mean liquid water path (the plane-parallel bias; Cahalan et al.
% 1994, cited from memory). If polluted air arrives with more uniform cloud, the
% same signal appears with no change in the droplets. This script cannot
% separate the two.
% * _Aerosol extinction._ Scattering by the aerosol itself cannot be the cause:
% it would take 1.5 to 1.8 more aerosol optical depth per doubling. Absorption
% could contribute: 0.05 to 0.06 of absorption optical depth below the cloud
% would do it, and less if the absorbing aerosol is inside the cloud (my
% estimates, Part 8; they need a radiative transfer calculation). _Update,
% 2 Dec 2026:_ the companion script finds 1.1 to 1.2 for scattering and 0.04 to
% 0.05 for absorption, and that the black carbon measured at the Pier supplies
% about 1 % of that absorption.
% * _Drizzle too light for the disdrometer_ would act in the same direction: in
% clean scenes it adds liquid water path but little optical depth (my
% speculation, not tested).
% * _Error in the liquid water path is not a likely cause of the CCN result._
% Scenes with more CCN have less liquid water, so random error in the liquid
% water path pushes the CCN coefficient toward smaller values, not larger (my
% inference, from the standard errors-in-variables result for two correlated
% predictors; not tested here).
%
% *What it means for the surface.* The response above is at a fixed liquid water
% path. The surface energy budget feels the total, and in the total CCN shows
% nothing: +0.01 [-0.17, +0.18], because the liquid water path is lower when
% CCN is high (-0.21 [-0.40, -0.02]). Zhang et al. (2025) also report a negative
% relation between liquid water path and CCN at EPCAPE and attribute it to
% entrainment drying (as summarized in the review, Sec. 6.5). This script cannot
% tell whether aerosol or weather produces it here. For comparison, Sena et al.
% (2016) found essentially no daily relation between aerosol and the surface
% cloud radiative effect at the Southern Great Plains, where the liquid water
% path explained most of the variance (as summarized in the review, Sec. 8).
%
% *The questions of Section 12.3.*
%
% * _Candidate D: is an aerosol signal detectable in the surface SW
% transmission?_ At a fixed liquid water path, yes, statistically: about -0.03
% in transmittance per doubling of the aerosol, against a scatter of about 0.06
% that a 20 $\mathrm{g\,m^{-2}}$ error in the liquid water path puts on one scene (Part 6).
% * _Candidate A: does the response differ between aerosol classes and with
% coupling?_ Not resolved. With CCN the classes lean the way the review
% predicts (Bimodal 0.24, Broad Accumulation 0.09, Broad Aitken 0.12), and
% coupled cloud (0.19) responds more than decoupled cloud (0.10), but every
% interval contains the other estimates. The two broad classes have 37 and 16
% days. With the accumulation mode, Bimodal (0.21) and Broad Aitken (0.19) do
% not differ. One year of daytime scenes at the Pier holds too few days for
% this contrast.
%
% *What I would do next, in this order (my suggestions).*
%
% # *Compute the signal to expect with libRadtran*, as the review advises for
% Candidate D: the change of transmittance per unit $\ln N_d$ at a fixed liquid
% water path and sun angle, and the effect of aerosol scattering and absorption
% below and inside the cloud. This replaces the two-stream estimate and the
% empirical $\mu_0$ term, and settles the absorption question. _Done on
% 2 Dec 2026:_ see |aci_expected_signal_libradtran.mlx|, whose Part 11 updates
% this list.
% # *Bring in the weather.* Add the back-trajectory clusters (posted with the
% aerosol products), wind direction, inversion strength and cloud-top height as
% covariates, and a measure of how uniform the cloud is inside each scene, such
% as the spread of the 1-min liquid water path.
% # *Get a droplet number that does not come from the radiation* (Candidate B of
% the review), or use the hours with the FM-120 in cloud together with the
% radiometers at Mt. Soledad, so that the middle link of the chain is tested
% where it is measured.
% # *Get an aerosol number that covers all three classes.* The mode fits leave
% out the Broad Accumulation class by design (Part 3). The number of particles
% above a fixed diameter, such as 100 nm, computed from the size distributions
% themselves, would cover every class. The fits file does not hold the
% distributions. Dedrick et al. (2026) measured them at the Pier with the
% scanning mobility particle sizer of the ARM aerosol observing system (their
% Section 2, Table 1 and data statement); I have not downloaded or looked at
% that datastream. Also ask Jeramy Dedrick what the mode numbers of 500
% $\mathrm{cm^{-3}}$ are (Part 3).
% # *Then the albedo*, from the same table of cloud scenes.

%% Bibliography
% *Project documents*
%
% * The review: |ACI_Radiative_Impacts_Literature_Review_v4.docx| (Scripps - UCSD /
% EPCAPE / Meeting Notes). Equations 7.16, 7.17, 7.20, 7.21, 7.24; Sections 4.2,
% 6.5, 7.7, 7.8, 8, 12.1, 12.3.
% * Meeting notes: |Meeting notes - EPCAPE path forward with Dan Lubin - 5 October
% 2026.docx| (same folder).
%
% *Papers* (publication details as listed in the review's reference list, unless noted)
%
% * Berta, V., S. Han, A. Osawa, J. Dedrick, N. Maneenoi, and L. M. Russell,
% 2025: Aerosol quantification products at Mt. Soledad and Scripps Pier during
% EPCAPE 2023-24. UC San Diego Library Digital Collections,
% doi:10.6075/J0WM1DSC. (The posted CCN, size-distribution and low-cloud files.
% Title and DOI are from the manifest posted with the data; the author list and
% year are as recorded in my earlier function headers and were not re-checked.)
% * Bohren, C. F., and E. E. Clothiaux, 2006: _Fundamentals of Atmospheric
% Radiation._ Wiley-VCH. (Two-stream transmittance, Eqs. 5.51-5.52, as quoted in
% the review; not checked here.)
% * Cahalan, R. F., W. Ridgway, W. J. Wiscombe, T. L. Bell, and J. B. Snider,
% 1994: The albedo of fractal stratocumulus clouds. _J. Atmos. Sci._, 51,
% 2434-2455. (Plane-parallel bias. Details from memory; not in the review.)
% * Dedrick, J. L., and coauthors, 2026: Quantitative estimates of upwind and
% on-site particle scavenging and retrieved cloud supersaturations from urban
% coastal stratocumulus during EPCAPE. _J. Atmos. Sci._, 83, 1061-1082,
% doi:10.1175/JAS-D-26-0004.1. (Read for this script: Table 1, Table 2 with its
% footnotes, the data statement, and supplement Texts S1 and S2. The data
% products used here are the ones posted as Berta et al. 2025; the paper's own
% data statement cites the collection doi:10.6075/J0NG4QT4.)
% * Dedrick's processing code: |EPCAPE_Pier_supersaturation_v5b_JD.m| in
% |EPCAPE/supersaturation/| (a local copy; not published). Lines 427-451 keep
% the mode fits of size-distribution classes 2 and 3 only.
% * Gristey, J. J., G. Feingold, I. B. Glenn, K. S. Schmidt, and H. Chen, 2020:
% Surface solar irradiance in continental shallow cumulus fields: Observations
% and large-eddy simulation. _J. Atmos. Sci._, 77, 1065-1080,
% doi:10.1175/JAS-D-19-0261.1.
% * Grosvenor, D. P., and coauthors, 2018: Remote sensing of droplet number
% concentration in warm clouds: A review of the current state of knowledge and
% perspectives. _Rev. Geophys._, 56, 409-453, doi:10.1029/2017RG000593.
% * Jones, C. R., C. S. Bretherton, and D. Leon, 2011: Coupled vs. decoupled
% boundary layers in VOCALS-REx. _Atmos. Chem. Phys._, 11, 7143-7153,
% doi:10.5194/acp-11-7143-2011. (Details from memory; not in the review.)
% * Long, C. N., and T. P. Ackerman, 2000: Identification of clear skies from
% broadband pyranometer measurements and calculation of downwelling shortwave
% cloud effects. _J. Geophys. Res._, 105, 15609-15626, doi:10.1029/2000JD900077.
% (Details from memory; not in the review.)
% * McComiskey, A., G. Feingold, A. S. Frisch, D. D. Turner, M. A. Miller,
% J. C. Chiu, Q. Min, and J. A. Ogren, 2009: An assessment of aerosol-cloud
% interactions in marine stratus clouds based on surface remote sensing.
% _J. Geophys. Res._, 114, D09203, doi:10.1029/2008JD011006.
% * Min, Q., and L. C. Harrison, 1996: Cloud properties derived from surface
% MFRSR measurements and comparison with GOES results at the ARM SGP site.
% _Geophys. Res. Lett._, 23, 1641-1644, doi:10.1029/96GL01488. (Details from
% memory; not in the review.)
% * Platnick, S., and S. Twomey, 1994: Determining the susceptibility of cloud
% albedo to changes in droplet concentration with the Advanced Very High
% Resolution Radiometer. _J. Appl. Meteor._, 33, 334-347.
% * Sena, E. T., A. McComiskey, and G. Feingold, 2016: A long-term study of
% aerosol-cloud interactions and their radiative effect at the Southern Great
% Plains using ground-based measurements. _Atmos. Chem. Phys._, 16, 11301-11318,
% doi:10.5194/acp-16-11301-2016.
% * Twomey, S., 1977: The influence of pollution on the shortwave albedo of
% clouds. _J. Atmos. Sci._, 34, 1149-1152.
% * Zhang, D., and coauthors, 2023: Evaluation of four ground-based retrievals of
% cloud droplet number concentration in marine stratocumulus with aircraft in
% situ measurements. _Atmos. Meas. Tech._, 16, 5827-5846,
% doi:10.5194/amt-16-5827-2023.
% * Zhang, H., Y. Zhang, Z. Li, and Y. Zheng, 2025: Aerosol influences on cloud
% water: Insights from ARM EPCAPE observations with explainable machine
% learning. _Geophys. Res. Lett._, 52, e2025GL115163, doi:10.1029/2025GL115163.
%
% *Statistics* (details from memory; check before citing)
%
% * Efron, B., and R. J. Tibshirani, 1993: _An Introduction to the Bootstrap._
% Chapman and Hall.
% * Cameron, A. C., J. B. Gelbach, and D. L. Miller, 2008: Bootstrap-based
% improvements for inference with clustered errors. _Rev. Econ. Stat._, 90, 414-427.
%
% *Data.* ARM user facility, EPCAPE (Scripps Pier M1, Mt. Soledad S2), 15 Feb
% 2023 - 14 Feb 2024: RADFLUX, MWRRET v2, ceilometer, KAZR-ARSCL, laser
% disdrometer, MFRSRCLDOD (doi:10.5439/1027296), NDROPMFRSR, surface
% meteorology (MET). Cite each ARM datastream with the DOI on its ARM Data
% Discovery page.
