%% Aerosol, cloud droplets and downwelling longwave radiation at EPCAPE: is there a signal worth pursuing?
% *Purpose.* This live script is the longwave companion of
% |aci_exploration_sw_transmittance_ver2.mlx| ("the shortwave script"). It asks how the
% downwelling longwave (LW) radiation at the Scripps Pier responds to different aerosol
% when there is cloud overhead. Lubin and Vogelmann (2006) found such a response in the
% Arctic, the longwave aerosol indirect effect. Like the shortwave script, this is a first
% test, not a finished analysis. It uses the broadband pyrgeometer, because those data are
% already here.
%
% *Why the longwave?* The aerosol should act on it with the opposite sign: a cloud with
% more droplets dims the sunlight at the surface, but can warm the surface in the
% infrared. And the longwave works at night, so that more than twice as many hours of low
% cloud can be used.
%
% *Approach.* This script
%
% * explains the *physics* of the longwave indirect effect and what others have found
% (Part 1);
% * finds every *single-layer, non-precipitating, overcast, liquid cloud scene* over the
% Pier, *by day and by night* (Parts 3 to 5);
% * calculates *the signal to expect* with libRadtran, and compares the model with the
% pyrgeometer (Part 6);
% * measures *how black the clouds are* (Part 7);
% * compares LW down under *different aerosol*: against the CCN and the mode numbers,
% between the highest and the lowest third, and between the three aerosol classes of
% Dedrick et al. (2026) (Part 8);
% * tests the two links of the chain (Part 9) and the robustness of the answers (Part 10);
% * gives a verdict with its caveats (Part 11).
%
% *What this script finds* (run of 16 Dec 2026 with the settings below; the printed output
% under each part is always current, the numbers quoted in the text are from that run;
% square brackets hold 95 % confidence intervals)
%
% # *The scenes.* 3732 half-hour cloud scenes (1866 h) on 202 days, half of them at night.
% Only 27 % hold less than 40 $\mathrm{g\,m^{-2}}$ of liquid water, where the droplets can
% change the longwave.
% # *Thick clouds are black.* Above about 75 $\mathrm{g\,m^{-2}}$ the clouds emit like
% blackbodies at the temperature of their base. Temperature, humidity and the sun explain
% 99 % of the variance of LW down under clouds of more than 100 $\mathrm{g\,m^{-2}}$, and
% three times the water adds only 0.6 [0.3, 1.0] $\mathrm{W\,m^{-2}}$.
% # *The signal to expect is small.* At a fixed liquid water path, LW down rises by 3
% $\mathrm{W\,m^{-2}}$ per unit of $\ln N_d$ at 8 $\mathrm{g\,m^{-2}}$ and by 0.2 at 70,
% the median of the scenes. The shortwave effect is 9 times larger in thin cloud and 130
% times larger at the median (both from libRadtran).
% # *The raw relation is strong, and it is weather.* LW down rises by 12.5 [8.4, 16.3]
% $\mathrm{W\,m^{-2}}$ per unit of ln(CCN), because scenes with more CCN have warmer,
% lower cloud bases and moister air. Black clouds, which cannot respond through their
% droplets, show it just as well.
% # *At the same temperatures, humidity and liquid water path, thin clouds show no
% response that can be told from zero:* +0.1 [-1.5, +1.8] $\mathrm{W\,m^{-2}}$ per unit of
% ln(CCN), and +0.4 [-1.2, +2.4] with the accumulation-mode number. The expected 0.6 fits
% as well as zero does. A response would have to be four times the expected one to be
% found with these data.
% # *Thicker clouds respond more than their droplets allow:* +1.7 [+1.1, +2.5]
% $\mathrm{W\,m^{-2}}$ per unit of ln(CCN) between 40 and 100 $\mathrm{g\,m^{-2}}$, where
% the droplets can supply 0.3 at most. The relation is absent within single days, and part
% of it comes with patchier cloud on days with less aerosol. That is a lead, but not the
% longwave indirect effect.
% # *One of the three aerosol environments stands out.* Under Broad Aitken aerosol, the
% cleanest air, thin clouds send 3.0 [1.2, 4.8] $\mathrm{W\,m^{-2}}$ less longwave than
% under Bimodal aerosol, and the difference fades as the clouds thicken. That is the
% pattern of the longwave indirect effect. But it rests on 40 days, is not there within
% single days, and halves when the season and the patchiness of the cloud are taken into
% account.
% # *Together with the shortwave:* at a fixed liquid water path, doubling the
% accumulation-mode number removes about 12 $\mathrm{W\,m^{-2}}$ of sunlight from the
% surface under cloud (24-h mean, April to September) and should add 0.1
% $\mathrm{W\,m^{-2}}$ of longwave.
%
% *Verdict (my assessment; Part 11 gives the reasons).* The broadband longwave cannot show
% the longwave indirect effect at La Jolla, and more data of the same kind would not
% change that. It is worth keeping for the surface energy budget. The effect itself is
% worth one more try with the AERI spectra, which can measure the water and the droplet
% size of thin clouds. The Broad Aitken contrast and the patchiness of the cloud are the
% two leads to follow.
%
% *Confidence and sources.* Statements about physics cite their source. Three labels mark
% what is not from a source: "(my derivation)" for algebra done here from cited equations,
% "(my inference)" for an interpretation, and "(my choice)" for an analysis decision.
% Results of libRadtran are called expected, modeled or calculated, never measured. "The
% review" is the document |ACI_Radiative_Impacts_Literature_Review_v4.docx|. The
% Bibliography says which papers were read for this script and which are known from the
% abstract only.
%
% *How to run.* Open this file in MATLAB (written with R2026b), make its folder the
% current folder, and press Run. The first run takes about 8 minutes, most of them in
% libRadtran (478 runs of uvspec). The results are then kept in |output/lw_downwelling/|,
% and later runs take about 1 minute. To repeat the calculations, delete the files
% |libradtran_lw_*.mat| there. The script needs libRadtran 2.0.6 (its folder is set in the
% first code block) and three files in |output/|: |aci_exploration_inputs.mat| and
% |aci_verdict_table.csv| from the shortwave script, and |libradtran_grid_reptran_mie.mat|
% from |aci_expected_signal_libradtran.mlx|. The functions are in |functions/|.

%% Part 1. The physics of the longwave indirect effect, and what is being tested
% *In words.* A thin cloud is not a blackbody. Some of the cold sky above shines through
% it, so it sends less longwave radiation to the surface than a thick cloud of the same
% temperature. More aerosol particles that can act as cloud condensation nuclei (CCN) give
% more droplets, and if the cloud holds the same amount of liquid water the droplets are
% smaller. Small droplets absorb and emit more infrared radiation per gram of water than
% large ones. A thin cloud in polluted air is therefore closer to a blackbody than a thin
% cloud in clean air, and warms the surface more. This is the longwave aerosol indirect
% effect. The chain is the one of the Twomey effect (Twomey 1977), acting on absorption
% and emission instead of scattering. A thick cloud is black already, and this chain
% cannot change what it emits.
%
% *What the pyrgeometer receives.* Under an overcast cloud layer, the downwelling longwave
% irradiance $F$ at the surface has three parts: what the atmosphere above the cloud sends
% through it, what the cloud emits, and what the air below the cloud emits (Shupe and
% Intrieri 2004, Eq. 2b):
%
% $$F = t_b\,(1-\varepsilon)\,\sigma T_{up}^4 + t_b\,\varepsilon\,\sigma T_c^4 + \sigma T_b^4$$
%
% Here $\varepsilon$ is the emissivity of the cloud, $T_c$ its temperature, $T_{up}$ the
% effective temperature of the atmosphere above it, $\sigma T_b^4$ the emission of the air
% below it, $t_b$ the transmittance of that air, and $\sigma$ the Stefan-Boltzmann
% constant. They write $T_a$ and $T_{bl}$ for what I call $T_{up}$ and $T_b$, because
% $T_a$ is the air temperature at the surface in this script. I left out their last term,
% the radiation that the cloud reflects: they neglect it because clouds reflect little
% infrared radiation compared with what they emit. Subtracting the flux under a clear sky,
% $F_{clr}$, gives the longwave effect of the cloud (their Eq. 3):
%
% $$F - F_{clr} \approx t_b\,\varepsilon\,\sigma\,(T_c^4 - T_{up}^4)$$
%
% *Two ways in which an aerosol can act (my rearrangement of their equations).* $F$ is a
% straight line in $\varepsilon$. With $F_{blk}$ the flux under the same cloud if it were
% black ($\varepsilon = 1$),
%
% $$F = F_{clr} + \varepsilon\,(F_{blk} - F_{clr}) \quad \mathrm{or} \quad \varepsilon = \frac{F - F_{clr}}{F_{blk} - F_{clr}}$$
%
% The aerosol can change $F$ through the emissivity $\varepsilon$, or through $F_{blk}$,
% which depends on the temperatures and the humidity but not on the droplets. The second
% form is the definition of the _effective emissivity_ in Part 7. Stephens (2003, Eq.
% 16.3) writes the emissivity of a cloud layer in the same way; using it for the flux at
% the surface is my step.
%
% *Emissivity and liquid water.* For a cloud that absorbs much more than it scatters
% (Stephens 2003, Eq. 16.1; Garrett et al. 2002, Eq. 5),
%
% $$\varepsilon = 1 - e^{-\beta k\,LWP} = 1 - e^{-a_0\,LWP}$$
%
% with $LWP$ the liquid water path ($\mathrm{g\,m^{-2}}$), $k$ the mass absorption
% coefficient of the droplets ($\mathrm{m^2\,g^{-1}}$), and $\beta \approx 1.66$ the
% diffusivity factor, which accounts for the slanted paths of diffuse radiation. Published
% values of $a_0 = \beta k$ for low water clouds lie between 0.08 and 0.16
% $\mathrm{m^2\,g^{-1}}$ (Stephens 2003, Table 16.1). With 0.13, the emissivity is 0.73 at
% 10 $\mathrm{g\,m^{-2}}$, 0.95 at 23 and 0.99 at 40 (my calculation). Observations agree:
% over the Arctic Ocean the longwave effect of clouds stops rising at about 30
% $\mathrm{g\,m^{-2}}$ (Shupe and Intrieri 2004), and most stratocumulus clouds are
% largely opaque to longwave radiation (Wood 2012, Sec. 4a).
%
% *Where the droplet size comes in.* For droplets with effective radius $r_e$ (Garrett et
% al. 2002, Eq. 7, written per unit of liquid water path),
%
% $$k = \frac{3\,Q_{abs}}{4\,\rho_w\,r_e}$$
%
% where $\rho_w$ is the density of water and $Q_{abs}$ the absorption efficiency of a
% droplet. Two limits show when the size matters (their Eqs. 8 to 11):
%
% * _Small droplets_, much smaller than the wavelength: $Q_{abs} \propto r_e$, so the
% radius cancels. Every gram of water absorbs the same, however it is divided, and the
% aerosol has no lever.
% * _Large droplets:_ $Q_{abs} \approx 1$, because a droplet absorbs what hits it. Then
% $k \propto 1/r_e$, and the same water in smaller droplets absorbs more.
%
% Real cloud droplets lie in between. I describe where with the size sensitivity
% $s \equiv -d\ln k/d\ln r_e$ (my symbol): 0 in the first limit, 1 in the second. Figure 1
% shows $k$ from Mie theory. For the window mean, $s$ is 0.3 to 0.6 over the middle 90 %
% of the droplet sizes measured at EPCAPE.
%
% *From the aerosol to the flux (my derivation; each ingredient has its source).* Let
% $x = a_0\,LWP$. Differentiating $\varepsilon = 1 - e^{-x}$ at a fixed liquid water path
% gives $d\varepsilon/d\ln a_0 = x\,e^{-x}$. At a fixed liquid water content the effective
% radius falls as $r_e \propto N_d^{-1/3}$, with $N_d$ the droplet number (Grosvenor et
% al. 2018, Eq. 8), so $d\ln a_0/d\ln N_d = s/3$. The droplet number follows the aerosol
% amount $N_a$ with $ACI_N = d\ln N_d/d\ln N_a$, between 0 and 1 (McComiskey et al. 2009,
% Eq. 1c). Multiplying the links,
%
% $$\left(\frac{dF}{d\ln N_a}\right)_{LWP} = (F_{blk} - F_{clr})\;\, x\,e^{-x}\;\, \frac{s}{3}\;\, ACI_N$$
%
% * $F_{blk} - F_{clr}$ is what a black cloud adds to the clear sky, 68
% $\mathrm{W\,m^{-2}}$ on average at EPCAPE (Part 7).
% * $x\,e^{-x}$ says how far the cloud is from both clear and black. It peaks at 0.37
% where $x = 1$, at a liquid water path of about 8 $\mathrm{g\,m^{-2}}$, and it is 0.001
% at 70 $\mathrm{g\,m^{-2}}$, the median of the EPCAPE scenes.
% * $s/3$ says how much the droplet size matters, about 0.17 here.
% * $ACI_N$ says how well the droplets follow the aerosol.
%
% So the largest possible response is about 4 $\mathrm{W\,m^{-2}}$ per unit of $\ln N_d$,
% or 3 $\mathrm{W\,m^{-2}}$ when the droplet number doubles, and it is more than half as
% large only in clouds that hold about 2 to 20 $\mathrm{g\,m^{-2}}$. This estimate uses
% one absorption coefficient for the whole infrared. Part 6 replaces it with a spectral
% calculation, whose peak is 3 $\mathrm{W\,m^{-2}}$ per unit of $\ln N_d$.
%
% *What is different from the shortwave.*
%
% * _Where it acts._ At a fixed liquid water path the shortwave transmittance $T$ changes
% by $-T(1-T)/3$ per unit of $\ln N_d$ (Part 1 of the shortwave script), which stays large
% in clouds of 100 $\mathrm{g\,m^{-2}}$ and more. The longwave responds in thin cloud
% only.
% * _Sign._ More droplets mean less sunlight at the surface but more longwave radiation.
% The two effects oppose each other.
% * _Time._ The longwave acts day and night.
%
% *What is left for a thick cloud (my inference from these equations).* If
% $\varepsilon = 1$, only $F_{blk}$ can change. The aerosol could still change the
% longwave at the surface by moving the cloud base to another height and temperature, by
% thinning the cloud until it is no longer black, or by changing how completely and how
% often the sky is covered. Those are changes of the cloud as a whole, not of its
% droplets. Parts 7 and 8 look at what the data say about thick clouds.
%
% *The particles themselves* also emit longwave radiation, under a clear sky often a few
% $\mathrm{W\,m^{-2}}$ in the outflow from Asia (Vogelmann et al. 2003, abstract only).
% Under a low cloud I expect much less, because the particles are almost as warm as the
% cloud behind them (my inference).
%
% *What others have found.*
%
% * _Lubin and Vogelmann (2006)_, Barrow, 1998 to 2003, single-layer clouds with bases
% below 1000 m. They compared cases with many particles (more than 175 $\mathrm{cm^{-3}}$)
% with cases with few (less than 50 $\mathrm{cm^{-3}}$). Over the six years the surface
% received 8.2 $\mathrm{W\,m^{-2}}$ more longwave in the first group. In a subset of May
% and June with similar temperatures, the most frequent effective radius was 6 µm in the
% first group and 10 µm in the second, and at the same liquid water path the difference in
% longwave was 3.4 $\mathrm{W\,m^{-2}}$. It vanished above about 30 $\mathrm{g\,m^{-2}}$
% (read from their Fig. 3e), and in clouds whose infrared spectrum was that of a
% blackbody.
% * _Garrett and Zhao (2006)_, Barrow: pollution raises the emissivity of thin clouds. The
% numbers are in their conference abstract of the same year: 0.05 to 0.08 between the
% cleanest and the most polluted quarter, which they estimate to warm the surface by 3.3
% to 5.2 $\mathrm{W\,m^{-2}}$. (I read the abstracts only.)
% * _Zhao and Garrett (2015)_, Barrow: 8.1 to 9.9 $\mathrm{W\,m^{-2}}$ more in the most
% polluted quarter than in the cleanest (as quoted by Zamora et al. 2017).
% * _Pohorsky et al. (2026)_, an Arctic case in a radiative transfer model: raising the
% droplet number from 68 to 122 $\mathrm{cm^{-3}}$ adds 1.3 $\mathrm{W\,m^{-2}}$ at the
% surface.
% * _Zamora et al. (2017)_, Arctic sea ice from satellites, thin liquid clouds in the
% polar night: the aerosol _lowers_ the surface longwave, by at most 0.11
% $\mathrm{W\,m^{-2}}$ averaged over the region.
% * _Globally_ the effect is thought to be small. Lohmann and Feichter (2005, Sec. 2.3)
% put the longwave part of the Twomey effect below 0.1 $\mathrm{W\,m^{-2}}$ at the top of
% the atmosphere.
% * Every observational study of this effect that I found is from the Arctic (my search of
% 15 Dec 2026, which was not exhaustive).
%
% *Why La Jolla is a harder place to see it than Barrow.*
%
% * The clouds are thicker. Only 27 % of the scenes hold less than 40
% $\mathrm{g\,m^{-2}}$.
% * The droplets are many and small already. The median FM-120 values in the scenes are
% 150 $\mathrm{cm^{-3}}$ and an effective radius of 6.3 µm. Wood (2012, Sec. 4a) expects
% the effect in clouds with few droplets or little water.
% * The air below the cloud is warmer and moister. In such air the cloud is felt at the
% surface mainly through the atmospheric window between 7 and 14 µm (Cox et al. 2015).
% * Temperature, humidity and aerosol all change with the air mass. That can look like an
% aerosol effect, and Part 8 shows that it does.
%
% *What is, and what is not, an independent measurement.*
%
% * *Independent of each other:* the longwave flux (pyrgeometer), the liquid water path
% (microwave radiometer), the aerosol (CCN counter and particle sizers at the Pier), and
% the droplets of the FM-120 at Mt. Soledad.
% * *Not independent of the pyrgeometer:* the clear-sky flux $F_{clr}$, an estimate that
% ARM derives from the pyrgeometer itself and the surface air (Long and Turner 2008), and
% the black-cloud flux $F_{blk}$, which I fit to the thick clouds in these same data. So
% an emissivity of 1 for thick cloud is built in. The soundings with libRadtran (Part 6)
% are the independent check.
% * *Not independent of the liquid water path:* the droplet number of NDROP and the
% effective radius of the MFRSR, both by day only. ARM computes them from the liquid water
% path, so an error in it enters on both sides of a fit. Part 9 shows how large a false
% relation that makes.
%
% *The model fitted in this script (my choice).* Within a class of liquid water path,
%
% $$F = b_0 + b_1\,\sigma T_a^4 + b_2\,\sigma T_{cb}^4 + b_3\,e + b_4\,\mu_0 + b_5\,\ln LWP + b_6\,(\ln LWP)^2 + b_a\,\ln N_a + \mathrm{residual}$$
%
% $T_a$ and $e$ are the temperature and the vapor pressure of the air at the Pier,
% $T_{cb}$ is the temperature at cloud base, and $\mu_0$ is the cosine of the solar zenith
% angle (0 at night). The first five terms stand for $F_{blk}$, the next two for the rise
% of the emissivity with the liquid water path. $b_a$ is the answer: the change of LW
% down, in $\mathrm{W\,m^{-2}}$, per unit of $\ln N_a$, with the same air and the same
% liquid water path. Doubling the aerosol changes LW down by $0.69\,b_a$. The physics
% above wants $b_a > 0$ in thin cloud and $b_a = 0$ in thick cloud, so the thick clouds
% serve as a control group.
%
% *Figure 1. Why droplet size matters, and when it stops mattering.* (a) Mass absorption
% coefficient of droplets of three sizes, from Mie theory. (b) Its mean over the
% atmospheric window, between the two limits of Garrett et al. (2002). Gray: the middle 90
% % of the FM-120 effective radii in the cloud scenes of this script. (c) The emissivity
% that follows from the window mean. The three curves are apart between about 5 and 40
% $\mathrm{g\,m^{-2}}$ and meet when the cloud turns black.

clear variables

% this script's folder (run it with that folder as the current folder)
here = fileparts(which('aci_exploration_lw_downwelling.mlx'));
if isempty(here), here = pwd; end
epcapeDir = fileparts(here);

addpath(fullfile(here, 'functions'));
addpath(fullfile(epcapeDir, 'SW_trans_vs_CCN', 'functions'));       % 1-min grid, filters, window averages
addpath(fullfile(epcapeDir, 'SW_transmittance'));                   % window_mean
addpath(fullfile(epcapeDir, 'Dedrick_2026_coupled_cases'));         % Mt. Soledad cloud condition
addpath(fullfile(epcapeDir, 'supersaturation', 'functions'));       % posted products, FM-120, new_figure

% libRadtran: the Mie table of Figure 1 and the calculations of Part 6 (edit if your copy lives elsewhere)
libradtranFolder = '/Users/andrewbuggee/Documents/libRadtran-2.0.6';

% cacheFolder holds the inputs shared with the shortwave script; outFolder takes everything this script writes
cacheFolder = fullfile(here, 'output');
outFolder   = fullfile(cacheFolder, 'lw_downwelling');
if ~isfolder(outFolder), mkdir(outFolder); end

style = aci_plot_style();


% ----- absorption by cloud droplets, from libRadtran's Mie table -----
windowRange_um = [8 13];         % the atmospheric window (um)
planckTemp_K   = 286;            % temperature of the Planck weights (K): the median cloud base of Part 5

K = droplet_mass_absorption(fullfile(libradtranFolder, 'data', 'wc', 'mie', 'wc.trm.mie.cdf'), windowRange_um, planckTemp_K);

opt = struct();
opt.re_um       = [5 10 20];     % effective radii to show (um)
opt.window_um   = windowRange_um;
opt.re_band_um  = [3.9 9.4];     % middle 90 % of the FM-120 effective radius (half the effective diameter) in the cloud scenes (um)
opt.diffusivity = 1.66;          % the usual diffusivity factor

fig1 = fullfile(outFolder, 'lw_fig1_physics.png');
plot_lw_physics(K, opt, style, fig1);
show_saved_png(fig1);

% the size sensitivity s = -dln(k)/dln(r_e) between the two limits, for the window mean
[~, at] = ismember([4 6 8 10 15], K.re_um);
column_of = @(x) reshape(x(at), [], 1);
absorptionTable = table(column_of(K.re_um), round(column_of(K.k_window_m2g), 3), round(column_of(K.s_window), 2), 'VariableNames', ...
    {'effective_radius_um', 'mean_k_8_to_13_um_m2g', 'size_sensitivity_s'});
show_table(absorptionTable);


%% Part 2. Settings
% Every number that defines the analysis is set here, with its units. Change a value and
% run the script again to see how the results respond. The settings start from those of
% the shortwave script; the ones that differ are explained in Parts 3 and 4.
%
% *Confidence intervals.* All intervals are 95 % intervals from a _day-block bootstrap_
% (|fit_linear_model_block_bootstrap.m|), as in the shortwave script: whole days are drawn
% at random with replacement and the fit is repeated. Scenes of one day share the same air
% mass, so they are not independent samples; resampling days makes the interval reflect
% the number of days, not the number of scenes. Because this script uses the night, a
% "day" runs here from local noon to local noon, so that one night of cloud stays in one
% block (my choice).

% ---------------------------------------------------------------------
% ---- Which minutes count as a cloud scene (find_cloud_scenes_lw.m) ---
% ---------------------------------------------------------------------

S.applyDaytime          = false;     % the longwave needs no sun: keep day and night
S.szaMax_deg            = 80;        % largest solar zenith angle (degrees), used only if applyDaytime is true

S.applyLwp              = true;
S.lwpMin_gm2            = -Inf;      % no lower limit for a single minute: dropping only the minutes that noise
                                     % made negative would bias the mean of a thin scene (see S.sceneLwpMin_gm2)
S.lwpMax_gm2            = 300;       % largest liquid water path (g m-2), as in the shortwave script

S.applyNoPrecip         = true;
S.rainWindow_min        = 15;        % no rain within +/- this many minutes
S.rainSites             = "Pier";    % which disdrometer(s): "Pier", "Soledad" or both

S.applySingleLayer      = true;      % at most one radar (KAZR-ARSCL) layer, no second ceilometer base
S.requireArscl          = false;     % true = also drop minutes without ARSCL data

S.applyLiquid           = true;      % proxy for liquid phase: the cloud is low
S.maxCloudTop_m         = 3000;      % highest cloud top (m above ground)
S.maxCloudBase_m        = 2750;      % highest cloud base (m above ground)

S.applyPersistence      = true;      % the ceilometer sees cloud overhead in the surrounding minutes
S.persistenceSites      = "Pier";
S.persistHalfWindow_min = 30;        % half-width of the surrounding window (minutes)
S.persistMinFraction    = 1;         % fraction of that window that must be cloudy. 1 = no gap at all. The shortwave
                                     % script uses 0.9 AND the MFRSR sky cover, which does not exist at night (Part 4)
S.persistMinCoverage    = 0.5;       % fraction of that window that must have ceilometer data

S.applyCoupled          = false;     % true = keep only cloud coupled to the surface air. false = keep both
S.maxCbhAboveLcl_m      = 150;       % coupled if the cloud base is less than this far above the LCL (m);
                                     % Jones et al. (2011), as used by Dedrick et al. (2026)
S.coupledSmooth_min     = 10;        % moving-median window for (cloud base - LCL) (minutes)
S.lclMethod             = "romps2017";   % formula of the LCL (Romps 2017, Eq. 22), as in the shortwave script


% ---------------------------------------------------------------------
% -------- How the minutes are averaged (build_scene_windows_lw.m) -----
% ---------------------------------------------------------------------

S.averageWindow_min     = 30;        % length of one scene window (minutes)
S.minPassFraction       = 0.5;       % fraction of the window's minutes that must pass every filter
S.minCoverage           = 0.5;       % fraction of the passing minutes that must have a value, for variables with gaps
S.sceneLwpMin_gm2       = 5;         % smallest scene-mean liquid water path (g m-2). Below it the LWP is mostly
                                     % retrieval error (Part 3)
S.utcOffset_h           = -8;        % local standard time - UTC (hours)
S.daySzaMax_deg         = 80;        % a scene is "day" if the sun is higher than 90 minus this; "night" = sun below the horizon


% ---------------------------------------------------------------------
% --------------------- Classes of liquid water path -------------------
% ---------------------------------------------------------------------

S.lwpClassEdges_gm2     = [5 40 100 300];                     % edges of the three classes (g m-2) (my choice)
S.lwpClassNames         = ["thin" "nearly black" "black"];    % black = the longwave cannot see the droplets: a control group
S.contrastEdges_gm2     = [5 15 25 40 60 100 150 300];        % narrow bins for the high-minus-low test of Part 8 (g m-2)
S.linkEdges_gm2         = [5 40 70 100 150 300];              % bins for the links of the chain in Part 9 (g m-2)
S.refLwp_gm2            = 50;        % the fits use ln(LWP / this) (g m-2); the value changes the intercept only


% ---------------------------------------------------------------------
% ------------------------ Cloud-base temperature ----------------------
% ---------------------------------------------------------------------

S.lapseDecoupled_Kkm    = 6.5;       % temperature decrease between the LCL and a cloud base above it (K km-1);
                                     % dry adiabatic below the LCL (cloud_base_temperature_K.m; my choice, checked in Part 3)
S.sondeHalfWindow_min   = 10;        % surface data within +/- this many minutes of a launch are averaged


% ---------------------------------------------------------------------
% ------------------------------ Aerosol -------------------------------
% ---------------------------------------------------------------------

S.ccnSetpoint_pct       = 0.1;       % CCN-counter supersaturation used as the main aerosol measure (%)
S.nGroups               = 3;         % number of equal-count aerosol groups (3 = thirds)
S.aciN                  = 0.36;      % d ln(N_d) / d ln(aerosol) for the signal to expect: the value that the shortwave script
                                     % finds for the FM-120 against the accumulation-mode number, 0.36 [0.12, 0.53]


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
S.minScenesPerDay       = 4;         % fewest scenes a day needs to enter the within-day fits
S.longBlock_days        = 3;         % length of the longer bootstrap blocks in a check of Part 10 (days)


% ---------------------------------------------------------------------
% ------------------- Radiative transfer (libRadtran) ------------------
% ---------------------------------------------------------------------

R.libradtranFolder = libradtranFolder;
R.runFolder        = fullfile(libradtranFolder, 'EPCAPE_LW_expected_signal');    % input and output files of uvspec
R.cacheFolder      = outFolder;                                                  % results, read back by the next run
R.nWorkers         = 6;              % calculations to run at the same time
R.rerun            = false;          % true = run uvspec even if the results are already cached

R.gasModel         = "reptran coarse";    % absorption by gases (Gasteiger et al. 2014)
R.optics           = "mie interpolate";   % droplets: libRadtran's Mie table
R.nStreams         = 16;                  % streams of DISORT
R.wavelength_nm    = [2500 100000];       % 2.5 to 100 um
R.reLimits_um      = [1 25];              % range of effective radius of the Mie table (um)
R.templateFile     = fullfile(libradtranFolder, 'data', 'atmmod', 'afglms.dat');   % midlatitude summer: gases, and the air above the soundings
R.co2_ppm          = 420;                 % CO2 mixing ratio (ppm)

R.fad              = 0.8;                 % adiabatic fraction f_ad, assumed, as in aci_expected_signal_libradtran (which gives the source)
R.k                = 0.8;                 % (r_v / r_e)^3, for marine cloud (Martin et al. 1994, as quoted by Grosvenor et al. 2018, Sec. 2.3.2)
R.nCloudLayers     = 20;                  % layers of the model cloud

R.lwpGrid_gm2      = [2 5 7.5 10 12.5 15 20 25 30 40 50 75 100 150 200 300];   % liquid water paths of the main grid (g m-2)
R.ndGrid_cm3       = [25 50 100 200 400 800];                                  % droplet numbers of the main grid (cm-3)
R.closureNd_cm3    = 200;                 % droplet number of the clouds in the comparison with the pyrgeometer (cm-3); no effect in black cloud

% the model atmosphere (low_cloud_sounding.m): close to the median of the radiosondes launched under low cloud (Part 6)
P.surfaceTemp_K    = 289.7;               % surface air temperature (K)
P.surfacePres_hPa  = 1013;                % surface pressure (hPa)
P.cloudBase_m      = 390;                 % cloud-base height (m)
P.inversionBase_m  = 690;                 % height of the inversion base (m)
P.inversionDepth_m = 100;                 % thickness of the inversion (m)
P.inversionJump_K  = 11;                  % temperature rise across it (K)
P.freeLapse_Kkm    = 6;                   % cooling with height above it (K km-1)
P.freeRh_pct       = 25;                  % relative humidity above it (%)


% ---------------------------------------------------------------------
% ------------------------- Figures, and data --------------------------
% ---------------------------------------------------------------------

S.nResponseBins         = 6;         % equal-count bins for the binned medians in the scatter plots
S.showBinnedMedians     = false;     % true = draw the median and middle 50 % of each of those bins
S.rebuildCache          = false;     % true = read every netCDF file again
S.rebuildSondeCache     = false;     % true = read the radiosonde files again
S.ndropQc               = "strict";  % NDROP quality control: "strict" (qc == 0) or "bad" (reject Bad bits only)
S.mfrsrQc               = "strict";  % the same for the MFRSR optical depth product

% the options handed to every bootstrap fit
bootOptions = {'NBootstrap', S.nBootstrap, 'Seed', S.rngSeed, 'Confidence_pct', S.confidence_pct};


%% Part 3. The data
% All measurements are from the EPCAPE year, 15 Feb 2023 to 14 Feb 2024.
%
% *New in this script, at the Scripps Pier (ARM site M1), every minute:*
%
% * *LW down*, the downwelling longwave irradiance measured by a pyrgeometer, from the ARM
% RADFLUX product (variable downwelling_longwave, datastream epcradflux1longM1.c2). I keep
% the samples that pass every quality test. I had this file already: the shortwave script
% takes its transmittance from it.
% * *The clear-sky estimate of LW down* from the same product, after Brutsaert (1975) and
% Long and Turner (2008). About 80 % of the estimates lie within 4 $\mathrm{W\,m^{-2}}$ of
% clear-sky measurements (Riihimaki et al. 2019, Sec. 4.3). Here it only sets the scale of
% the effective emissivity.
% * *The vapor pressure at the surface*, from the temperature and relative humidity of the
% ARM surface station (Bolton 1980).
% * *The cloud-base temperature*, estimated as explained below.
% * *The radiosondes* launched at the Pier, about three a day, to check that estimate and
% to set up the model atmosphere of Part 6.
%
% *The same as in the shortwave script* (its Part 3 describes them): liquid water path
% (MWRRET v2), cloud base (ceilometer), cloud layers (KAZR-ARSCL), rain, NDROP droplet
% number and MFRSR effective radius (both by day only), surface meteorology, the hourly
% CCN and size-distribution products of Dedrick et al. (2026; posted by Berta et al.
% 2025), and the FM-120 cloud probe at Mt. Soledad. One limit carries over: the CCN
% counter started on 23 May 2023, and the accumulation-mode number exists for two of the
% three aerosol classes only.
%
% *The AERI is not here.* The Atmospheric Emitted Radiance Interferometer stood at the
% Pier as well: ARM lists its files for facility M1 (|epcaerich1M1.b1| and others). I have
% not downloaded them. Part 11 says what they would add.

% ----- files: the same as in the shortwave script -----

% the EPCAPE data of the Python project (edit if your copy lives elsewhere)
dataDir   = "/Users/andrewbuggee/Documents/VS_CODE/Python-Research/EPCAPE/data";
processed = fullfile(dataDir, "processed");
assert(isfolder(processed), 'Data folder not found: %s', processed);

paths.cacheFile   = fullfile(cacheFolder, 'aci_exploration_inputs.mat');
paths.baseCache   = fullfile(epcapeDir, 'SW_trans_vs_CCN', 'output', 'epcape_1min_inputs.mat');
paths.ndropCache  = fullfile(epcapeDir, 'SW_trans_vs_CCN', 'output', "ndrop_1min_" + S.ndropQc + ".mat");
paths.ndropFolder = fullfile(dataDir, "arm", "epcndropmfrsrM1.c1");
paths.mfrsr       = fullfile(processed, "cod_mfrsr_M1_20230215_20240214.nc");
paths.met         = fullfile(processed, "met_M1_20230215_20240214.nc");
paths.products    = fullfile(processed, "Aerosol Quantification Products");
paths.psdFits     = fullfile(paths.products, "bb2743661p_32_1_PSD_fits.txt");
paths.sondeLaunch = fullfile(dataDir, "arm_subset", "pblh_sonde_M1");                % every radiosonde launch

paths.files.radflux      = fullfile(processed, "radflux_M1_20230215_20240214.nc");   % holds the longwave too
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

% the longwave, its clear-sky estimate, the surface air and the cloud-base temperature, as new columns of D
[D, lwQc] = add_longwave_columns(D, paths.files.radflux, S.lapseDecoupled_Kkm);

% the column of the CCN spectrum nearest the chosen supersaturation
ccnSetpoints_pct = H.Properties.UserData.ccnSetpoints_pct;
[~, ccnColumn] = min(abs(ccnSetpoints_pct - S.ccnSetpoint_pct));

% hourly means of the FM-120 while Mt. Soledad is in cloud
C = hourly_fm120_in_cloud(fm, H.time, D, 'CloudLwc_gm3', S.fmCloudLwc_gm3, 'MinIntervals', S.fmMinIntervals);
if S.fmExcludeRain
    C{C.rain, {'nd_cm3', 'lwc_gm3', 'ed_um'}} = NaN;
end

report = [sprintf("1-min grid: %s to %s (UTC), %d minutes", string(D.time(1)), string(D.time(end)), height(D))
          sprintf("LW down: %d of %d samples pass quality control (%.1f %%)", lwQc.n_kept, lwQc.n, 100 * lwQc.n_kept / lwQc.n)
          sprintf("   mean over the year: %.1f W m-2 measured, %.1f W m-2 estimated for clear sky", ...
                  mean(D.lw_Wm2, 'omitnan'), mean(D.lw_clear_Wm2, 'omitnan'))
          sprintf("CCN setpoint used: %.1f %% (column %d of the spectrum)", ccnSetpoints_pct(ccnColumn), ccnColumn)
          sprintf("Bootstrap: %d samples, seed %d, %g %% intervals", S.nBootstrap, S.rngSeed, S.confidence_pct)];
fprintf('%s\n', report);


%% The cloud-base temperature, and a check against the radiosondes
% A thick cloud emits at the temperature of its base, so an error of 1 K there costs about
% 1.2 $\mathrm{W\,m^{-2}}$ at the surface (with the coefficient fitted in Part 7). The
% soundings give it three times a day; I need it every minute.
% |cloud_base_temperature_K.m| estimates it from the surface temperature: the air cools at
% the dry adiabatic rate (9.8 $\mathrm{K\,km^{-1}}$) up to the lifting condensation level
% (LCL) or the cloud base, whichever is lower, and at 6.5 $\mathrm{K\,km^{-1}}$ between
% the LCL and a higher cloud base. The second number is my choice, for decoupled cloud,
% whose base sits above the LCL. The LCL comes from Romps (2017), as in the shortwave
% script.
%
% The check compares the estimate with the temperature that the radiosonde measured at the
% ceilometer cloud base, for every launch under low cloud.

% the lowest 3 km of every launch, and the surface measurements around each launch
SL = read_sonde_low_levels(paths.sondeLaunch, fullfile(outFolder, 'sonde_low_levels.mat'), S.rebuildSondeCache);
L  = launches_with_surface_data(SL, D, S.sondeHalfWindow_min);

% the estimate, from the median cloud base and LCL around the launch
L.estimate_temp_cb_K = cloud_base_temperature_K(L.temp_K, L.cbh_m, L.lcl_m, S.lapseDecoupled_Kkm);
L.dry_temp_cb_K      = L.temp_K - 9.81 / 1004 * L.cbh_m;                 % a dry adiabat all the way to the cloud base

lowCloudLaunch = L.cloud_fraction > 0.9 & L.cbh_m < 2000 & L.lwp_gm2 > 5 & ...
                 isfinite(L.sonde_temp_cb_K) & isfinite(L.estimate_temp_cb_K);
coupledLaunch  = L.cbh_m - L.lcl_m < S.maxCbhAboveLcl_m;

launchGroups = {lowCloudLaunch, lowCloudLaunch & coupledLaunch, lowCloudLaunch & ~coupledLaunch};
groupLabels  = ["all" "coupled" "decoupled"];
sondeTable   = table();
for gg = 1:3
    use = launchGroups{gg};
    difference    = L.sonde_temp_cb_K(use) - L.estimate_temp_cb_K(use);
    differenceDry = L.sonde_temp_cb_K(use) - L.dry_temp_cb_K(use);
    sondeTable = [sondeTable; table(groupLabels(gg), nnz(use), string(sprintf('%+.2f +/- %.2f', mean(difference), std(difference))), ...
        round(corr(L.sonde_temp_cb_K(use), L.estimate_temp_cb_K(use)), 3), string(sprintf('%+.2f +/- %.2f', mean(differenceDry), std(differenceDry))), ...
        'VariableNames', {'cloud', 'launches', 'sonde_minus_estimate_K', 'correlation', 'sonde_minus_dry_adiabat_K'})]; %#ok<AGROW>
end
show_table(sondeTable);

%%
% The estimate has no bias and scatters by 0.6 K, which is 0.8 $\mathrm{W\,m^{-2}}$ in the
% flux. A dry adiabat all the way to the cloud base would be too cold by 1.9 K for
% decoupled cloud. That matters here, because decoupled scenes have less aerosol at the
% surface (median CCN 222 $\mathrm{cm^{-3}}$, against 355 in coupled scenes), and the
% error would then look like an aerosol effect.

%% How good is the liquid water path of a thin cloud?
% The test needs clouds of 5 to 40 $\mathrm{g\,m^{-2}}$, where the microwave radiometer is
% least certain. Its error shows when there is no cloud: the true value is then zero.
% |lwp_error_clear_sky.m| averages the retrieval over cloud-free half-hours, as long as
% one scene.

lwpError = lwp_error_clear_sky(paths.files.mwrret2, D, S.averageWindow_min, 25, S.utcOffset_h);
fprintf('Liquid water path retrieved in %d cloud-free half-hours: mean %+.1f, median %+.1f, SD %.1f g m-2\n', ...
    lwpError.n_windows, lwpError.mean_gm2, lwpError.median_gm2, lwpError.sd_gm2);
fprintf('   SD of the daily means %.1f, SD within a day %.1f g m-2\n', lwpError.sd_between_days_gm2, lwpError.sd_within_days_gm2);

%%
% So a thin scene of 20 $\mathrm{g\,m^{-2}}$ carries a random error of about 7
% $\mathrm{g\,m^{-2}}$, a third of its value. For comparison, Shupe and Intrieri (2004)
% quote about 25 $\mathrm{g\,m^{-2}}$ for their radiometer. This error has two
% consequences: scenes below 5 $\mathrm{g\,m^{-2}}$ are left out, and any droplet property
% computed from this liquid water path is suspect in thin cloud (Part 9).

%% Part 4. Finding the cloud scenes, day and night
% |find_cloud_scenes_lw.m| tests every minute of the year. The filters are those of the
% shortwave script with three changes:
%
% * *No daylight needed.* Day and night are both kept.
% * *No lower limit for a single minute of liquid water path.* The retrieval error makes
% some minutes of a thin cloud negative. Dropping only those would push the mean of thin
% scenes up. The limit of 5 $\mathrm{g\,m^{-2}}$ applies to the mean of the scene.
% * *Overcast without the sun.* The shortwave script uses the sky cover of the MFRSR,
% which needs sunlight. Here the ceilometer has to see cloud in every minute of the
% surrounding hour (0.9 of them in the shortwave script). By day the MFRSR checks that
% this works: see the last line printed under "One row per cloud scene".

[pass, M, cascade] = find_cloud_scenes_lw(D, S);

shown = cascade(:, {'filter', 'description', 'hours_left', 'removed_pct'});
shown.hours_left  = round(shown.hours_left);
shown.removed_pct = round(shown.removed_pct, 1);
show_table(shown);

% how much of the low cloud can each kind of radiation use?
lowCloud = D.pier_cbh_m < S.maxCloudBase_m;                              % minutes with a low cloud base overhead
isNight  = D.cos_sza < 0;                                                % sun below the horizon
isDay    = D.cos_sza > cosd(S.daySzaMax_deg);                            % sun high enough for the shortwave script
fprintf('Low cloud over the Pier: %.0f h. Sun below the horizon %.0f %%, sun higher than %g deg %.0f %%\n', nnz(lowCloud) / 60, ...
    100 * mean(isNight(lowCloud)), 90 - S.daySzaMax_deg, 100 * mean(isDay(lowCloud)));

localMonth  = month(D.time + hours(S.utcOffset_h));
warmSeason  = localMonth >= 4 & localMonth <= 9 & isfinite(D.pier_cloud_frac);
fprintf('April to September, share of the time with low cloud: %.0f %% at night, %.0f %% with the sun up\n', ...
    100 * mean(lowCloud(warmSeason & isNight)), 100 * mean(lowCloud(warmSeason & ~isNight)));

%%
% *Is most of the cloud at night?* Lynn and I talked about this on 15 Dec. The year as a
% whole says about half: 51 % of the hours with low cloud have the sun below the horizon,
% about the share of the night in the year. In the warm half of the year low cloud is more
% frequent at night (73 % of the time, against 63 % by day), but those nights are short.
% What speaks for the longwave is another number. The shortwave analysis needs the sun
% higher than 10 degrees, and only 42 % of the low cloud qualifies.

%% One row per cloud scene
% The minutes that pass are averaged over 30-min windows (|build_scene_windows_lw.m|), as
% in the shortwave script. A window counts if at least half of its minutes pass. The
% hourly aerosol value goes to both windows of its hour. The scenes are then sorted into
% three classes of liquid water path: *thin* (5 to 40 $\mathrm{g\,m^{-2}}$), where the
% droplets can matter; *nearly black* (40 to 100); and *black* (100 to 300), the control
% group.

W = build_scene_windows_lw(D, pass, M, H, A, C, S);

% the CCN at the chosen supersaturation, as its own column
W.ccn_sel_cm3 = W.ccn_cm3(:, ccnColumn);

nScenes    = height(W);
allScenes  = true(nScenes, 1);
count_days = @(rows) numel(unique(W.block_day(rows)));

report = [sprintf("Cloud scenes: %d windows of %d min (%.0f h) on %d days", nScenes, S.averageWindow_min, nScenes * S.averageWindow_min / 60, count_days(allScenes))
          sprintf("  night / low sun / day         : %d / %d / %d scenes", nnz(W.is_night), nnz(~W.is_night & ~W.is_day), nnz(W.is_day))
          sprintf("  with Pier CCN at %.1f %%        : %4d scenes on %3d days", S.ccnSetpoint_pct, nnz(isfinite(W.ccn_sel_cm3)), count_days(isfinite(W.ccn_sel_cm3)))
          sprintf("  with accumulation-mode number : %4d scenes on %3d days", nnz(isfinite(W.nacc_cm3)), count_days(isfinite(W.nacc_cm3)))
          sprintf("  with the FM-120 in cloud      : %4d scenes on %3d days", nnz(isfinite(W.fm_nd_cm3)), count_days(isfinite(W.fm_nd_cm3)))
          sprintf("  with NDROP droplet number     : %4d scenes on %3d days (daytime only)", nnz(isfinite(W.nd_cm3)), count_days(isfinite(W.nd_cm3)))
          sprintf("  coupled / decoupled / unknown : %d / %d / %d scenes", nnz(W.coupled), nnz(W.decoupled), nnz(~W.coupled & ~W.decoupled))];
fprintf('%s\n', report);

% the class of liquid water path of every scene
nClasses = numel(S.lwpClassNames);
inClass  = false(nScenes, nClasses);
for cc = 1:nClasses
    inClass(:, cc) = W.lwp_gm2 > S.lwpClassEdges_gm2(cc) & W.lwp_gm2 <= S.lwpClassEdges_gm2(cc + 1);
    fprintf('  %-12s %3g-%3g g m-2      : %4d scenes on %3d days\n', S.lwpClassNames(cc), S.lwpClassEdges_gm2(cc), ...
        S.lwpClassEdges_gm2(cc + 1), nnz(inClass(:, cc)), count_days(inClass(:, cc)));
end
thin  = inClass(:, 1);
lnLwp = safe_log(W.lwp_gm2);

% the stand-in for an overcast sky, checked by day against the MFRSR sky cover
hasSkyCover = W.is_day & isfinite(W.sky_cover);
fprintf('MFRSR sky cover of at least 0.9: %.1f %% of %d daytime scenes, %.1f %% of the %d thin ones\n', ...
    100 * mean(W.sky_cover(hasSkyCover) >= 0.9), nnz(hasSkyCover), 100 * mean(W.sky_cover(hasSkyCover & thin) >= 0.9), nnz(hasSkyCover & thin));

%%
% *Figure 2. The cloud scenes.* (a) Hours of data left after each filter. (b) Scene hours
% per month, split into night, low sun and day. (c) Scene hours in each class of liquid
% water path, with the same split.

fig2 = fullfile(outFolder, 'lw_fig2_scene_inventory.png');
plot_lw_scene_inventory(cascade, W, S.lwpClassEdges_gm2, S.lwpClassNames, S, style, fig2);
show_saved_png(fig2);


%% Part 5. What the cloud scenes look like
% *Figure 3. Distributions of the main variables over all scenes.*

clear panels
panels(1).values = W.lw_Wm2;              panels(1).label = 'LW down (W m^{-2})';                       panels(1).log_scale = false;
panels(2).values = W.lwp_gm2;             panels(2).label = 'Liquid water path (g m^{-2})';             panels(2).log_scale = true;
panels(3).values = W.temp_K;              panels(3).label = 'Surface air temperature (K)';              panels(3).log_scale = false;
panels(4).values = W.cloud_base_temp_K;   panels(4).label = 'Cloud-base temperature (K)';               panels(4).log_scale = false;
panels(5).values = W.vapor_pressure_hPa;  panels(5).label = 'Surface vapor pressure (hPa)';             panels(5).log_scale = false;
panels(6).values = W.cbh_m;               panels(6).label = 'Cloud-base height (m)';                    panels(6).log_scale = false;
panels(7).values = W.ccn_sel_cm3;         panels(7).label = sprintf('CCN at %.1f %% (cm^{-3})', S.ccnSetpoint_pct);   panels(7).log_scale = true;
panels(8).values = W.nacc_cm3;            panels(8).label = 'Accumulation-mode number (cm^{-3})';       panels(8).log_scale = true;

fig3 = fullfile(outFolder, 'lw_fig3_scene_distributions.png');
plot_scene_distributions(panels, style, fig3);
show_saved_png(fig3);

%%
% Before any model, the Spearman rank correlation of every variable with LW down, and with
% the CCN:

namesToTest  = ["temp_K" "cloud_base_temp_K" "vapor_pressure_hPa" "cbh_m" "lwp_gm2" "ccn_sel_cm3" "nacc_cm3" "nait_cm3"];
labelsToTest = ["surface air temperature" "cloud-base temperature" "surface vapor pressure" "cloud-base height" "liquid water path" ...
                "CCN at " + S.ccnSetpoint_pct + " %" "accumulation-mode number" "Aitken-mode number"];

rankCorr = table();
for vv = 1:numel(namesToTest)
    x = W.(namesToTest(vv));
    bothLw  = isfinite(x) & isfinite(W.lw_Wm2);
    bothCcn = isfinite(x) & isfinite(W.ccn_sel_cm3);
    rankCorr = [rankCorr; table(labelsToTest(vv), round(corr(W.lw_Wm2(bothLw), x(bothLw), 'Type', 'Spearman'), 2), ...
        round(corr(W.ccn_sel_cm3(bothCcn), x(bothCcn), 'Type', 'Spearman'), 2), nnz(bothLw), ...
        'VariableNames', {'variable', 'with_LW_down', 'with_CCN', 'n_scenes'})]; %#ok<AGROW>
end
show_table(rankCorr);

%%
% Two things stand out. LW down follows the temperature and the humidity of the air
% closely, and the liquid water path not at all, as expected when most clouds are black.
% And the CCN is correlated with the same temperatures and humidity: scenes with more CCN
% have warmer, lower cloud bases and moister air. So LW down and CCN must be correlated,
% whether or not the droplets play a role.

%% Part 6. How large a signal to expect
% This part uses libRadtran (Emde et al. 2016) to calculate what Part 1 estimated, with
% the absorption by gases and droplets resolved in wavelength. Everything in it is
% *simulated* except the pyrgeometer values in the comparison at the end.
%
% *The model atmosphere* (|low_cloud_sounding.m|) has a well-mixed layer below the cloud,
% a moist adiabatic cloud layer, an inversion of 11 K, and dry air above. Its numbers are
% set in Part 2, close to the median of the radiosondes launched under low cloud. The
% table compares the two. They differ in the inversion layer (800 m), because the
% inversion sits at a different height in every sounding and the median smears it out.

% the model atmosphere, and the condensation rate c_w at the model cloud base
snd = low_cloud_sounding(P);
cloudBasePressure_hPa = interp1(snd.z_m, snd.p_hPa, P.cloudBase_m);
R.cw_gm4 = adiabatic_lwc_lapse_rate(snd.cloudBaseTemp_K, cloudBasePressure_hPa);             % g m-4

typicalAtmosphere = fullfile(outFolder, 'lw_typical_atmosphere.dat');
write_uvspec_atmosphere_file(snd, R.templateFile, R.co2_ppm, typicalAtmosphere);

% compare it with the median of the launches under low cloud, level by level
saturation_hPa = @(T_K) 6.112 * exp(17.67 * (T_K - 273.15) ./ (T_K - 29.65));               % Bolton (1980)
checkHeights_m = [0 100 200 400 800 1500 3000];
onGrid = arrayfun(@(z) find(SL.z_m == z), checkHeights_m);

fprintf('Model atmosphere against the median of the %d launches under low cloud\n', nnz(lowCloudLaunch));
fprintf('   height (m)        '); fprintf('%8d', checkHeights_m); fprintf('\n');
fprintf('   T model (K)       '); fprintf('%8.1f', interp1(snd.z_m, snd.temp_K, checkHeights_m)); fprintf('\n');
fprintf('   T launches (K)    '); fprintf('%8.1f', median(SL.temp_K(onGrid, lowCloudLaunch), 2, 'omitnan')); fprintf('\n');
fprintf('   RH model (%%)      '); fprintf('%8.0f', 100 * interp1(snd.z_m, snd.e_hPa ./ saturation_hPa(snd.temp_K), checkHeights_m)); fprintf('\n');
fprintf('   RH launches (%%)   '); fprintf('%8.0f', median(SL.rh_pct(onGrid, lowCloudLaunch), 2, 'omitnan')); fprintf('\n');
fprintf('   precipitable water    : model %.1f mm, launches %.1f mm\n', snd.pwv_mm, median(L.pwv_mm(lowCloudLaunch), 'omitnan'));
fprintf('   cloud-base temperature: model %.1f K, launches %.1f K\n', snd.cloudBaseTemp_K, median(L.sonde_temp_cb_K(lowCloudLaunch), 'omitnan'));

%%
% *The calculation* (|libradtran_lw_downwelling.m|): thermal emission from 2.5 to 100 µm,
% with REPTRAN gas absorption (Gasteiger et al. 2014), the DISORT solver with 16 streams,
% and Mie optics for the droplets. The cloud is adiabatic in shape: the liquid water
% content rises linearly with height at 0.8 of the adiabatic rate, and the droplet number
% is the same at every height (Grosvenor et al. 2018, Sec. 2.2). The grid spans liquid
% water paths from 2 to 300 $\mathrm{g\,m^{-2}}$ and droplet numbers from 25 to 800
% $\mathrm{cm^{-3}}$.

% ----- the main grid: liquid water path x droplet number, plus one clear-sky run -----
[gridLwp, gridNd] = ndgrid(R.lwpGrid_gm2, R.ndGrid_cm3);
nGrid = numel(gridLwp);

gridCases = table([gridLwp(:); 0], [gridNd(:); 0], repmat(P.cloudBase_m / 1000, nGrid + 1, 1), ...
    repmat(string(typicalAtmosphere), nGrid + 1, 1), 'VariableNames', {'lwp_gm2', 'nd_cm3', 'cloudBase_km', 'atmosphereFile'});

[gridCases, gridInfo] = libradtran_lw_downwelling(gridCases, R, 'grid');
if gridInfo.from_cache, howRun = 'read from the cache'; else, howRun = 'calculated now'; end
fprintf('%d libRadtran runs %s (computed %s, %.0f s)\n', gridInfo.n_runs, howRun, gridInfo.computed, gridInfo.seconds);

% the model clouds: an adiabatic cloud of 70 g m-2 with 200 drops per cm3 should be 200 to 300 m deep
example = adiabatic_cloud_profile(70, 200, P.cloudBase_m / 1000, R.fad * R.cw_gm4, R.k, R.nCloudLayers, R.reLimits_um);
fprintf('Example, LWP 70 g m-2 and N_d 200 cm-3: c_w = %.2e g m-4, %.0f m deep, r_e = %.1f um at the top\n', ...
    R.cw_gm4, example.thickness_m, example.re_top_um);

lwGrid_Wm2    = reshape(gridCases.lw_down_Wm2(1:nGrid), size(gridLwp));          % rows: LWP, columns: N_d
modelClear_Wm2 = gridCases.lw_down_Wm2(end);                                      % no cloud
modelBlack_Wm2 = mean(lwGrid_Wm2(R.lwpGrid_gm2 >= 200, :), 'all');                % a black cloud
modelBlackEffect_Wm2 = modelBlack_Wm2 - modelClear_Wm2;

% effective emissivity of the model clouds, and the change of LW down per unit ln(N_d) at fixed LWP
modelEmissivity = (lwGrid_Wm2 - modelClear_Wm2) / modelBlackEffect_Wm2;
column = @(nd_cm3) find(R.ndGrid_cm3 == nd_cm3);
slopeGrid_Wm2   = diff(lwGrid_Wm2, 1, 2) ./ diff(log(R.ndGrid_cm3));              % between neighboring droplet numbers
slopeMid_Wm2    = (lwGrid_Wm2(:, column(400)) - lwGrid_Wm2(:, column(100))) / log(400 / 100);       % centered on 200 cm-3

fprintf('Model LW down: clear sky %.1f, black cloud %.1f, difference %.1f W m-2\n', modelClear_Wm2, modelBlack_Wm2, modelBlackEffect_Wm2);
disp(table(R.lwpGrid_gm2', round(modelEmissivity(:, column(50)), 3), round(modelEmissivity(:, column(200)), 3), ...
    round(modelEmissivity(:, column(800)), 3), round(slopeMid_Wm2, 2), 'VariableNames', ...
    {'LWP_gm2', 'emissivity_Nd50', 'emissivity_Nd200', 'emissivity_Nd800', 'dLW_dlnNd_Wm2'}));

% the flux absorption coefficient a0 of emissivity = 1 - exp(-a0 LWP), from the model clouds with 200 drops per cm3
fitRows = R.lwpGrid_gm2 >= 5 & R.lwpGrid_gm2 <= 25;
a0_m2g  = -log(1 - modelEmissivity(fitRows, column(200))) ./ R.lwpGrid_gm2(fitRows)';
fprintf('a0 = -ln(1 - emissivity) / LWP: %.3f to %.3f m2 g-1 for LWP 5-25 g m-2 and N_d = 200 cm-3\n', min(a0_m2g), max(a0_m2g));
a0_m2g = mean(a0_m2g);

%%
% The last column is the signal: the change of LW down per unit of $\ln N_d$ at a fixed
% liquid water path. It peaks at 3 $\mathrm{W\,m^{-2}}$ near 8 $\mathrm{g\,m^{-2}}$, falls
% to 0.7 at 40 $\mathrm{g\,m^{-2}}$ and is nearly gone above 75. Both the place and the
% shape are those of the simple formula in Part 1.
%
% *How much do the assumptions matter?* The same signal, recalculated with one assumption
% changed at a time:

% ----- how much the assumptions matter: the signal at three liquid water paths, one assumption changed at a time -----
P200 = P;  P200.cloudBase_m = 200;  P200.inversionBase_m = 500;                   % a lower and a higher cloud, 300 m deep as before
P800 = P;  P800.cloudBase_m = 800;  P800.inversionBase_m = 1100;
atmosphere200 = fullfile(outFolder, 'lw_atmosphere_base200.dat');
atmosphere800 = fullfile(outFolder, 'lw_atmosphere_base800.dat');
write_uvspec_atmosphere_file(low_cloud_sounding(P200), R.templateFile, R.co2_ppm, atmosphere200);
write_uvspec_atmosphere_file(low_cloud_sounding(P800), R.templateFile, R.co2_ppm, atmosphere800);

variantNames = ["as in the grid" "finer gas bands (REPTRAN medium)" "32 streams" "adiabatic fraction 0.6" "adiabatic fraction 1.0" ...
                "cloud base at 200 m" "cloud base at 800 m"];
% (The droplet parameterization of Hu and Stamnes 1993 is not among them: with it uvspec stops with an
% error between 4 and 8 um and beyond 30 um.)
lwpTest_gm2 = [10 20 40];
ndTest_cm3  = [100 400];

sensitivityCases = table();
for vv = 1:numel(variantNames)
    [lwpV, ndV] = ndgrid(lwpTest_gm2, ndTest_cm3);
    T = table(repmat(vv, numel(lwpV), 1), lwpV(:), ndV(:), 'VariableNames', {'variant', 'lwp_gm2', 'nd_cm3'});
    T.cloudBase_km(:)   = P.cloudBase_m / 1000;
    T.atmosphereFile(:) = string(typicalAtmosphere);
    T.gasModel(:)       = string(R.gasModel);
    T.nStreams(:)       = R.nStreams;
    T.fad(:)            = R.fad;
    switch vv
        case 2, T.gasModel(:) = "reptran medium";
        case 3, T.nStreams(:) = 32;
        case 4, T.fad(:)      = 0.6;
        case 5, T.fad(:)      = 1.0;
        case 6, T.cloudBase_km(:) = 0.2;  T.atmosphereFile(:) = string(atmosphere200);
        case 7, T.cloudBase_km(:) = 0.8;  T.atmosphereFile(:) = string(atmosphere800);
    end
    sensitivityCases = [sensitivityCases; T]; %#ok<AGROW>
end
sensitivityCases = libradtran_lw_downwelling(sensitivityCases, R, 'sensitivity');

lwV = reshape(sensitivityCases.lw_down_Wm2, numel(lwpTest_gm2), numel(ndTest_cm3), numel(variantNames));
slopeV = squeeze(lwV(:, 2, :) - lwV(:, 1, :)) / log(ndTest_cm3(2) / ndTest_cm3(1));          % LWP x variant
fprintf('Change of LW down per unit ln(N_d), in W m-2, at three liquid water paths in g m-2\n');
show_table(table(variantNames', round(slopeV(1, :)', 2), round(slopeV(2, :)', 2), round(slopeV(3, :)', 2), ...
    'VariableNames', {'assumption', 'LWP_10', 'LWP_20', 'LWP_40'}));

%%
% By less than 10 %. The depth of the cloud, its height and the numerics do not matter for
% the argument.
%
% *Does the model reproduce the pyrgeometer?* For every radiosonde launched under a black
% cloud or under a clear sky, |sonde_lw_closure.m| puts the measured profile into
% libRadtran and compares the calculated LW down with the measured one. The droplet number
% (200 $\mathrm{cm^{-3}}$) does not matter for a black cloud.

hasLaunchLw  = isfinite(L.lw_Wm2) & isfinite(L.temp_K) & isfinite(L.vapor_pressure_hPa);
blackLaunch  = hasLaunchLw & L.cloud_fraction > 0.95 & L.lwp_gm2 >= 100 & L.lwp_gm2 < 300 & L.cbh_m > 60 & L.cbh_m < 1500;
clearLaunch  = hasLaunchLw & L.cloud_fraction == 0 & L.clear_share == 1;
useLaunch    = blackLaunch | clearLaunch;

closure = L(useLaunch, :);
closure.is_cloud = blackLaunch(useLaunch);
[closure.model_Wm2, closureInfo] = sonde_lw_closure(closure, closure.is_cloud, R.closureNd_cm3, R, "closure");
closure.pyrgeometer_Wm2 = closure.lw_Wm2;

closureTable = table();
for cloudy = [true false]
    use = closure.is_cloud == cloudy;
    difference = closure.model_Wm2(use) - closure.pyrgeometer_Wm2(use);
    night      = closure.is_night(use);
    if cloudy, sky = "black cloud"; else, sky = "clear sky"; end
    closureTable = [closureTable; table(sky, nnz(use), round(mean(difference), 1), round(median(difference), 1), round(std(difference), 1), ...
        round(mean(difference(night)), 1), round(mean(difference(~night)), 1), 'VariableNames', ...
        {'sky', 'launches', 'mean', 'median', 'SD', 'mean_at_night', 'mean_by_day'})]; %#ok<AGROW>
end
fprintf('LW down at the surface, libRadtran minus pyrgeometer (W m-2)\n');
show_table(closureTable);

%%
% Under black cloud the model is 2 $\mathrm{W\,m^{-2}}$ lower than the pyrgeometer, with a
% scatter of 2 $\mathrm{W\,m^{-2}}$. That is half a percent of the flux, and the
% uncertainty of a pyrgeometer is larger (Lubin and Vogelmann 2006 give 5 % for theirs).
% So a cloud of more than 100 $\mathrm{g\,m^{-2}}$ over the Pier emits like a blackbody at
% the temperature of its base, to within the accuracy of this comparison. Under a clear
% sky the model is 6 $\mathrm{W\,m^{-2}}$ lower, and I have not found out why. "Clear"
% means no cloud at the ceilometer and clear by the RADFLUX test; thin high cloud that
% both miss would act in this direction (my guess). Neither offset touches the aerosol
% test, which uses differences between scenes.
%
% *And compared with the shortwave?* The shortwave grid of
% |aci_expected_signal_libradtran| gives the change of the downwelling shortwave for the
% same step in droplet number. Averaged over every minute of the year, night included:

% ----- the shortwave response of the same clouds, as a 24-h mean over the year -----
% d(SW down)/d ln(N_d) at fixed LWP, from the grid of aci_expected_signal_libradtran, centered on 200 drops per cm3
swFile = fullfile(cacheFolder, 'libradtran_grid_reptran_mie.mat');
sw = load(swFile, 'cases');
sw = sw.cases;
swLwp_gm2 = unique(sw.lwp_gm2);
swSza_deg = unique(sw.sza_deg);
swSlope_Wm2 = nan(numel(swLwp_gm2), numel(swSza_deg));
for ii = 1:numel(swLwp_gm2)
    for jj = 1:numel(swSza_deg)
        here_ij = sw.lwp_gm2 == swLwp_gm2(ii) & sw.sza_deg == swSza_deg(jj);
        swSlope_Wm2(ii, jj) = (sw.sw_down_Wm2(here_ij & sw.nd_cm3 == 400) - sw.sw_down_Wm2(here_ij & sw.nd_cm3 == 100)) / log(400 / 100);
    end
end

% average over every minute of the year: zero at night, interpolated in the cosine of the solar zenith angle by day
mu0Grid = [cosd(swSza_deg); 0];
swMean24_Wm2 = nan(numel(swLwp_gm2), 1);
for ii = 1:numel(swLwp_gm2)
    swMean24_Wm2(ii) = mean(interp1(mu0Grid, [swSlope_Wm2(ii, :)'; 0], max(D.cos_sza, 0)), 'omitnan');
end
lwAtSwLwp_Wm2 = interp1(log(R.lwpGrid_gm2), slopeMid_Wm2, log(min(swLwp_gm2, max(R.lwpGrid_gm2))), 'pchip');

disp(table(swLwp_gm2, round(swMean24_Wm2, 1), round(lwAtSwLwp_Wm2, 2), round(-swMean24_Wm2 ./ lwAtSwLwp_Wm2), ...
    'VariableNames', {'LWP_gm2', 'SW_down_per_unit_lnNd_Wm2', 'LW_down_per_unit_lnNd_Wm2', 'ratio'}));

%%
% Per unit of $\ln N_d$ the shortwave loses 25 $\mathrm{W\,m^{-2}}$ at 70
% $\mathrm{g\,m^{-2}}$, where the longwave gains 0.2. Even at 15 $\mathrm{g\,m^{-2}}$ the
% shortwave effect is nine times as large. At La Jolla, the longwave effect of the
% droplets can soften the dimming a little, but not cancel it. Over the Arctic Ocean, with
% no sun for months and a bright surface, this balance is different (Shupe and Intrieri
% 2004).
%
% *Figure 4. The signal to expect, and the closure of the model.* (a) Change of LW down
% when the droplet number doubles, per unit of $\ln N_d$, for three starting values; the
% histogram shows where the scenes are. (b) The longwave next to the shortwave effect, as
% means over 24 hours and the year. (c) LW down calculated with libRadtran from the
% radiosondes minus the pyrgeometer, against the measured value.

clear signal
signal.lwp_gm2    = logspace(log10(min(R.lwpGrid_gm2)), log10(max(R.lwpGrid_gm2)), 200)';
shownColumns      = [find(R.ndGrid_cm3 == 25), find(R.ndGrid_cm3 == 100), find(R.ndGrid_cm3 == 400)];       % from these N_d to twice as many
signal.slope_Wm2  = interp1(log(R.lwpGrid_gm2), slopeGrid_Wm2(:, shownColumns), log(signal.lwp_gm2), 'pchip');
signal.nd_labels  = compose('N_d %d \\rightarrow %d cm^{-3}', [R.ndGrid_cm3(shownColumns)', R.ndGrid_cm3(shownColumns + 1)']);
signal.scene_lwp_gm2 = W.lwp_gm2;
signal.sw_lwp_gm2    = swLwp_gm2;
signal.sw_slope_Wm2  = swMean24_Wm2;
signal.lw_slope_Wm2  = lwAtSwLwp_Wm2;

fig4 = fullfile(outFolder, 'lw_fig4_expected_signal.png');
plot_lw_expected_signal(signal, closure, style, fig4);
show_saved_png(fig4);


%% Part 7. How black are the clouds?
% A cloud is black for the pyrgeometer when more water no longer raises LW down. This part
% measures where that happens at EPCAPE, and how far the other clouds are from it.
%
% *The longwave of a black cloud.* For the scenes above 100 $\mathrm{g\,m^{-2}}$, LW down
% is fitted to the four things that set the flux under a black cloud: the temperature of
% the surface air, the temperature at cloud base, the vapor pressure and the sun. The two
% temperatures enter as $\sigma T^4$. The same formula then gives, for every scene, the
% flux it would have if its cloud were black.

% ----- the four things that set the longwave of a black cloud -----
% as departures from their mean over the scenes: that changes the intercept of a fit and nothing else, and
% it keeps the matrices of the bootstrap well conditioned
departure  = @(X) X - mean(X, 1, 'omitnan');
stateNames = ["air temperature" "cloud-base temperature" "water vapor" "sun"];
state      = departure([W.bb_air_Wm2, W.bb_cloud_Wm2, W.vapor_pressure_hPa, W.mu0_day]);
black      = inClass(:, nClasses);

fitBlack = fit_linear_model_block_bootstrap(W.lw_Wm2, state, W.block_day, 'Names', stateNames, 'Rows', black, bootOptions{:});

fprintf('Black clouds (LWP %g-%g g m-2): %d scenes on %d days, R^2 = %.3f, scatter %.2f W m-2\n', ...
    S.lwpClassEdges_gm2(end - 1:end), fitBlack.n, fitBlack.n_blocks, fitBlack.r2, fitBlack.rmse);
coefficientUnits = ["W m-2 per W m-2 of sigma T^4" "W m-2 per W m-2 of sigma T^4" "W m-2 per hPa" "W m-2 from the horizon to the zenith"];
for vv = 1:numel(stateNames)
    [b, ci] = fit_coefficient(fitBlack, stateNames(vv));
    fprintf('   %-24s %+.3f [%+.3f, %+.3f] %s\n', stateNames(vv), b, ci, coefficientUnits(vv));
end
blackResidual = fitBlack.residual(fitBlack.used);
fprintf('   robust scatter (1.48 x median absolute deviation) %.2f W m-2\n', 1.4826 * median(abs(blackResidual - median(blackResidual))));

% ----- are these clouds really black? if not, more water would make them emit more -----
fitBlackWater = fit_linear_model_block_bootstrap(W.lw_Wm2, [state, lnLwp], W.block_day, 'Names', [stateNames "ln LWP"], 'Rows', black, bootOptions{:});
[b, ci]   = fit_coefficient(fitBlackWater, "ln LWP");
waterSpan = log(S.lwpClassEdges_gm2(end) / S.lwpClassEdges_gm2(end - 1));
fprintf('Three times the water (from %g to %g g m-2), all else equal: LW down %+.1f [%+.1f, %+.1f] W m-2\n', ...
    S.lwpClassEdges_gm2(end - 1:end), b * waterSpan, ci * waterSpan);

% ----- the same formula for every scene: the flux it would have if its cloud were black -----
W.lw_black_Wm2     = fitBlack.beta(1) + state * fitBlack.beta(2:end);
W.black_effect_Wm2 = W.lw_black_Wm2 - W.lw_clear_Wm2;                             % F_blk - F_clr
W.deficit_Wm2      = W.lw_Wm2 - W.lw_black_Wm2;                                   % how far the scene is from black (negative)
W.emissivity       = 1 + W.deficit_Wm2 ./ W.black_effect_Wm2;                     % (F - F_clr) / (F_blk - F_clr)
fprintf('Longwave effect of a black cloud, F_blk - F_clr: %.1f +/- %.1f W m-2 over the scenes\n', ...
    mean(W.black_effect_Wm2, 'omitnan'), std(W.black_effect_Wm2, 'omitnan'));

%%
% Four numbers explain 99 % of the variance of LW down under thick cloud, and the scatter
% is 1.1 $\mathrm{W\,m^{-2}}$. The air temperature counts more than the cloud-base
% temperature because the moist air below the cloud supplies most of the flux outside the
% atmospheric window (my inference).
%
% The line about three times the water tests the word "black". If a cloud of 100
% $\mathrm{g\,m^{-2}}$ still let some of the cold sky through, a cloud of 300 would send
% more to the surface. At the same temperatures and humidity it sends 0.6 [0.3, 1.0]
% $\mathrm{W\,m^{-2}}$ more. That is 1 % of the 68 $\mathrm{W\,m^{-2}}$ that a black cloud
% adds to the clear sky.
%
% *The effective emissivity of every scene* (Part 1) is compared with libRadtran at the
% same liquid water path, for 200 droplets per $\mathrm{cm^3}$. The last model column
% averages the model over the single minutes of a scene. It is lower because the
% emissivity curve bends: the thin parts of a patchy cloud lose more than the thick parts
% gain.

% ----- emissivity of the scenes in bins of liquid water path, next to the model -----
% the model at the scene-mean LWP, and the model averaged over the single minutes of the scene. The second one
% is smaller, because the emissivity curve bends: the thin parts of a cloud lose more than the thick parts gain
modelOfLwp = @(lwp_gm2) interp1([0, R.lwpGrid_gm2], [0; modelEmissivity(:, column(200))], min(max(lwp_gm2, 0), max(R.lwpGrid_gm2)), 'pchip');

windowNumber = floor(minutes(D.time - D.time(1)) / S.averageWindow_min + 1e-9) + 1;
passRow      = pass & isfinite(D.lwp_gm2);
minuteMean   = accumarray(windowNumber(passRow), modelOfLwp(D.lwp_gm2(passRow)), [max(windowNumber) 1], @mean, NaN);
sceneNumber  = floor(minutes(W.time - D.time(1)) / S.averageWindow_min + 1e-9) + 1;
W.emissivity_model         = modelOfLwp(W.lwp_gm2);
W.emissivity_model_minutes = minuteMean(sceneNumber);

emissivityEdges_gm2 = [5 10 15 20 25 30 40 50 75 100 150 300];
nBins = numel(emissivityEdges_gm2) - 1;
emissivityTable = table();
for bb = 1:nBins
    inBin = W.lwp_gm2 > emissivityEdges_gm2(bb) & W.lwp_gm2 <= emissivityEdges_gm2(bb + 1) & isfinite(W.emissivity);
    emissivityTable = [emissivityTable; table(string(sprintf('%g-%g', emissivityEdges_gm2(bb), emissivityEdges_gm2(bb + 1))), nnz(inBin), ...
        round(median(W.emissivity(inBin)), 3), round(median(W.emissivity_model(inBin)), 3), round(median(W.emissivity_model_minutes(inBin)), 3), ...
        round(median(W.deficit_Wm2(inBin)), 1), 'VariableNames', ...
        {'LWP_gm2', 'n_scenes', 'measured', 'model_mean_LWP', 'model_by_minute', 'below_black_Wm2'})]; %#ok<AGROW>
end
show_table(emissivityTable);
fprintf('Scenes with an emissivity below 0.95: %.0f %%;  scenes thinner than 50 g m-2: %.0f %%\n', ...
    100 * mean(W.emissivity(isfinite(W.emissivity)) < 0.95), 100 * mean(W.lwp_gm2 < 50));

%%
% *Figure 5. Where the clouds turn black.* (a) Measured LW down against the flux of a
% black cloud at the same temperatures and humidity. Thick clouds lie on the line, thin
% clouds fall below it. The small group above the line near 413 $\mathrm{W\,m^{-2}}$ is a
% single day, 1 Sep 2023, with the cloud base at 1235 m. (b) Effective emissivity against
% the liquid water path: scenes (gray), their medians and middle 50 % (black), and
% libRadtran for three droplet numbers (blue).

clear rt
rt.lwp_gm2    = R.lwpGrid_gm2';
rt.nd_cm3     = [50 200 800];
rt.emissivity = modelEmissivity(:, [column(50), column(200), column(800)]);

fig5 = fullfile(outFolder, 'lw_fig5_emissivity.png');
plot_emissivity_vs_lwp(W, rt, S.lwpClassEdges_gm2, S.lwpClassNames, style, fig5);
show_saved_png(fig5);

%%
% *What this says about thick clouds.* On 15 Dec I doubted that clouds become blackbodies
% above some liquid water path. For LW down at the Pier they do. The emissivity reaches
% 0.95 at about 35 $\mathrm{g\,m^{-2}}$, 0.99 at about 60, and 1.00 above 100. The value
% of 1 is built into the definition, but three results are not: the emissivity stops
% rising, three times the water adds only 0.6 $\mathrm{W\,m^{-2}}$, and the soundings with
% libRadtran give the flux of a black cloud to within about 2 $\mathrm{W\,m^{-2}}$ (Part
% 6). The droplets of a thick cloud therefore leave no mark on LW down that these data
% could show. What can still change it is the temperature of the cloud base, holes in the
% cloud, and how long the cloud lasts.
%
% *And about the others.* A quarter of the scenes have an emissivity below 0.95. Between
% 10 and 40 $\mathrm{g\,m^{-2}}$ the measured emissivity is 0.02 to 0.05 lower than the
% model's at the mean liquid water path. The minute-by-minute column explains a third of
% this gap or more. The rest may be the error of the liquid water path, which flattens the
% curve, and gaps too small or too short for the radiometer (my inference).

%% Part 8. Does the longwave respond to the aerosol?
% *What to expect.* The model slope of Part 6, taken at the liquid water path of every
% scene and multiplied by $ACI_N$ = 0.36. That is the slope of the droplet number on the
% accumulation-mode number which the shortwave script found with the FM-120.

% ----- the signal to expect in the scenes themselves -----
% the model slope at the LWP of every scene, scaled with the scene's own black-cloud effect
slopeOfLwp = @(lwp_gm2) interp1(log(R.lwpGrid_gm2), slopeMid_Wm2, log(min(max(lwp_gm2, min(R.lwpGrid_gm2)), max(R.lwpGrid_gm2))), 'pchip');
W.slope_model_Wm2 = slopeOfLwp(W.lwp_gm2) .* W.black_effect_Wm2 / modelBlackEffect_Wm2;       % W m-2 per unit ln(N_d)

expectedSlope_Wm2 = nan(nClasses, 1);
for cc = 1:nClasses
    expectedSlope_Wm2(cc) = mean(W.slope_model_Wm2(inClass(:, cc)), 'omitnan');
end
expectedAll_Wm2 = mean(W.slope_model_Wm2, 'omitnan');

slopes_Wm2 = [expectedSlope_Wm2; expectedAll_Wm2];
fprintf('Expected change of LW down (W m-2), with ACI_N = %.2f in the last two columns\n', S.aciN);
show_table(table([S.lwpClassNames(:); "all scenes"], round(slopes_Wm2, 2), round(S.aciN * slopes_Wm2, 2), round(S.aciN * slopes_Wm2 * log(2), 2), ...
    'VariableNames', {'cloud', 'per_unit_ln_Nd', 'per_unit_ln_aerosol', 'per_doubling_of_aerosol'}));

%%
% So a thin cloud should send about 0.6 $\mathrm{W\,m^{-2}}$ more for every unit of
% ln(aerosol), 0.4 when the aerosol doubles. A black cloud should not respond.

%% First with nothing held fixed
% The slope of LW down on ln(aerosol), for all scenes together. The formula of Part 7
% splits LW down into one part for each temperature, one for the water vapor and one for
% the sun, plus what the scene lacks to a black cloud (the emissivity part). The slopes of
% the parts add up to the slope of the whole, because a least-squares slope is linear in
% the response (my derivation).

% ----- the three aerosol measures -----
clear measure
measure(1) = struct('name', char(compose('CCN at %.1f %%', S.ccnSetpoint_pct)), 'short', 'CCN',   'tex', 'CCN',     'values', W.ccn_sel_cm3);
measure(2) = struct('name', 'accumulation-mode number',                        'short', 'N_acc', 'tex', 'N_{acc}', 'values', W.nacc_cm3);
measure(3) = struct('name', 'Aitken-mode number',                              'short', 'N_ait', 'tex', 'N_{ait}', 'values', W.nait_cm3);
nMeasures  = numel(measure);

% LW down = constant + (one part per state variable of the black cloud) + (what the scene lacks to a black cloud)
partNames    = ["LW down, nothing held fixed" "... part from the air temperature" "... part from the cloud-base temperature" ...
                "... part from the water vapor" "... part from the sun" "... part from the emissivity"];
partResponse = [W.lw_Wm2, state .* fitBlack.beta(2:end)', W.deficit_Wm2];

rawRows = table();
for mm = 1:nMeasures
    lnAerosol = safe_log(measure(mm).values);
    used = isfinite(lnAerosol) & all(isfinite(partResponse), 2);
    for pp = 1:numel(partNames)
        fitPart = fit_linear_model_block_bootstrap(partResponse(:, pp), lnAerosol, W.block_day, 'Names', "ln aerosol", 'Rows', used, bootOptions{:});
        rawRows = add_summary_row(rawRows, string(measure(mm).tex), partNames(pp), fitPart, "ln aerosol");
    end
    % the same raw slope from the changes within each day only
    withinDay = split_within_between([W.lw_Wm2, lnAerosol], W.block_day, used, S.minScenesPerDay);
    fitPart   = fit_linear_model_block_bootstrap(withinDay(:, 1), withinDay(:, 2), W.block_day, 'Names', "ln aerosol", bootOptions{:});
    rawRows   = add_summary_row(rawRows, string(measure(mm).tex), "LW down, changes within a day only", fitPart, "ln aerosol");
    thisRow   = rawRows.section == measure(mm).tex;
    total     = rawRows.estimate(thisRow & rawRows.label == partNames(1));
    parts     = sum(rawRows.estimate(thisRow & startsWith(rawRows.label, "...")));
    fprintf('%-25s %+6.2f W m-2 per unit ln(aerosol), sum of the five parts %+6.2f\n', measure(mm).name, total, parts);
end

%%
% *Figure 6. The raw association, and the parts it is made of.* Change of LW down per unit
% of ln(aerosol) with nothing held fixed, then the part that comes with each variable,
% then the change within single days. Bars: 95 % intervals.

opt = struct();
opt.x_label    = 'Change of LW down per unit ln(aerosol) (W m^{-2})';
opt.band       = [];
opt.band_label = '';
opt.x_limits   = [-8 20];
opt.title      = 'The raw association, and the parts it is made of';

fig6 = fullfile(outFolder, 'lw_fig6_raw_association.png');
plot_response_summary(rawRows, opt, style, fig6);
show_saved_png(fig6);

%%
% Scenes with more CCN receive more longwave: 12.5 [8.4, 16.3] $\mathrm{W\,m^{-2}}$ per
% unit of ln(CCN). That is eight times what the droplets of a thin cloud could do if their
% number were proportional to the CCN. Nearly all of it comes with warmer air, warmer
% cloud bases and more water vapor. The emissivity part, the only one in which the
% droplets could show, is negative for CCN (-1.0 [-2.0, -0.2]), because scenes with more
% CCN hold less water. For the accumulation mode the total is 5.5 [1.1, 9.5] and the
% emissivity part 0.9 [0.2, 1.7].
%
% *How the weather goes with the aerosol.*

% ----- how the weather of the scenes differs with the aerosol: all scenes, and changes within a day only -----
weatherNames = ["air temperature (K)" "cloud-base temperature (K)" "cloud-base height (m)" "vapor pressure (hPa)" "ln(LWP)"];
weather      = [W.temp_K, W.cloud_base_temp_K, W.cbh_m, W.vapor_pressure_hPa, lnLwp];
decimals     = [2 2 0 2 2];

weatherTable = table();
for vv = 1:numel(weatherNames)
    cells = strings(2, 2);                                                        % rows: all scenes, within a day; columns: CCN, N_acc
    for mm = 1:2
        Z    = [weather(:, vv), safe_log(measure(mm).values)];
        used = all(isfinite(Z), 2);
        [b, ci] = fit_coefficient(fit_linear_model_block_bootstrap(Z(:, 1), Z(:, 2), W.block_day, 'Names', "a", 'Rows', used, bootOptions{:}), "a");
        Zin  = split_within_between(Z, W.block_day, used, S.minScenesPerDay);
        [bIn, ciIn] = fit_coefficient(fit_linear_model_block_bootstrap(Zin(:, 1), Zin(:, 2), W.block_day, 'Names', "a", bootOptions{:}), "a");
        cells(1, mm) = estimate_text(b, ci(1), ci(2), decimals(vv));
        cells(2, mm) = estimate_text(bIn, ciIn(1), ciIn(2), decimals(vv));
    end
    weatherTable = [weatherTable; table(repmat(weatherNames(vv), 2, 1), ["all scenes"; "within a day"], cells(:, 1), cells(:, 2), 'VariableNames', ...
        {'change_per_unit_ln_aerosol', 'from', 'CCN', 'N_acc'})]; %#ok<AGROW>
end
show_table(weatherTable);

%%
% One unit of ln(CCN), a factor of 2.7, goes with a cloud base that is 390 m lower and 4.4
% K warmer, with 2.5 hPa more water vapor, and with 27 % less liquid water. Zhang et al.
% (2025) also find less liquid water at higher CCN during EPCAPE (as summarized in the
% review, Sec. 6.5). Within a day the contrasts in temperature, height and humidity are
% much smaller. LW down and CCN rise together mainly because both follow the air mass (my
% inference).

%% The test of Lubin and Vogelmann
% They compared the quarter of the scenes with the most particles with the quarter with
% the fewest, in narrow bins of liquid water path. I use thirds, because I have fewer
% scenes.

% ----- the test of Lubin and Vogelmann: highest minus lowest third of the aerosol, in narrow bins of LWP -----
seriesColor  = {style.color.blue, style.color.orange};
seriesMarker = {'o', 's'};
empty = struct('lwp_gm2', {}, 'estimate', {}, 'ci_low', {}, 'ci_high', {}, 'label', {}, 'color', {}, 'marker', {});
series_a = empty;  series_b = empty;
contrastTables = cell(2, 2);

for mm = 1:2

    [group, groupEdges] = quantile_groups(measure(mm).values, S.nGroups, allScenes);
    isLow  = group == 1;
    isHigh = group == S.nGroups;
    fprintf('\n%s: low is below %.0f cm-3, high is above %.0f cm-3, ratio of the medians %.1f\n', measure(mm).name, ...
        groupEdges(2), groupEdges(end - 1), median(measure(mm).values(isHigh)) / median(measure(mm).values(isLow)));

    % (a) as in their Figure 3: the same LWP, nothing else
    T = lwp_binned_contrast(W.lw_Wm2, isLow, isHigh, W.lwp_gm2, S.contrastEdges_gm2, W.block_day, bootOptions);
    series_a(mm) = struct('lwp_gm2', T.lwp_median_gm2, 'estimate', T.difference, 'ci_low', T.ci_low, 'ci_high', T.ci_high, ...
        'label', measure(mm).name, 'color', seriesColor{mm}, 'marker', seriesMarker{mm});
    contrastTables{mm, 1} = T;

    % (b) the same, after the flux of a black cloud at the same temperatures and humidity is subtracted
    T = lwp_binned_contrast(W.deficit_Wm2, isLow, isHigh, W.lwp_gm2, S.contrastEdges_gm2, W.block_day, bootOptions);
    series_b(mm) = struct('lwp_gm2', T.lwp_median_gm2, 'estimate', T.difference, 'ci_low', T.ci_low, 'ci_high', T.ci_high, ...
        'label', measure(mm).name, 'color', seriesColor{mm}, 'marker', seriesMarker{mm});
    contrastTables{mm, 2} = T;

    A1 = contrastTables{mm, 1};
    show_table(table(compose("%g-%g", T.lwp_low_gm2, T.lwp_high_gm2), compose("%d / %d", T.n_low, T.n_high), compose("%d / %d", T.days_low, T.days_high), ...
        estimate_text(A1.difference, A1.ci_low, A1.ci_high, 1), estimate_text(T.difference, T.ci_low, T.ci_high, 1), compose("%.1e", T.p_ttest), ...
        'VariableNames', {'LWP_gm2', 'scenes', 'days', 'same_LWP', 'and_same_T_and_e', 'P_t_test'}));

end

%%
% *Figure 7. High minus low aerosol.* LW down of the scenes in the highest third of the
% aerosol minus that of the lowest third, in bins of liquid water path. (a) Nothing else
% held fixed. (b) After subtracting the flux of a black cloud at the same temperatures and
% humidity (Part 7). The two panels have different scales.

clear panels
panels(1) = struct('series', series_a, 'curves', [], 'y_label', 'High minus low aerosol: LW down (W m^{-2})', ...
    'title', '(a) Same liquid water path', 'y_limits', [-10 30], 'legend_location', 'northeast');
panels(2) = struct('series', series_b, 'curves', [], 'y_label', 'High minus low aerosol: LW down (W m^{-2})', ...
    'title', '(b) Same liquid water path, temperatures and humidity', 'y_limits', [-6 6], 'legend_location', 'northeast');

opt = struct('x_limits', [7 300], 'n_cols', 2, 'shade', [], 'shade_label', '');

fig7 = fullfile(outFolder, 'lw_fig7_high_minus_low.png');
plot_estimates_by_lwp(panels, opt, style, fig7);
show_saved_png(fig7);

%%
% At the same liquid water path alone (Figure 7a), scenes with more CCN receive 8 to 16
% $\mathrm{W\,m^{-2}}$ more, and the black clouds show it too: 9 and 14
% $\mathrm{W\,m^{-2}}$ in the two thickest bins. Their droplets cannot do that, so at La
% Jolla this form of the test measures the weather. It had a better chance in the May and
% June subset at Barrow, where the cloud bases of the two groups had nearly the same mean
% temperature (270.4 and 269.6 K). With the temperatures and the humidity accounted for
% (Figure 7b), the six differences below 40 $\mathrm{g\,m^{-2}}$ run from -2.3 to +2.4
% $\mathrm{W\,m^{-2}}$, and five of the six intervals include zero.
%
% The last column of the table is a t test, as they used. It takes all scenes as
% independent, which scenes of one day are not, so these P values are too small.

%% The main test
% The model of Part 1, fitted in each class of liquid water path. Thin clouds can show the
% effect. There are two controls: the black clouds, and the Aitken-mode number, because
% those particles are mostly too small to form droplets at supersaturations of about 0.1 %
% (my inference, Part 10 of the shortwave script).

% ----- the model of this part: LW down on the state of the air, the liquid water path and the aerosol -----
water_terms   = @(lwp_gm2) [safe_log(lwp_gm2 / S.refLwp_gm2), safe_log(lwp_gm2 / S.refLwp_gm2) .^ 2];       % a curve in ln(LWP)
water         = water_terms(W.lwp_gm2);
modelNames    = [stateNames "ln LWP" "(ln LWP)^2" "ln aerosol"];
aerosolColumn = numel(modelNames);
predictors    = @(aerosol) [state, water, safe_log(aerosol)];
lw_model      = @(aerosol, rows) fit_linear_model_block_bootstrap(W.lw_Wm2, predictors(aerosol), W.block_day, ...
    'Names', modelNames, 'Rows', rows, bootOptions{:});

mainFit      = cell(nClasses, nMeasures);
mainTested   = cell(nClasses, nMeasures);
canActivate  = [1 1 0];                                                           % CCN, accumulation mode; Aitken particles are too small
for cc = 1:nClasses
    for mm = 1:nMeasures
        mainFit{cc, mm}    = lw_model(measure(mm).values, inClass(:, cc));
        mainTested{cc, mm} = slope_significance(mainFit{cc, mm}, W.lw_Wm2, predictors(measure(mm).values), W.block_day, "ln aerosol");
    end
end

for cc = 1:nClasses
    for mm = 1:nMeasures
        if cc == 1 && mm == 1
            fprintf('%-12s %-7s %5s %5s %6s  %-20s %8s %9s %9s %8s\n', 'cloud', 'aerosol', 'n', 'days', 'R^2', ...
                'LW per unit ln', 'expected', 'partial r', 'P(scenes)', 'P(days)');
        end
        [b, ci] = fit_coefficient(mainFit{cc, mm}, "ln aerosol");
        s = mainTested{cc, mm};
        fprintf('%-12s %-7s %5d %5d %6.3f  %-20s %8.2f %9.2f %9.0e %8.0e\n', S.lwpClassNames(cc), measure(mm).short, s.n, s.n_blocks, ...
            mainFit{cc, mm}.r2, estimate_text(b, ci(1), ci(2), 2), canActivate(mm) * S.aciN * expectedSlope_Wm2(cc), s.partial_r, s.p_rows, s.p_blocks);
    end
end

%%
% *How to read the table.* "LW per unit ln" is $b_a$ with its 95 % interval. P(scenes)
% treats every scene as independent and is far too small. P(days) counts days. An interval
% that excludes zero and a P(days) below 0.05 say nearly the same thing.
%
% * *Thin cloud: no response that can be told from zero.* +0.1 [-1.5, +1.8]
% $\mathrm{W\,m^{-2}}$ per unit of ln(CCN), and +0.4 [-1.2, +2.4] for the accumulation
% mode. The expected 0.6 lies inside both intervals, and so does zero.
% * *Black cloud: a small response where there should be none.* +0.7 [-0.2, +1.5] and +0.7
% [+0.2, +1.1]. Droplets can supply 0.1 at most. Something else that changes with the
% aerosol from day to day is left in the fit, and it is as large as the signal I am
% looking for (my inference).
% * *Nearly black cloud: the clearest relation of all, but not a droplet effect.* +1.7
% [+1.1, +2.5] and +1.1 [+0.6, +1.6], with P(days) of 2 and 7 in a million. Droplets can
% supply 0.3 at most here. Within single days nothing is left (-0.2 [-1.2, +1.1] and +0.2
% [-0.9, +1.1]), and with the patchiness of the scenes in the model the response falls to
% 1.1 and 0.5 (Part 10). So part of it is patchier cloud on days with less aerosol, which
% lets more of the cold sky through. Whether the aerosol or the weather makes the cloud
% patchier is open.
% * *The Aitken mode* gives -0.8 [-1.5, 0.0] in thin cloud, more than the CCN does. This
% shows what weather and chance can produce in this class.
%
% *Figure 8. LW down of thin cloud against the aerosol, adjusted.* Every point is one
% scene, moved with the fitted model to the same temperatures, humidity, sun and liquid
% water path. Plotted is the aerosol part of the model plus the residual, not raw data:
% the scatter is real, the position depends on the model. The response that the physics
% predicts (dotted) and no response (dashed) are both compatible with the points.

clear panels
panelLetters = 'abc';
capitalize   = @(name) [upper(name(1)), name(2:end)];
for mm = 1:nMeasures

    [y_adjusted, fitLine] = adjust_for_covariates(mainFit{1, mm}, W.lw_Wm2, predictors(measure(mm).values), aerosolColumn);
    [b, ci] = fit_coefficient(mainFit{1, mm}, "ln aerosol");

    panels(mm).x          = measure(mm).values;
    panels(mm).y_adjusted = y_adjusted;
    panels(mm).line       = fitLine;
    panels(mm).y_back     = @(y_model) y_model;                       % already in W m-2
    panels(mm).x_label    = [capitalize(measure(mm).name) ' (cm^{-3})'];
    panels(mm).y_label    = 'Adjusted LW down (W m^{-2})';
    panels(mm).title      = sprintf('(%s) Thin cloud, %s', panelLetters(mm), measure(mm).name);
    panels(mm).note       = sprintf('%+.2f  [%+.2f, %+.2f] W m^{-2} per unit ln\npartial r = %+.2f\n%d scenes on %d days', ...
                                    b, ci, mainTested{1, mm}.partial_r, mainFit{1, mm}.n, mainFit{1, mm}.n_blocks);
    panels(mm).reference_slopes = [0, S.aciN * expectedSlope_Wm2(1), expectedSlope_Wm2(1)];
    if ~canActivate(mm), panels(mm).reference_slopes(2:3) = NaN; end          % only "no effect" is expected here
    panels(mm).y_limits   = fitLine.y_center + [-22 16];

end

opt = struct('n_bins', S.nResponseBins, 'n_cols', 3, 'y_log', false, 'show_bins', S.showBinnedMedians);
opt.reference_labels = {'no effect', sprintf('expected (libRadtran, ACI_N = %.2f)', S.aciN), 'largest droplet effect (ACI_N = 1)'};
opt.note_position = 'bottom';

fig8 = fullfile(outFolder, 'lw_fig8_adjusted_lw.png');
plot_adjusted_response(panels, opt, style, fig8);
show_saved_png(fig8);


%% How small a response could have been seen?

for mm = 1:2
    [b, ci, se] = fit_coefficient(mainFit{1, mm}, "ln aerosol");
    expected   = S.aciN * expectedSlope_Wm2(1);
    detectable = (1.96 + 0.84) * se;                             % two-sided 5 % test that finds a true effect 80 % of the time
    fprintf('%s, thin cloud: %+.2f [%+.2f, %+.2f] W m-2 per doubling\n', measure(mm).name, b * log(2), ci * log(2));
    fprintf('   standard error %.2f W m-2 per unit ln, smallest response found 4 times out of 5: %.1f\n', se, detectable);
    fprintf('   expected response %.2f: it would take about %.0f times as many days\n', expected, (detectable / expected) ^ 2);
end

% how much of the scatter the error of the liquid water path makes on its own: dF/dLWP = (F_blk - F_clr) a0 exp(-a0 LWP)
lwpNoise_Wm2 = W.black_effect_Wm2(thin) .* a0_m2g .* exp(-a0_m2g * W.lwp_gm2(thin)) * lwpError.sd_gm2;
fprintf('Scatter around the fit: %.1f W m-2\n', mainFit{1, 1}.rmse);
fprintf('An LWP error of %.1f g m-2 is worth %.1f W m-2 in the median thin scene and %.1f at 10 g m-2\n', lwpError.sd_gm2, ...
    median(lwpNoise_Wm2, 'omitnan'), mean(W.black_effect_Wm2(thin), 'omitnan') * a0_m2g * exp(-a0_m2g * 10) * lwpError.sd_gm2);

% lag-1 autocorrelation of the residuals of consecutive scenes, and of the daily mean residuals
residual = mainFit{1, 2}.residual;
follows  = [false; diff(W.time) == minutes(S.averageWindow_min)];
pairRows = find(follows & isfinite(residual) & [false; isfinite(residual(1:end - 1))]);
fprintf('Lag-1 autocorrelation of the residuals of thin cloud: %.2f (%d pairs of consecutive scenes)\n', ...
    corr(residual(pairRows), residual(pairRows - 1)), numel(pairRows));

[dayList, ~, dayIndex] = unique(W.block_day(isfinite(residual)));
dailyResidual = accumarray(dayIndex, residual(isfinite(residual)), [], @mean);
nextDay = [false; days(diff(dayList)) == 1];
dayRows = find(nextDay);
fprintf('   and of the daily means from one day to the next: %.2f over %d pairs of days\n', ...
    corr(dailyResidual(dayRows), dailyResidual(dayRows - 1)), numel(dayRows));

%%
% The smallest response that this data set would find four times out of five is about 2.4
% $\mathrm{W\,m^{-2}}$ per unit of ln(aerosol), four times the expected one. More data of
% the same kind will not close that gap: it would take 17 to 19 times as many days. The
% liquid water path is the weak point. Its error alone is worth 2 $\mathrm{W\,m^{-2}}$ in
% the median thin scene and 16 at 10 $\mathrm{g\,m^{-2}}$, where the effect is largest.
%
% Scenes that follow each other are alike (lag-1 autocorrelation 0.76), which is why the
% intervals come from resampled days. The daily means are still somewhat alike from one
% day to the next (0.31), so Part 10 also tries blocks of three days.

%% Different aerosol environments
% Dedrick et al. (2026) sort the aerosol size distributions at the Pier into three
% classes: Bimodal (the most frequent), Broad Accumulation and Broad Aitken. They are the
% closest thing in these data to distinct aerosol environments, and comparing them needs
% neither the CCN counter nor the mode fits, so nearly all scenes can be used. The Bimodal
% class is the reference.

% ----- the three aerosol environments of Dedrick et al. (2026) -----
psdNames   = ["Broad Accumulation" "Bimodal" "Broad Aitken"];                     % classes 1, 2, 3 of the posted file
isPsd      = [W.psd_class == 1, W.psd_class == 2, W.psd_class == 3];
otherClass = [1 3];                                                               % compared with class 2, Bimodal, the most frequent one
psdOther   = double(isPsd(:, otherClass));                                        % 1 = the scene belongs to that class
psdOther(isnan(W.psd_class), :) = NaN;

classTable = table();
for kk = 1:3
    classTable = [classTable; table(psdNames(kk), nnz(isPsd(:, kk)), count_days(isPsd(:, kk)), nnz(thin & isPsd(:, kk)), count_days(thin & isPsd(:, kk)), ...
        round(median(W.ccn_sel_cm3(isPsd(:, kk)), 'omitnan')), round(median(W.cbh_m(isPsd(:, kk)), 'omitnan')), 'VariableNames', ...
        {'aerosol_class', 'scenes', 'days', 'thin_scenes', 'thin_days', 'median_CCN_cm3', 'median_cbh_m'})]; %#ok<AGROW>
end
show_table(classTable);

% LW down of each class minus that of the Bimodal class, in bins of LWP, with other predictors X held fixed
compare_classes = @(X, names, rows) fit_linear_model_block_bootstrap(W.lw_Wm2, [X, psdOther], W.block_day, ...
    'Names', [names psdNames(otherClass)], 'Rows', rows, bootOptions{:});
waterNames = ["ln LWP" "(ln LWP)^2"];
nLinkBins  = numel(S.linkEdges_gm2) - 1;
in_bin     = @(bb) W.lwp_gm2 > S.linkEdges_gm2(bb) & W.lwp_gm2 <= S.linkEdges_gm2(bb + 1);

psdTable = table();
for kk = 1:numel(otherClass)
    for bb = 1:nLinkBins
        rowsHere = in_bin(bb) & isPsd(:, otherClass(kk));
        [b1, c1] = fit_coefficient(compare_classes(water, waterNames, in_bin(bb)), psdNames(otherClass(kk)));
        [b2, c2] = fit_coefficient(compare_classes([state, water], [stateNames waterNames], in_bin(bb)), psdNames(otherClass(kk)));
        psdTable = [psdTable; table(psdNames(otherClass(kk)), string(sprintf('%g-%g', S.linkEdges_gm2(bb), S.linkEdges_gm2(bb + 1))), ...
            median(W.lwp_gm2(rowsHere)), nnz(rowsHere), count_days(rowsHere), b1, c1(1), c1(2), b2, c2(1), c2(2), 'VariableNames', ...
            {'aerosol_class', 'LWP_gm2', 'lwp_median_gm2', 'n', 'n_days', 'same_LWP', 'a_low', 'a_high', 'and_same_T_and_e', 'b_low', 'b_high'})]; %#ok<AGROW>
    end
end
shown = psdTable(:, {'aerosol_class', 'LWP_gm2', 'n', 'n_days'});
shown.same_LWP         = estimate_text(psdTable.same_LWP, psdTable.a_low, psdTable.a_high, 1);
shown.and_same_T_and_e = estimate_text(psdTable.and_same_T_and_e, psdTable.b_low, psdTable.b_high, 1);
fprintf('LW down minus that of the Bimodal class (W m-2)\n');
show_table(shown);

%%
% *Figure 9. The longwave under different aerosol.* LW down in the Broad Accumulation and
% Broad Aitken scenes minus that in the Bimodal scenes, in bins of liquid water path. (a)
% At the same liquid water path. (b) At the same liquid water path, temperatures, humidity
% and sun. The two panels have different scales.

series_a = empty;  series_b = empty;
for kk = 1:numel(otherClass)
    T = psdTable(psdTable.aerosol_class == psdNames(otherClass(kk)), :);
    series_a(kk) = struct('lwp_gm2', T.lwp_median_gm2, 'estimate', T.same_LWP, 'ci_low', T.a_low, 'ci_high', T.a_high, ...
        'label', psdNames(otherClass(kk)), 'color', seriesColor{kk}, 'marker', seriesMarker{kk});
    series_b(kk) = struct('lwp_gm2', T.lwp_median_gm2, 'estimate', T.and_same_T_and_e, 'ci_low', T.b_low, 'ci_high', T.b_high, ...
        'label', psdNames(otherClass(kk)), 'color', seriesColor{kk}, 'marker', seriesMarker{kk});
end

clear panels
panels(1) = struct('series', series_a, 'curves', [], 'y_label', 'LW down minus that of the Bimodal class (W m^{-2})', ...
    'title', '(a) Same liquid water path', 'y_limits', [-30 15], 'legend_location', 'northeast');
panels(2) = struct('series', series_b, 'curves', [], 'y_label', 'LW down minus that of the Bimodal class (W m^{-2})', ...
    'title', '(b) Same liquid water path, temperatures and humidity', 'y_limits', [-6 4], 'legend_location', 'southeast');
opt = struct('x_limits', [15 300], 'n_cols', 2, 'shade', [], 'shade_label', '');

fig9 = fullfile(outFolder, 'lw_fig9_aerosol_classes.png');
plot_estimates_by_lwp(panels, opt, style, fig9);
show_saved_png(fig9);

%%
% The Broad Aitken air is the cleanest of the three (median CCN 216 $\mathrm{cm^{-3}}$,
% against about 330 in the other two). At the same liquid water path the surface receives
% 12 to 16 $\mathrm{W\,m^{-2}}$ less longwave under it, up to 150 $\mathrm{g\,m^{-2}}$
% (Figure 9a). Most of that is colder and drier air. At the same temperatures and humidity
% (Figure 9b) the difference is -3.0 [-4.8, -1.2] $\mathrm{W\,m^{-2}}$ in thin cloud, and
% it fades to zero as the cloud thickens. This is the pattern that the longwave indirect
% effect would make: cleaner air, less longwave, and only in thin cloud. So it deserves a
% closer look.

% ----- what the difference between Broad Aitken and Bimodal scenes in thin cloud depends on -----
yearFraction = days(W.block_day - dateshift(W.block_day, 'start', 'year')) / 365.25;
season       = [sin(2 * pi * yearFraction), cos(2 * pi * yearFraction), sin(4 * pi * yearFraction), cos(4 * pi * yearFraction)];
seasonNames  = ["s1" "c1" "s2" "c2"];                                             % yearly and half-yearly waves
lnSdLw       = safe_log(W.lw_sd_Wm2);                                             % patchiness: spread of the 1-min LW down within the scene
monthNumber  = month(W.block_day);
nothing      = zeros(nScenes, 0);

classChecks = {"as in Figure 9b, all thin scenes",    nothing,            strings(1, 0),          thin
               "with a seasonal cycle in the model",  season,             seasonNames,            thin
               "with the patchiness in the model",    lnSdLw,             "ln SD",                thin
               "with both",                           [season, lnSdLw],   [seasonNames "ln SD"],  thin
               "March to May only",                   nothing,            strings(1, 0),          thin & ismember(monthNumber, 3:5)
               "June to August only",                 nothing,            strings(1, 0),          thin & ismember(monthNumber, 6:8)
               "control: black cloud",                nothing,            strings(1, 0),          black};

fprintf('LW down, Broad Aitken minus Bimodal, at the same LWP, temperatures and humidity\n');
for kk = 1:size(classChecks, 1)
    fitClass = compare_classes([state, water, classChecks{kk, 2}], [stateNames waterNames classChecks{kk, 3}], classChecks{kk, 4});
    [b, ci]  = fit_coefficient(fitClass, "Broad Aitken");
    rowsHere = fitClass.used & isPsd(:, 3);
    fprintf('   %-36s %+.1f [%+.1f, %+.1f] W m-2  (%3d Broad Aitken scenes, %2d days)\n', classChecks{kk, 1}, b, ci, nnz(rowsHere), count_days(rowsHere));
    if kk == 1
        fitClassThin  = fitClass;
        classResidual = fitClass.residual + psdOther(:, 2) * b;                   % Broad Aitken scenes relative to the Bimodal level
    end
end
fitClassBlack = fitClass;                                                         % the last one

Z = [W.lw_Wm2, state, water, psdOther];
Zin = split_within_between(Z, W.block_day, thin & all(isfinite(Z), 2), S.minScenesPerDay);
[b, ci] = fit_coefficient(fit_linear_model_block_bootstrap(Zin(:, 1), Zin(:, 2:end), W.block_day, ...
    'Names', [stateNames waterNames psdNames(otherClass)], bootOptions{:}), "Broad Aitken");
fprintf('   %-36s %+.1f [%+.1f, %+.1f] W m-2\n', "changes within a day only", b, ci);

% one value per day: is it a few days, or all of them?
rowsHere = fitClassThin.used & isPsd(:, 3);
[~, ~, dayIndex] = unique(W.block_day(rowsHere));
dailyDifference = accumarray(dayIndex, classResidual(rowsHere), [], @mean);
fprintf('   daily means: median %+.1f W m-2, negative on %.0f %% of the days\n', median(dailyDifference), 100 * mean(dailyDifference < 0));

tested = slope_significance(fitClassThin, W.lw_Wm2, [state, water, psdOther], W.block_day, "Broad Aitken");
fprintf('   P(days) = %.4f for the first line, one of the %d differences in the table above\n', tested.p_blocks, height(psdTable));

% ----- the droplets of the two classes (FM-120, all scenes, at fixed LWP), and what the model makes of them -----
slopeHere = mean(W.slope_model_Wm2(thin & isPsd(:, 3)), 'omitnan');               % W m-2 per unit ln(N_d)
fmValues  = {W.fm_nd_cm3, "droplet number", 1;  W.fm_ed_um, "effective diameter", -3};
fmTable   = table();
for kk = 1:2
    fitDrop = fit_linear_model_block_bootstrap(safe_log(fmValues{kk, 1}), [lnLwp, psdOther], W.block_day, ...
        'Names', ["ln LWP" psdNames(otherClass)], 'Rows', allScenes, bootOptions{:});
    [b, ci] = fit_coefficient(fitDrop, "Broad Aitken");
    effect  = sort(fmValues{kk, 3} * slopeHere * ci);
    fmTable = [fmTable; table(fmValues{kk, 2}, string(sprintf('%.2f [%.2f, %.2f]', exp(b), exp(ci))), ...
        estimate_text(fmValues{kk, 3} * slopeHere * b, effect(1), effect(2), 1), 'VariableNames', ...
        {'FM_120', 'Broad_Aitken_over_Bimodal', 'expected_LW_difference_thin_cloud_Wm2'})]; %#ok<AGROW>
    if kk == 1, expectedClass_Wm2 = fmValues{kk, 3} * slopeHere * b; end
end
rowsHere = isPsd(:, 3) & isfinite(W.fm_nd_cm3);
fprintf('The droplets, from %d Broad Aitken scenes on %d days with the FM-120\n', nnz(rowsHere), count_days(rowsHere));
show_table(fmTable);

%%
% * *For the droplet effect:* the FM-120, an independent instrument, finds 0.62 [0.38,
% 0.87] times as many droplets under Broad Aitken air, and they are 1.36 [1.17, 1.55]
% times as large. libRadtran makes a difference of -0.7 to -1.4 $\mathrm{W\,m^{-2}}$ out
% of that. But the probe was in Broad Aitken cloud on 9 days only.
% * *Against it:* the measured difference is two to four times what the droplets explain.
% It rests on 40 days, and the median of the daily values is only -1.1
% $\mathrm{W\,m^{-2}}$. Within single days nothing is left (-0.4 [-2.3, +1.3]). With the
% season and the patchiness of the cloud in the model, half of it is gone (-1.4 [-2.9,
% 0.0]). It comes mainly from March to May.
% * *And a caution:* it is one of ten differences that I looked at.
%
% My reading: this is the best lead in the script, not a result.

%% Part 9. The two links of the chain
% The effect needs two things in the same cloud: droplets that follow the aerosol, and a
% longwave that follows the droplets. The two tables take them one at a time.

% ----- link 1: the droplet number against the aerosol, at fixed LWP, in bins of LWP -----
dropletValues = {W.nd_cm3, W.fm_nd_cm3};
dropletNames  = ["NDROP" "FM-120"];

linkTable = table();
for dd = 1:numel(dropletValues)
    for mm = 1:2
        for bb = 1:(nLinkBins + 1)
            if bb <= nLinkBins
                rows = in_bin(bb);
                binName = sprintf('%g-%g', S.linkEdges_gm2(bb), S.linkEdges_gm2(bb + 1));
            else
                rows = allScenes;
                binName = 'all';
            end
            fitLink = fit_linear_model_block_bootstrap(safe_log(dropletValues{dd}), [lnLwp, safe_log(measure(mm).values)], W.block_day, ...
                'Names', ["ln LWP" "ln aerosol"], 'Rows', rows, bootOptions{:});
            [b, ci] = fit_coefficient(fitLink, "ln aerosol");
            linkTable = [linkTable; table(dropletNames(dd), string(measure(mm).name), string(binName), median(W.lwp_gm2(fitLink.used)), ...
                b, ci(1), ci(2), fitLink.n, fitLink.n_blocks, 'VariableNames', ...
                {'droplets', 'aerosol', 'LWP_gm2', 'lwp_median_gm2', 'ACI_N', 'ci_low', 'ci_high', 'n', 'n_days'})]; %#ok<AGROW>
        end
    end
end

% ----- link 2: what the model says the droplet number does to the longwave, and the measured response to the aerosol -----
lwLinkTable = table();
for mm = 1:2
    for bb = 1:nLinkBins
        fitLink = lw_model(measure(mm).values, in_bin(bb));
        [b, ci] = fit_coefficient(fitLink, "ln aerosol");
        lwLinkTable = [lwLinkTable; table(string(measure(mm).name), string(sprintf('%g-%g', S.linkEdges_gm2(bb), S.linkEdges_gm2(bb + 1))), ...
            median(W.lwp_gm2(fitLink.used)), b, ci(1), ci(2), mean(W.slope_model_Wm2(in_bin(bb)), 'omitnan'), fitLink.n, fitLink.n_blocks, 'VariableNames', ...
            {'aerosol', 'LWP_gm2', 'lwp_median_gm2', 'LW_per_ln_aerosol', 'ci_low', 'ci_high', 'model_LW_per_ln_Nd', 'n', 'n_days'})]; %#ok<AGROW>
    end
end
shown = linkTable(:, {'droplets', 'aerosol', 'LWP_gm2', 'n', 'n_days'});
shown.ACI_N = estimate_text(linkTable.ACI_N, linkTable.ci_low, linkTable.ci_high, 2);
fprintf('Link 1: the droplet number against the aerosol, at fixed LWP\n');
show_table(shown);

shown = lwLinkTable(:, {'aerosol', 'LWP_gm2', 'n', 'n_days'});
shown.LW_per_ln_aerosol  = estimate_text(lwLinkTable.LW_per_ln_aerosol, lwLinkTable.ci_low, lwLinkTable.ci_high, 2);
shown.model_LW_per_ln_Nd = round(lwLinkTable.model_LW_per_ln_Nd, 2);
fprintf('Link 2: the longwave (W m-2)\n');
show_table(shown);

%%
% *Figure 10. Why the effect is hard to find here.* (a) Response of the droplet number to
% the accumulation-mode number at a fixed liquid water path, from NDROP (day only) and the
% FM-120. (b) What the droplet number does to LW down in the model (blue), and the
% measured response of LW down to the accumulation-mode number (black). Shaded: thin
% cloud, the only place where the longwave can see the droplets.

clear panels
series_a = empty;
for dd = 1:numel(dropletNames)
    T = linkTable(linkTable.droplets == dropletNames(dd) & linkTable.aerosol == measure(2).name & linkTable.LWP_gm2 ~= "all", :);
    series_a(dd) = struct('lwp_gm2', T.lwp_median_gm2, 'estimate', T.ACI_N, 'ci_low', T.ci_low, 'ci_high', T.ci_high, ...
        'label', dropletNames(dd), 'color', seriesColor{dd}, 'marker', seriesMarker{dd});
end
T = lwLinkTable(lwLinkTable.aerosol == measure(2).name, :);
series_b = struct('lwp_gm2', T.lwp_median_gm2, 'estimate', T.LW_per_ln_aerosol, 'ci_low', T.ci_low, 'ci_high', T.ci_high, ...
    'label', 'measured, per unit ln(N_{acc})', 'color', style.color.ink, 'marker', 'o');
curve_b  = struct('lwp_gm2', signal.lwp_gm2, 'value', interp1(log(R.lwpGrid_gm2), slopeMid_Wm2, log(signal.lwp_gm2), 'pchip'), ...
    'label', 'libRadtran, per unit ln(N_d)', 'color', style.color.blue, 'line_style', '-');

panels(1) = struct('series', series_a, 'curves', [], 'y_label', 'ACI_N = d ln(N_d) / d ln(N_{acc}) at fixed LWP', ...
    'title', '(a) Does the droplet number follow the aerosol?', 'y_limits', [-1.2 1.6], 'legend_location', 'northwest');
panels(2) = struct('series', series_b, 'curves', curve_b, 'y_label', 'Change of LW down (W m^{-2})', ...
    'title', '(b) Can the longwave see the droplet number?', 'y_limits', [-3 5], 'legend_location', 'northeast');

opt = struct('x_limits', [5 300], 'n_cols', 2, 'shade', S.lwpClassEdges_gm2(1:2), 'shade_label', 'thin cloud');

fig10 = fullfile(outFolder, 'lw_fig10_two_links.png');
plot_estimates_by_lwp(panels, opt, style, fig10);
show_saved_png(fig10);

%%
% In thick cloud the droplet number follows the accumulation mode ($ACI_N$ of 0.5 to 0.8
% above 100 $\mathrm{g\,m^{-2}}$), but the longwave cannot see it. In thin cloud the
% longwave could see it, but I find no relation between the droplets and the aerosol
% there: 0.0 [-0.7, +0.5] with the FM-120 and -0.3 [-1.1, +0.3] with NDROP. The FM-120
% interval is wide and includes the 0.4 of all scenes together, and NDROP is weak evidence
% in thin cloud, as the next test shows. So the first link is not shown to be broken in
% thin cloud; it is just not shown.
%
% *The second link: does the longwave of thin cloud follow the droplets?*

% ----- the longwave of thin cloud against the droplets themselves -----
dropletTests = {W.fm_nd_cm3, "FM-120 droplet number",       1, "independent"
                W.fm_ed_um,  "FM-120 effective diameter",  -3, "independent"
                W.nd_cm3,    "NDROP droplet number",        1, "shared"
                W.re_um,     "MFRSR effective radius",     -3, "shared"};
% at fixed LWP, r_e ~ N_d^(-1/3), so a unit of ln(r_e) is worth -3 units of ln(N_d): the factor in the third column

dropletTable = table();
for tt = 1:size(dropletTests, 1)
    fitDrop  = lw_model(dropletTests{tt, 1}, thin);
    tested   = slope_significance(fitDrop, W.lw_Wm2, predictors(dropletTests{tt, 1}), W.block_day, "ln aerosol");
    [b, ci]  = fit_coefficient(fitDrop, "ln aerosol");
    expected = dropletTests{tt, 3} * mean(W.slope_model_Wm2(fitDrop.used), 'omitnan');
    dropletTable = [dropletTable; table(dropletTests{tt, 2}, estimate_text(b, ci(1), ci(2), 2), round(expected, 1), compose("%.0e", tested.p_blocks), ...
        fitDrop.n, fitDrop.n_blocks, dropletTests{tt, 4}, 'VariableNames', ...
        {'droplet_measure', 'LW_per_unit_ln', 'model', 'P_days', 'n', 'n_days', 'LWP_error'})]; %#ok<AGROW>
    if tt == 2, fitDiameter = fitDrop;  expectedDiameter_Wm2 = expected; end
end
fprintf('LW down of thin cloud against the droplets (W m-2 per unit ln)\n');
show_table(dropletTable);

% ----- how large a slope the shared LWP error produces on its own, in synthetic scenes without any droplet effect -----
artifact = shared_lwp_error_slopes([0 2 3 4.5 6.6], S.lwpClassEdges_gm2(1:2), mean(W.black_effect_Wm2, 'omitnan'), a0_m2g, S.rngSeed);
disp(table(artifact.lwp_error_gm2, round(artifact.slope_lnNd_Wm2, 1), round(artifact.slope_lnRe_Wm2, 1), ...
    'VariableNames', {'LWP_error_gm2', 'false_slope_lnNd_Wm2', 'false_slope_lnRe_Wm2'}));

%%
% * *With the FM-120 diameter it does, at about half the predicted strength:* -1.9 [-3.9,
% -0.4] $\mathrm{W\,m^{-2}}$ per unit of ln(diameter), where the model says -4.1. Larger
% droplets, less longwave. The probe and the pyrgeometer are independent, so this is the
% most direct evidence for the physics of Part 1 in these data. It rests on 104 scenes on
% 29 days, and the droplet number from the same probe shows no clear relation (+0.2 [-0.7,
% +0.9]).
% * *NDROP and the MFRSR radius agree with the model much better, and that means little.*
% Both are computed from the same liquid water path that the model holds fixed. The last
% table shows what an error in it does in synthetic scenes without any droplet effect: 4.5
% $\mathrm{g\,m^{-2}}$, less than the error found in Part 3, makes false slopes of +3.4
% and -10.3, larger than the ones measured.

%% Part 10. How robust is this?
% *How much of the variance does each predictor explain?* The predictors are correlated,
% so there is no single answer. The figure shows three: the $R^2$ of the predictor alone,
% what is lost when it is taken out of the full model (unique), and the average over all
% orders in which the predictors can be added, which sums to the $R^2$ of the model
% (Lindeman, Merenda and Gold 1980; Grömping 2006).

clear groups
groups(1) = struct('name', 'air temperature',        'X', W.bb_air_Wm2);
groups(2) = struct('name', 'cloud-base temperature', 'X', W.bb_cloud_Wm2);
groups(3) = struct('name', 'water vapor',            'X', W.vapor_pressure_hPa);
groups(4) = struct('name', 'sun',                    'X', W.mu0_day);
groups(5) = struct('name', 'liquid water path',      'X', water);
groups(6) = struct('name', 'CCN',                    'X', safe_log(measure(1).values));

clear sets
setRows   = {allScenes, thin, black};
setTitles = ["All scenes", sprintf('Thin: %g-%g g m^{-2}', S.lwpClassEdges_gm2(1:2)), sprintf('Black: %g-%g g m^{-2}', S.lwpClassEdges_gm2(3:4))];
for kk = 1:numel(setRows)
    [T, r2, n] = variance_shares(W.lw_Wm2, groups, setRows{kk});
    sets(kk).T = T;
    sets(kk).title = sprintf('%s (R^2 = %.2f, n = %d)', setTitles(kk), r2, n);
    fprintf('\n%s: R^2 = %.4f with everything, %d scenes\n', replace(setTitles(kk), "^{-2}", "-2"), r2, n);
    T{:, 2:4} = round(T{:, 2:4}, 4);
    show_table(T);
end

%%
% *Figure 11. The share of the variance of LW down that each predictor explains.*

fig11 = fullfile(outFolder, 'lw_fig11_variance_shares.png');
plot_variance_shares(sets, style, fig11);
show_saved_png(fig11);

%%
% The two temperatures and the water vapor carry 78 % of the variance and can replace each
% other, so each is nearly dispensable on its own. The liquid water path adds 11 % in thin
% cloud and nothing in black cloud. CCN alone "explains" 18 %, but only 0.1 % is its own:
% what it explains, the weather explains as well.
%
% *Is something missing from the model?* Lynn suggested looking for further factors. The
% table adds one candidate at a time to the liquid water path and asks how much better the
% emissivity of thin cloud is explained. The last column says whether the emissivity rises
% or falls with the candidate, or whether the interval includes zero (unclear).

% ----- which other variables explain the emissivity of thin cloud, beyond the liquid water path? -----
% (patchiness = the spread of the 1-min values within the scene)
candidates = {safe_log(W.lw_sd_Wm2),   "patchiness, ln SD of LW down"
              safe_log(W.lwp_sd_gm2),  "patchiness, ln SD of LWP"
              W.temp_K,                "surface air temperature"
              W.vapor_pressure_hPa,    "surface vapor pressure"
              W.cbh_minus_lcl_m,       "cloud base above the LCL"
              safe_log(W.fm_ed_um),    "FM-120 effective diameter"
              safe_log(W.nd_cm3),      "NDROP number (shares the LWP error)"
              safe_log(measure(1).values), "CCN"
              safe_log(measure(2).values), "accumulation-mode number"
              safe_log(measure(3).values), "Aitken-mode number"};
extraTable = table();
for kk = 1:size(candidates, 1)
    x = candidates{kk, 1};
    rows = thin & isfinite(x) & isfinite(W.emissivity);
    fitWithout = fit_linear_model_block_bootstrap(W.emissivity, water, W.block_day, 'Names', ["w1" "w2"], 'Rows', rows, bootOptions{:});
    fitWith    = fit_linear_model_block_bootstrap(W.emissivity, [water, x], W.block_day, 'Names', ["w1" "w2" "x"], 'Rows', rows, bootOptions{:});
    [~, ci]    = fit_coefficient(fitWith, "x");
    if ci(1) > 0, emissivity = "rises"; elseif ci(2) < 0, emissivity = "falls"; else, emissivity = "unclear"; end
    extraTable = [extraTable; table(candidates{kk, 2}, fitWith.n, fitWith.n_blocks, round(fitWithout.r2, 2), round(fitWith.r2, 2), ...
        round(fitWith.r2 - fitWithout.r2, 3), emissivity, 'VariableNames', ...
        {'added_to_the_LWP', 'n', 'n_days', 'R2_without', 'R2_with', 'gain', 'emissivity'})]; %#ok<AGROW>
end
show_table(extraTable);

%%
% The patchiness of the scene (the spread of its 1-min LW down) helps most: $R^2$ rises
% from 0.51 to 0.64. The droplet number of NDROP comes next, but it shares the error of
% the liquid water path. The aerosol adds less than 0.01.

%% Other subsets and other choices
% The main test again with one thing changed at a time, then the other CCN
% supersaturations, the three aerosol classes, and the checks for the nearly black clouds.

responseRows = table();
dayLabel = ["CCN" "N_{acc}"];

% ----- the main test and its controls (the table of Part 8) -----
for cc = 1:nClasses
    section = sprintf('%s cloud, LWP %g-%g g m^{-2}', capitalize(char(S.lwpClassNames(cc))), S.lwpClassEdges_gm2(cc), S.lwpClassEdges_gm2(cc + 1));
    for mm = 1:nMeasures
        responseRows = add_summary_row(responseRows, section, string(measure(mm).tex), mainFit{cc, mm}, "ln aerosol");
    end
end
nControlRows = height(responseRows);

% ----- other predictors, blocks and scene definitions for the thin clouds -----
longBlock    = floor(days(W.block_day - min(W.block_day)) / S.longBlock_days);

Sopen = S;  Sopen.persistMinFraction = 0.9;                                      % small gaps in the cloud allowed
[passOpen, Mopen] = find_cloud_scenes_lw(D, Sopen);
Wopen = build_scene_windows_lw(D, passOpen, Mopen, H, A, C, Sopen);
S60 = S;  S60.averageWindow_min = 60;                                            % 60-min scenes
W60 = build_scene_windows_lw(D, pass, M, H, A, C, S60);

predictors_of = @(V, aerosol) [departure([V.bb_air_Wm2, V.bb_cloud_Wm2, V.vapor_pressure_hPa, V.mu0_day]), water_terms(V.lwp_gm2), safe_log(aerosol)];
thin_of       = @(V) V.lwp_gm2 > S.lwpClassEdges_gm2(1) & V.lwp_gm2 <= S.lwpClassEdges_gm2(2);

for mm = 1:2

    section = sprintf('Thin cloud, other choices (%s)', dayLabel(mm));
    a       = measure(mm).values;
    X       = predictors(a);
    used    = thin & all(isfinite([W.lw_Wm2, X]), 2);

    responseRows = add_summary_row(responseRows, section, "day only (sun above 10 deg)",        lw_model(a, thin & W.is_day),      "ln aerosol");
    responseRows = add_summary_row(responseRows, section, "night only",                         lw_model(a, thin & W.is_night),    "ln aerosol");
    responseRows = add_summary_row(responseRows, section, "coupled to the surface air",         lw_model(a, thin & W.coupled),     "ln aerosol");
    responseRows = add_summary_row(responseRows, section, "decoupled",                          lw_model(a, thin & W.decoupled),   "ln aerosol");

    [Zwithin, Zday, dayList] = split_within_between([W.lw_Wm2, X], W.block_day, used, S.minScenesPerDay);
    responseRows = add_summary_row(responseRows, section, "within days",  fit_linear_model_block_bootstrap(Zwithin(:, 1), Zwithin(:, 2:end), W.block_day, ...
        'Names', modelNames, bootOptions{:}), "ln aerosol");
    responseRows = add_summary_row(responseRows, section, "between days (day means)", fit_linear_model_block_bootstrap(Zday(:, 1), Zday(:, 2:end), dayList, ...
        'Names', modelNames, bootOptions{:}), "ln aerosol");

    fitSeason = fit_linear_model_block_bootstrap(W.lw_Wm2, [X, season], W.block_day, 'Names', [modelNames seasonNames], 'Rows', thin, bootOptions{:});
    responseRows = add_summary_row(responseRows, section, "with a seasonal cycle in the model", fitSeason, "ln aerosol");
    fitPatchy = fit_linear_model_block_bootstrap(W.lw_Wm2, [X, lnSdLw], W.block_day, 'Names', [modelNames "ln SD"], 'Rows', thin, bootOptions{:});
    responseRows = add_summary_row(responseRows, section, "with the patchiness in the model", fitPatchy, "ln aerosol");
    fitTwoStage = fit_linear_model_block_bootstrap(W.deficit_Wm2, [water, safe_log(a)], W.block_day, 'Names', ["w1" "w2" "ln aerosol"], 'Rows', thin, bootOptions{:});
    responseRows = add_summary_row(responseRows, section, "distance to the black cloud as response", fitTwoStage, "ln aerosol");
    fitFree = fit_linear_model_block_bootstrap(W.lw_Wm2, [state, safe_log(a)], W.block_day, 'Names', [stateNames "ln aerosol"], 'Rows', thin, bootOptions{:});
    responseRows = add_summary_row(responseRows, section, "LWP not held fixed", fitFree, "ln aerosol");

    responseRows = add_summary_row(responseRows, section, "LWP 5-25 g m^{-2}",                  lw_model(a, W.lwp_gm2 <= 25),                      "ln aerosol");
    responseRows = add_summary_row(responseRows, section, "LWP 10-40 g m^{-2}",                 lw_model(a, W.lwp_gm2 > 10 & W.lwp_gm2 <= 40),     "ln aerosol");
    responseRows = add_summary_row(responseRows, section, "LWP 5-50 g m^{-2}",                  lw_model(a, W.lwp_gm2 <= 50),                      "ln aerosol");

    if mm == 1, aOpen = Wopen.ccn_cm3(:, ccnColumn);  a60 = W60.ccn_cm3(:, ccnColumn); else, aOpen = Wopen.nacc_cm3;  a60 = W60.nacc_cm3; end
    responseRows = add_summary_row(responseRows, section, "small gaps in the cloud allowed", fit_linear_model_block_bootstrap(Wopen.lw_Wm2, predictors_of(Wopen, aOpen), ...
        Wopen.block_day, 'Names', modelNames, 'Rows', thin_of(Wopen), bootOptions{:}), "ln aerosol");
    responseRows = add_summary_row(responseRows, section, "60-min scenes", fit_linear_model_block_bootstrap(W60.lw_Wm2, predictors_of(W60, a60), ...
        W60.block_day, 'Names', modelNames, 'Rows', thin_of(W60), bootOptions{:}), "ln aerosol");
    responseRows = add_summary_row(responseRows, section, sprintf('bootstrap blocks of %d days', S.longBlock_days), fit_linear_model_block_bootstrap(W.lw_Wm2, X, longBlock, ...
        'Names', modelNames, 'Rows', thin, bootOptions{:}), "ln aerosol");

end

% ----- the nearly black clouds: the same checks that matter most -----
nearlyBlack = inClass(:, 2);
for mm = 1:2
    section = sprintf('Nearly black cloud, other choices (%s)', dayLabel(mm));
    X       = predictors(measure(mm).values);
    used    = nearlyBlack & all(isfinite([W.lw_Wm2, X]), 2);
    [Zwithin, Zday, dayList] = split_within_between([W.lw_Wm2, X], W.block_day, used, S.minScenesPerDay);
    responseRows = add_summary_row(responseRows, section, "within days",  fit_linear_model_block_bootstrap(Zwithin(:, 1), Zwithin(:, 2:end), W.block_day, ...
        'Names', modelNames, bootOptions{:}), "ln aerosol");
    responseRows = add_summary_row(responseRows, section, "between days (day means)", fit_linear_model_block_bootstrap(Zday(:, 1), Zday(:, 2:end), dayList, ...
        'Names', modelNames, bootOptions{:}), "ln aerosol");
    responseRows = add_summary_row(responseRows, section, "with a seasonal cycle in the model", fit_linear_model_block_bootstrap(W.lw_Wm2, [X, season], W.block_day, ...
        'Names', [modelNames seasonNames], 'Rows', nearlyBlack, bootOptions{:}), "ln aerosol");
    responseRows = add_summary_row(responseRows, section, "with the patchiness in the model", fit_linear_model_block_bootstrap(W.lw_Wm2, [X, lnSdLw], W.block_day, ...
        'Names', [modelNames "ln SD"], 'Rows', nearlyBlack, bootOptions{:}), "ln aerosol");
end

% ----- the other supersaturations of the CCN counter -----
section = "Thin cloud, CCN at other supersaturations";
for kk = 1:numel(ccnSetpoints_pct)
    if kk == ccnColumn, continue, end
    responseRows = add_summary_row(responseRows, section, sprintf('CCN at %.1f %%', ccnSetpoints_pct(kk)), lw_model(W.ccn_cm3(:, kk), thin), "ln aerosol");
end

% ----- within one aerosol class -----
section = "Thin cloud, CCN within one aerosol class";
for kk = 1:3
    responseRows = add_summary_row(responseRows, section, psdNames(kk), lw_model(measure(1).values, thin & isPsd(:, kk)), "ln aerosol");
end

writetable(responseRows, fullfile(outFolder, 'lw_response_summary.csv'));

isThinTest = [false(nControlRows, 1); true(height(responseRows) - nControlRows, 1)] & startsWith(responseRows.section, "Thin") & ...
             responseRows.label ~= "LWP not held fixed" & isfinite(responseRows.estimate);
isThinTest(1:2) = true;                                                           % the main test itself
fprintf('Fits for thin cloud with CCN or the accumulation mode at fixed LWP: %d\n', nnz(isThinTest));
fprintf('   from %+.2f to %+.2f W m-2 per unit ln(aerosol), median %+.2f; %d positive\n', min(responseRows.estimate(isThinTest)), ...
    max(responseRows.estimate(isThinTest)), median(responseRows.estimate(isThinTest)), nnz(responseRows.estimate(isThinTest) > 0));
fprintf('   intervals that exclude zero: %d (%d positive, %d negative)\n', nnz(isThinTest & (responseRows.ci_low > 0 | responseRows.ci_high < 0)), ...
    nnz(isThinTest & responseRows.ci_low > 0), nnz(isThinTest & responseRows.ci_high < 0));

%%
% *Figure 12. All fits.* Change of LW down per unit of ln(aerosol) at a fixed liquid water
% path, temperatures and humidity. The gray band runs from the expected response of thin
% cloud ($ACI_N$ = 0.36) to the largest possible one ($ACI_N$ = 1). It does not apply to
% the other two classes.

opt = struct();
opt.x_label    = 'Change of LW down per unit ln(aerosol), at fixed LWP, temperatures and humidity (W m^{-2})';
opt.band       = [S.aciN * expectedSlope_Wm2(1), expectedSlope_Wm2(1)];
opt.band_label = 'expected';
opt.x_limits   = [-6 6];
opt.title      = 'Response of the downwelling longwave to the aerosol';

fig12 = fullfile(outFolder, 'lw_fig12_response_summary.png');
plot_response_summary(responseRows, opt, style, fig12);
show_saved_png(fig12);

%%
% * *No choice brings out a clear response in thin cloud.* Of the 40 fits, 25 are
% positive; their median is +0.3 $\mathrm{W\,m^{-2}}$. Two intervals exclude zero, one on
% each side. Chance alone gives about two in 40. (The fits share their data, so this is a
% rough count.)
% * *Coupled or decoupled makes no difference that can be seen:* +1.0 [-2.6, +3.9] and
% +0.9 [-0.6, +2.8] with CCN. Lynn told me of an idea from Zhanqing Li's group, that the
% aerosol reaches a cloud only when it is coupled to the surface. These data cannot test
% it in the longwave.
% * *Day and night agree* within their intervals. The night doubles the number of scenes,
% but not enough to find a signal this small.
%
% *Do certain periods dominate?* Lynn suggested looking at the residual as a time series.

% ----- the residual of the model without aerosol, and the part of the aerosol that the other predictors do not carry -----
mm   = 2;                                                                         % the accumulation mode covers the whole year
X    = predictors(measure(mm).values);
used = mainFit{1, mm}.used;
others = [ones(nnz(used), 1), X(used, 1:end - 1)];

clear series
series.time         = W.time;
series.day          = W.block_day;
series.residual_Wm2 = nan(nScenes, 1);
series.aerosol_part = nan(nScenes, 1);
series.residual_Wm2(used) = W.lw_Wm2(used) - others * (others \ W.lw_Wm2(used));
series.aerosol_part(used) = X(used, end) - others * (others \ X(used, end));

[~, ~, dayIndex] = unique(W.block_day(used));
day_mean      = @(x) accumarray(dayIndex, x(used), [], @mean);
series.r_days = corr(day_mean(series.residual_Wm2), day_mean(series.aerosol_part));

monthOfScene  = dateshift(W.block_day, 'start', 'month');
monthsOut     = leave_one_group_out(W.lw_Wm2, X, aerosolColumn, thin, monthOfScene);
[b, ci]       = fit_coefficient(mainFit{1, mm}, "ln aerosol");
fprintf('%s: %+.2f with all months, %+.2f to %+.2f when one month is left out\n', measure(mm).name, b, min(monthsOut.estimate), max(monthsOut.estimate));

monthsOutCcn  = leave_one_group_out(W.lw_Wm2, predictors(measure(1).values), aerosolColumn, thin, monthOfScene);
fprintf('%s: %+.2f with all months, %+.2f to %+.2f when one month is left out\n', measure(1).name, fit_coefficient(mainFit{1, 1}, "ln aerosol"), ...
    min(monthsOutCcn.estimate), max(monthsOutCcn.estimate));

%%
% *Figure 13. The residual through the year.* (a) LW down of thin cloud, observation minus
% the model without aerosol. (b) The part of the accumulation-mode number that the other
% predictors do not explain. If the aerosol acted on the longwave, (a) and (b) would move
% together. (c) The aerosol coefficient when one month is left out.

fig13 = fullfile(outFolder, 'lw_fig13_residual_time_series.png');
plot_residual_time_series(series, monthsOut, struct('estimate', b, 'ci', ci), ...
    struct('aerosol', 'Accumulation-mode number', 'scenes', 'thin cloud'), style, fig13);
show_saved_png(fig13);

%%
% No single month makes the result: without any one of them the coefficient stays between
% -0.1 and +1.0. But the residual is not random. It is mostly negative from March to early
% May, near zero on average from mid-May to August, and mostly negative again in
% September, so the model misses something that changes with the season. With a seasonal
% cycle added, the coefficient of the accumulation mode rises to +1.9 [+0.3, +3.5], the
% one positive interval that excludes zero in the thin-cloud rows of Figure 12. So this
% model needs its own control: the black clouds, which cannot respond.

% ----- thin and black clouds in one fit, every predictor with its own coefficient in each class -----
% the last coefficient is then the aerosol response of thin cloud minus that of black cloud, and the
% resampled days carry both classes, so the interval of the difference is right too
bothClasses = thin | black;
isThin      = double(thin);
twice       = @(X, names) deal([X, isThin .* X], [names, "thin: " + names]);          % predictors for both classes, extra part for thin cloud

controlTable = table();
for mm = 1:2
    lnAerosol = departure(safe_log(measure(mm).values));
    for withSeason = [false true]
        others = [state, water];  otherNames = modelNames(1:end - 1);  model = "as in Part 8";
        if withSeason, others = [others, season];  otherNames = [otherNames seasonNames];  model = "with a seasonal cycle"; end %#ok<AGROW>
        [X2, names2] = twice(others, otherNames);
        fitBoth  = fit_linear_model_block_bootstrap(W.lw_Wm2, [X2, isThin, lnAerosol, isThin .* lnAerosol], W.block_day, ...
            'Names', [names2 "thin" "ln aerosol" "thin minus black"], 'Rows', bothClasses, bootOptions{:});
        fitAlone = fit_linear_model_block_bootstrap(W.lw_Wm2, [others, lnAerosol], W.block_day, 'Names', [otherNames "ln aerosol"], 'Rows', thin, bootOptions{:});
        [b1, c1] = fit_coefficient(fitAlone, "ln aerosol");
        [b2, c2] = fit_coefficient(fitBoth,  "ln aerosol");
        [b3, c3] = fit_coefficient(fitBoth,  "thin minus black");
        controlTable = [controlTable; table(string(measure(mm).short), model, estimate_text(b1, c1(1), c1(2), 1), estimate_text(b2, c2(1), c2(2), 1), ...
            estimate_text(b3, c3(1), c3(2), 1), 'VariableNames', {'aerosol', 'model', 'thin', 'black', 'thin_minus_black'})]; %#ok<AGROW>
    end
end
fprintf('Change of LW down per unit ln(aerosol) (W m-2)\n');
show_table(controlTable);

%%
% Black cloud also responds to the accumulation mode in this model, by +0.8 [+0.3, +1.2].
% What thin cloud does beyond that is +1.1 [-0.7, +2.7], which includes zero. The seasonal
% model is therefore no evidence for the droplets. I assume here that what the weather
% leaves in the fit is about the same in both classes (my inference).
%
% *A lead in the thicker clouds: patchiness.* The spread of LW down within a scene
% measures how patchy the cloud is. Does it change with the aerosol, above 40
% $\mathrm{g\,m^{-2}}$?

% ----- does the spread of LW down within a scene change with the aerosol? (clouds thicker than 40 g m-2) -----
notThin = ~thin & allScenes;
patchTable = table();
for mm = 1:2
    a = safe_log(measure(mm).values);
    fitLead    = fit_linear_model_block_bootstrap(lnSdLw, [lnLwp, a], W.block_day, 'Names', ["w" "ln aerosol"], 'Rows', notThin, bootOptions{:});
    fitLeadAll = fit_linear_model_block_bootstrap(lnSdLw, [lnLwp, state, W.cbh_m, season, a], W.block_day, ...
        'Names', ["w" stateNames "cbh" "s1" "c1" "s2" "c2" "ln aerosol"], 'Rows', notThin, bootOptions{:});
    Z      = [lnSdLw, lnLwp, a];
    Zin    = split_within_between(Z, W.block_day, notThin & all(isfinite(Z), 2), S.minScenesPerDay);
    fitLeadIn = fit_linear_model_block_bootstrap(Zin(:, 1), Zin(:, 2:3), W.block_day, 'Names', ["w" "ln aerosol"], bootOptions{:});
    [b1, c1] = fit_coefficient(fitLead, "ln aerosol");  [b2, c2] = fit_coefficient(fitLeadAll, "ln aerosol");  [b3, c3] = fit_coefficient(fitLeadIn, "ln aerosol");
    patchTable = [patchTable; table(string(measure(mm).name), estimate_text(b1, c1(1), c1(2), 2), estimate_text(b2, c2(1), c2(2), 2), ...
        estimate_text(b3, c3(1), c3(2), 2), 'VariableNames', {'aerosol', 'at_fixed_LWP', 'with_weather_and_season', 'within_days'})]; %#ok<AGROW>
end
fprintf('d ln(SD of LW down) / d ln(aerosol), LWP above %g g m-2\n', S.lwpClassEdges_gm2(2));
show_table(patchTable);

%%
% At the same liquid water path, scenes with more aerosol are less patchy. With the
% weather and the season held fixed, the relation is weaker but still there (-0.2 [-0.4,
% 0.0] for CCN and -0.3 [-0.4, -0.2] for the accumulation mode), and within single days it
% points the same way but includes zero. A physical path exists: fewer particles mean more
% drizzle, and drizzle can break up a stratocumulus deck (Wood 2012, the section on
% dissipation by precipitation). That this happens over the Pier is my speculation;
% weather explains the relation as well. If it is the aerosol, it would be an effect on
% the longwave of thick clouds that does not need thin ones.

%% Part 11. Verdict: is this worth pursuing?
% *The longwave next to the shortwave.* What doubling the accumulation-mode number does to
% the radiation at the surface under cloud, at a fixed liquid water path. The shortwave
% line takes the response $b_a$ measured in the shortwave script and converts it with
% $dT = -T(1-T)\,b_a\,d\ln N_a$ (my derivation, Part 1 of that script) and the clear-sky
% irradiance of April to September.

% ----- the two effects of a doubling of the aerosol on the radiation that reaches the surface, in the same units -----
swVerdict = readtable(fullfile(cacheFolder, 'aci_verdict_table.csv'), 'TextType', 'string');       % results of the shortwave script
swRow     = swVerdict(contains(swVerdict.label, "ln tau* vs N_acc, fixed LWP"), :);

daytimeScene = pass & isDay & D.sw_clear_Wm2 > 0;
T_median     = median(D.sw_Wm2(daytimeScene) ./ D.sw_clear_Wm2(daytimeScene), 'omitnan');         % transmittance of the scene minutes by day
inSeason     = localMonth >= 4 & localMonth <= 9;
swClear24    = mean(max(D.sw_clear_Wm2(inSeason), 0), 'omitnan');                                  % 24-h mean clear-sky SW, April to September
sw_change    = @(slope) -T_median * (1 - T_median) * slope * log(2) * swClear24;                    % W m-2 per doubling

fitLwAll = lw_model(measure(2).values, allScenes);
[b, ci]  = fit_coefficient(fitLwAll, "ln aerosol");

fprintf('Doubling the accumulation-mode number at fixed LWP, 24-h means for April to September\n');
fprintf('   SW down, from the response measured in the shortwave script : %+.1f [%+.1f, %+.1f] W m-2\n', sw_change(swRow.estimate), ...
    sw_change(swRow.ci_high), sw_change(swRow.ci_low));
fprintf('   LW down, expected from libRadtran and ACI_N = %.2f           : %+.2f W m-2\n', S.aciN, S.aciN * expectedAll_Wm2 * log(2));
fprintf('   LW down, fitted (the weather is not all taken out, Part 8)    : %+.2f [%+.2f, %+.2f] W m-2\n', b * log(2), ci * log(2));
fprintf('   (transmittance %.2f, clear-sky SW down %.0f W m-2)\n', T_median, swClear24);

%%
% The shortwave loses about 12 $\mathrm{W\,m^{-2}}$. The longwave should gain 0.1, and the
% fit gives 0.7, most of which appears in clouds where the droplets cannot be the cause.

% ----- the raw association, the response at a fixed state of the air and fixed LWP, and the droplets -----
verdict = rawRows(rawRows.label == partNames(1), :);
verdict.label   = "nothing held fixed: " + [string(measure(1).name); string(measure(2).name); string(measure(3).name)];
verdict.section = repmat("raw", height(verdict), 1);
verdict.expected = repmat("any", height(verdict), 1);

for cc = 1:nClasses
    for mm = 1:nMeasures
        newRow = add_summary_row(table(), "fixed", sprintf('%s cloud: %s', S.lwpClassNames(cc), measure(mm).name), mainFit{cc, mm}, "ln aerosol");
        if mm < nMeasures
            newRow.expected = string(sprintf('0 to %.1f', expectedSlope_Wm2(cc)));          % ACI_N from 0 to 1
        else
            newRow.expected = "0";                                                          % Aitken mode: too small to activate
        end
        verdict = [verdict; newRow]; %#ok<AGROW>
    end
end
newRow = add_summary_row(table(), "droplets", "thin cloud: FM-120 effective diameter", fitDiameter, "ln aerosol");
newRow.expected = string(sprintf('%.1f', expectedDiameter_Wm2));
verdict = [verdict; newRow];
newRow = add_summary_row(table(), "classes", "thin cloud: Broad Aitken minus Bimodal", fitClassThin, "Broad Aitken");
newRow.expected = string(sprintf('%.1f', expectedClass_Wm2));
verdict = [verdict; newRow];
newRow = add_summary_row(table(), "classes", "black cloud: Broad Aitken minus Bimodal", fitClassBlack, "Broad Aitken");
newRow.expected = "0";
verdict = [verdict; newRow];
verdict.excludes_zero = verdict.ci_low > 0 | verdict.ci_high < 0;

writetable(verdict, fullfile(outFolder, 'lw_verdict_table.csv'));
shown = verdict(:, {'label', 'expected', 'n', 'n_days'});
shown.LW_down_Wm2 = estimate_text(verdict.estimate, verdict.ci_low, verdict.ci_high, 2);
fprintf('Change of LW down per unit ln; in the two class rows, the difference between the classes\n');
show_table(shown(:, {'label', 'LW_down_Wm2', 'expected', 'n', 'n_days'}));

% the table of scenes, for later work
sceneFile = fullfile(outFolder, 'lw_scene_windows.csv');
writetimetable(W, sceneFile);
fprintf('Table of the %d cloud scenes saved to lw_scene_windows.csv\n', nScenes);

% the settings of this run, including the random seed
settingsFile = fullfile(outFolder, 'lw_settings.json');
fid = fopen(settingsFile, 'w');
fprintf(fid, '%s\n', jsonencode(struct('analysis', S, 'radiative_transfer', R, 'model_atmosphere', P), 'PrettyPrint', true));
fclose(fid);
fprintf('Settings of this run (seed %d) saved to lw_settings.json\n', S.rngSeed);

%%
% *Verdict (my assessment).* _The broadband longwave at the Pier cannot show the longwave
% indirect effect, and more of the same data would not change that. It is worth keeping
% for the surface energy budget. The effect itself is worth one more try, with the AERI._
% In the sentence that Lynn and I left unfinished, "Aerosols decrease shortwave
% transmittance and ... longwave down", the missing words are: "have no detectable effect
% on". At the same temperatures, humidity and liquid water path, a doubling of the aerosol
% changes the longwave of thin cloud by less than about 1.6 $\mathrm{W\,m^{-2}}$.
%
% *What I am confident of.*
%
% * _High confidence: thick clouds are black for LW down._ Above about 75
% $\mathrm{g\,m^{-2}}$ the emissivity is 0.996 or more, tripling the water adds 0.6
% $\mathrm{W\,m^{-2}}$, and radiosondes with libRadtran reproduce the flux to about 2
% $\mathrm{W\,m^{-2}}$.
% * _High confidence: the raw relation between LW down and CCN is weather._ It is as
% strong under black clouds as under thin ones, and it disappears when temperature and
% humidity are accounted for.
% * _High confidence: the droplets change the longwave far less than the shortwave here._
% This rests on radiative transfer, not on the aerosol data: the ratio is 9 at 15
% $\mathrm{g\,m^{-2}}$ and 130 at the median liquid water path.
% * _Moderately confident: thin cloud does not respond strongly._ The intervals of the
% main test end at 1.8 and 2.4 $\mathrm{W\,m^{-2}}$ per unit of ln(aerosol). The 40
% variants have a median of +0.3, and the two that exclude zero point in opposite
% directions.
% * _What keeps this from "high"._ The liquid water path of a thin scene is uncertain by a
% quarter or more. The black clouds show a response of 0.7 that should not exist, so the
% state of the air is not fully accounted for. The CCN counter missed the spring. And the
% filters, the classes and the form of the model were chosen while looking at these data.
%
% *What I am not confident of.*
%
% * _Whether the longwave indirect effect is there._ A null result was the likely outcome
% before I started: the expected signal is a quarter of what could have been detected.
% * _Why the nearly black clouds respond._ It is too strong for the droplets and absent
% within days. Patchier cloud in cleaner air explains part of it.
% * _Whether the Broad Aitken difference is a droplet effect._ It has the right pattern
% and the droplets have the right sizes, but it comes from 40 days, mostly in spring.
%
% *What it means for the surface.* At a fixed liquid water path, the longwave gives back
% about 1 % of what the shortwave loses. The surface energy budget is thus decided by the
% shortwave and by anything that changes the cloud as a whole: its water, its base, its
% holes, its lifetime. The night matters there. Low cloud covers the Pier for as many
% hours by night as by day, and a black cloud adds 68 $\mathrm{W\,m^{-2}}$ to the clear
% sky at any hour.
%
% *What I would do next, in this order (my suggestions).*
%
% # *Get the AERI spectra.* ARM has them for the Pier: |epcaerich1M1.b1| holds the
% radiance of the sky overhead from 520 to 1800 $\mathrm{cm^{-1}}$ (Gero and Hackel 2025).
% I have not downloaded them. (M1 is the Pier. My note of 22 Oct puts the AERI at Mt.
% Soledad, but the names of the files and the 2024 ASR proposal of Miller, Russell and
% Lubin put it at the Pier. The data of 14 to 27 October 2023 are lost; ARM 2024.) Lubin
% and Vogelmann picked the clouds that are not black from the slope of the spectrum
% between 800 and 1000 $\mathrm{cm^{-1}}$ and compared fluxes there. The spectrum of a
% thin cloud also holds its liquid water path and its droplet size. That would replace the
% two weakest inputs of this script.
% # *Follow the Broad Aitken contrast.* Add the air-mass history (the back-trajectory
% clusters posted with the aerosol products) as a predictor, and test the same contrast in
% the shortwave script. If cleaner air has fewer and larger droplets, the thin clouds
% should also transmit more sunlight.
% # *Test the patchiness.* Does cloud in clean air break up, and if so, do the particles
% change before the cloud does? This needs scenes that are not overcast, which this script
% removes.
% # *Combine shortwave and longwave* in one surface energy budget for the EPCAPE radiation
% paper, with the liquid water path and the cloud cover free to change.

%% Bibliography
% *Project documents*
%
% * |aci_exploration_sw_transmittance_ver2.mlx| (the shortwave script) and
% |aci_expected_signal_libradtran.mlx| (the shortwave signal to expect).
% * My notes after the meeting with Lynn Russell, 15 Dec 2026.
% * The review: |ACI_Radiative_Impacts_Literature_Review_v4.docx|, Sec. 6.5.
%
% *Papers on the longwave effect, read for this script*
%
% * Cox, C. J., V. P. Walden, P. M. Rowe, and M. D. Shupe, 2015: Humidity trends imply
% increased sensitivity to clouds in a warming Arctic. _Nat. Commun._, 6, 10117,
% doi:10.1038/ncomms10117.
% * Garrett, T. J., L. F. Radke, and P. V. Hobbs, 2002: Aerosol effects on cloud
% emissivity and surface longwave heating in the Arctic. _J. Atmos. Sci._, 59, 769-778,
% doi:10.1175/1520-0469(2002)059%3C0769:AEOCEA%3E2.0.CO;2. (Read as the authors'
% manuscript of 7 June 2001; the equation numbers are the manuscript's.)
% * Lohmann, U., and J. Feichter, 2005: Global indirect aerosol effects: a review. _Atmos.
% Chem. Phys._, 5, 715-737, doi:10.5194/acp-5-715-2005.
% * Lubin, D., and A. M. Vogelmann, 2006: A climatologically significant aerosol longwave
% indirect effect in the Arctic. _Nature_, 439, 453-456, doi:10.1038/nature04449.
% * Pohorsky, R., and coauthors, 2026: Contribution of free tropospheric aerosols to
% Arctic low-level cloud droplets formation and longwave radiative forcing. _Atmos. Chem.
% Phys._, 26, 10331-10353, doi:10.5194/acp-26-10331-2026.
% * Shupe, M. D., and J. M. Intrieri, 2004: Cloud radiative forcing of the Arctic surface:
% The influence of cloud properties, surface albedo, and solar zenith angle. _J. Climate_,
% 17, 616-628, doi:10.1175/1520-0442(2004)017%3C0616:CRFOTA%3E2.0.CO;2.
% * Stephens, G. L., 2003: Lecture notes for AT622, Section 16 (cloud emissivity).
% Colorado State University. (Its Table 16.1 collects the absorption coefficients of
% Stephens 1978, Platt 1976, Schmetz et al. 1981, Bonnel et al. 1980 and Stephens et al.
% 1978, which I did not open.)
% * Wood, R., 2012: Stratocumulus clouds. _Mon. Wea. Rev._, 140, 2373-2423,
% doi:10.1175/MWR-D-11-00121.1. (Read as the author's manuscript.)
% * Zamora, L. M., and coauthors, 2017: Aerosol indirect effects on the nighttime Arctic
% Ocean surface from thin, predominantly liquid clouds. _Atmos. Chem. Phys._, 17,
% 7311-7332, doi:10.5194/acp-17-7311-2017.
%
% *Known from the abstract or through another paper only*
%
% * Garrett, T. J., and C. Zhao, 2006: Increased Arctic cloud longwave emissivity
% associated with pollution from mid-latitudes. _Nature_, 440, 787-789,
% doi:10.1038/nature04636. (Abstract.)
% * Garrett, T. J., and C. Zhao, 2006: Higher values of Arctic cloud longwave emissivity
% associated with pollution from mid-latitudes. _Geophys. Res. Abstr._, 8, 08789, SRef-ID
% 1607-7962/gra/EGU06-A-08789. (Conference abstract; the source of the numbers in Part 1.)
% * Vogelmann, A. M., P. J. Flatau, M. Szczodrak, K. M. Markowicz, and P. J. Minnett,
% 2003: Observations of large aerosol infrared forcing at the surface. _Geophys. Res.
% Lett._, 30(12), 1655, doi:10.1029/2002GL016829. (Abstract; the article number is from
% memory.)
% * Zhao, C., and T. J. Garrett, 2015: Effects of Arctic haze on surface cloud radiative
% forcing. _Geophys. Res. Lett._, 42, 557-564, doi:10.1002/2014GL062015. (As quoted by
% Zamora et al. 2017; volume and pages from memory.)
%
% *Clouds, aerosol and thermodynamics* (as in the shortwave script)
%
% * Berta, V., S. Han, A. Osawa, J. Dedrick, N. Maneenoi, and L. M. Russell, 2025: Aerosol
% quantification products at Mt. Soledad and Scripps Pier during EPCAPE 2023-24. UC San
% Diego Library Digital Collections, doi:10.6075/J0WM1DSC.
% * Bolton, D., 1980: The computation of equivalent potential temperature. _Mon. Wea.
% Rev._, 108, 1046-1053.
% * Dedrick, J. L., and coauthors, 2026: Quantitative estimates of upwind and on-site
% particle scavenging and retrieved cloud supersaturations from urban coastal
% stratocumulus during EPCAPE. _J. Atmos. Sci._, 83, 1061-1082,
% doi:10.1175/JAS-D-26-0004.1.
% * Grosvenor, D. P., and coauthors, 2018: Remote sensing of droplet number concentration
% in warm clouds: A review of the current state of knowledge and perspectives. _Rev.
% Geophys._, 56, 409-453, doi:10.1029/2017RG000593.
% * McComiskey, A., and coauthors, 2009: An assessment of aerosol-cloud interactions in
% marine stratus clouds based on surface remote sensing. _J. Geophys. Res._, 114, D09203,
% doi:10.1029/2008JD011006.
% * Romps, D. M., 2017: Exact expression for the lifting condensation level. _J. Atmos.
% Sci._, 74, 3891-3900, doi:10.1175/JAS-D-17-0102.1.
% * Twomey, S., 1977: The influence of pollution on the shortwave albedo of clouds. _J.
% Atmos. Sci._, 34, 1149-1152.
% * Zhang, H., Y. Zhang, Z. Li, and Y. Zheng, 2025: Aerosol influences on cloud water:
% Insights from ARM EPCAPE observations with explainable machine learning. _Geophys. Res.
% Lett._, 52, e2025GL115163, doi:10.1029/2025GL115163. (As summarized in the review.)
%
% *Radiation products and radiative transfer*
%
% * ARM, 2024: Data loss assessed from EPCAPE campaign. News of 18 Jan 2024,
% arm.gov/news/data/post/92879.
% * Gero, J., and D. Hackel, 2025: Atmospheric Emitted Radiance Interferometer (AERI)
% instrument handbook. DOE/SC-ARM-TR-054. (Sec. 2.1.)
% * Brutsaert, W., 1975: On a derivable formula for long-wave radiation from clear skies.
% _Water Resour. Res._, 11, 742-744, doi:10.1029/WR011i005p00742. (As cited by Riihimaki
% et al. 2019; not opened.)
% * Long, C. N., and D. D. Turner, 2008: A method for continuous estimation of clear-sky
% downwelling longwave radiative flux developed using ARM surface measurements. _J.
% Geophys. Res._, 113, D18206, doi:10.1029/2008JD009936. (As described by Riihimaki et al.
% 2019.)
% * Riihimaki, L. D., K. L. Gaustad, and C. N. Long, 2019: Radiative Flux Analysis
% (RADFLUXANAL) value-added product. DOE/SC-ARM-TR-228. (Secs. 4.3 and 4.4.)
% * Anderson, G. P., and coauthors, 1986: AFGL atmospheric constituent profiles (0-120
% km). AFGL-TR-86-0110. (From memory; the profile above the radiosondes.)
% * Emde, C., and coauthors, 2016: The libRadtran software package for radiative transfer
% calculations (version 2.0.1). _Geosci. Model Dev._, 9, 1647-1672,
% doi:10.5194/gmd-9-1647-2016. (From memory.)
% * Gasteiger, J., and coauthors, 2014: Representative wavelengths absorption
% parameterization applied to satellite channels and spectral bands. _J. Quant. Spectrosc.
% Radiat. Transfer_, 148, 99-115, doi:10.1016/j.jqsrt.2014.06.024. (REPTRAN; from memory.)
%
% *Statistics* (details from memory; check before citing)
%
% * Cameron, A. C., and D. L. Miller, 2015: A practitioner's guide to cluster-robust
% inference. _J. Human Resources_, 50, 317-372.
% * Efron, B., and R. J. Tibshirani, 1993: _An Introduction to the Bootstrap._ Chapman and
% Hall.
% * Grömping, U., 2006: Relative importance for linear regression in R: the package
% relaimpo. _J. Stat. Softw._, 17(1), 1-27, doi:10.18637/jss.v017.i01.
% * Lindeman, R. H., P. F. Merenda, and R. Z. Gold, 1980: _Introduction to Bivariate and
% Multivariate Analysis._ Scott, Foresman.
%
% *Data.* ARM user facility, EPCAPE, Scripps Pier (M1) and Mt. Soledad (S2), 15 Feb 2023
% to 14 Feb 2024. New here: the longwave of RADFLUX (datastream epcradflux1longM1.c2,
% doi:10.5439/1395157) and the balloon-borne sounding system. The others are listed in the
% shortwave script. Cite each ARM datastream with the DOI on its ARM Data Discovery page.
