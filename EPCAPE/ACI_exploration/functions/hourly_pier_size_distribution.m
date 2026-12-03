%% Hourly aerosol size-distribution quantities at the Scripps Pier from the posted lognormal mode fits
%
% DESCRIPTION:
%   Dedrick et al. (2026) fitted three lognormal modes (Aitken,
%   accumulation, coarse) to every 5-min merged SMPS + APS particle number
%   size distribution measured at the Scripps Pier, and sorted the
%   distributions into shape classes with k-means clustering. The fits are
%   posted in EPCAPE_PSD_fits.txt (local name bb2743661p_32_1_PSD_fits.txt;
%   Berta et al. 2025).
%
%   This function reduces the 5-min fits to one row per hour [h, h + 1):
%
%     nacc_cm3   accumulation-mode number concentration (cm-3), the median
%                of the hour's 5-min fits. The accumulation mode holds the
%                particles large enough to act as cloud condensation nuclei
%                at the low supersaturations of stratocumulus, so it is the
%                aerosol measure used in most of the aerosol-cloud
%                interaction literature (written N_acc there).
%     nait_cm3   Aitken-mode number concentration (cm-3), hourly median
%     dhm_um     Hoppel minimum diameter (micrometers), hourly median: the
%                dip between the Aitken and accumulation modes that cloud
%                processing leaves (Hoppel et al. 1986)
%     cluster    the hour's size-distribution class, the most frequent
%                class of its 5-min distributions:
%                   1 = broad accumulation, 2 = bimodal, 3 = broad Aitken
%                (numbering from the read-me file posted with the data,
%                the same as in Table 2 of Dedrick et al. 2026; the read-me
%                also lists a class 4, "indeterminant or noisy", which no
%                Pier row of this file carries). NaN when the hour has no
%                classified distribution, or when the most frequent class
%                holds fewer than MinClusterShare of them.
%     n_fits     number of 5-min fits behind the hour (0-12)
%
%   THREE THINGS ABOUT THE POSTED FILE THAT SHAPE THE RESULT (all counts were
%   made on the file on 1 Dec 2026):
%
%   1. MODE FITS EXIST ONLY FOR THE BIMODAL AND BROAD-AITKEN CLASSES. Of the
%      77,716 classified 5-min Pier distributions, the 28,403 of class 2
%      and the 19,464 of class 3 all have fitted modes and a Hoppel minimum;
%      the 29,849 of class 1 (broad accumulation) and the 27,405 rows
%      without a class have none (every fit column is NaN). This is how the
%      fits were made, not a fault in the file:
%        - Dedrick et al. (2026, supplement Text S2) count both peaks of a
%          broad-accumulation distribution as one accumulation mode, "since
%          there is no objectively distinguishable gap between them". Their
%          Table 2 (p. 1067) lists no Aitken mode and no Hoppel minimum for
%          that class, and its footnote b says the accumulation-mode values
%          of that class are integrated from 10 nm to the mean diameter of
%          the coarse mode. Those are not mode fits and they are a
%          different quantity: 3107 +/- 1763 cm-3 at the Pier, against
%          638 +/- 573 (bimodal) and 536 +/- 584 (broad Aitken).
%        - Jeramy Dedrick's processing code sets every 5-min mode fit and
%          Hoppel minimum to NaN unless the distribution is in cluster 2 or
%          3 (the step headed "Filter by bimodality", lines 427-451 of the
%          local copy EPCAPE/supersaturation/EPCAPE_Pier_supersaturation_v5b_JD.m).
%      That the posted file was written after this filter is my inference,
%      from the exact match between the rows with fits and the two classes;
%      the read-me does not say it.
%      So nacc_cm3, nait_cm3 and dhm_um describe class-2 and class-3 aerosol
%      only. An hour classed 1 can still get a value when at least MinFits
%      of its 5-min distributions are class 2 or 3; that value then
%      describes the minority of the hour. Any analysis that uses nacc_cm3
%      therefore leaves out most broad-accumulation aerosol; the CCN counter
%      does not have this gap. A number that covers every class would have
%      to come from the size distributions themselves (for example the
%      number of particles larger than 100 nm), which this file does not hold.
%
%   2. NUMBERS STUCK AT 0, 500 OR 8000 cm-3. The accumulation-mode number is
%      within 0.01 cm-3 of one of these three values in 1.8 % of the fits,
%      and the Aitken-mode number in 13.5 % (12.6 % at 500; in 73 % of
%      those the Aitken diameter is also exactly 0.03 um).
%      The Aitken numbers are spread continuously below and above 500, so
%      500 is not a limit of the fit. I read 0 and 8000 as the bounds of the
%      fitting routine and 500 cm-3 (with 0.03 um) as a starting value that
%      the routine did not move. That reading is my inference: neither the
%      read-me nor the paper gives bounds or starting values for the number,
%      and I have not read the fitting algorithm the paper cites (Dedrick et
%      al. 2024). Worth confirming with Jeramy Dedrick. What the paper does
%      say is that the fits are bounded in diameter: 10-70 nm, 70-400 nm and
%      above 400 nm for the three modes (supplement Text S1). In this file
%      the Pier diameters span 0.010-0.060, 0.060-0.400 and 0.400-0.819 um
%      (my count), so the boundary between the Aitken and accumulation modes
%      is at 60 nm here, not 70 nm.
%      A fit is not used here when EITHER number sits on one of the three
%      values (15 % of the fits; most of them in class 3, where the Aitken
%      number is stuck in 29 %).
%
%   3. "CLOUD-FREE PERIODS". The fits exist only for cloud-free periods at
%      the site (the read-me posted with the data), i.e. not when the Pier
%      is in fog.
%
%   WHY THE MEDIAN: it keeps a few poor 5-min fits that pass the screening
%   from pulling the hourly value.
%
% INPUTS:
%   psd_file - path to bb2743661p_32_1_PSD_fits.txt
%   Optional name-value pairs:
%   'TimeRange'        [start end) of the hourly grid, default
%                      [datetime(2023,2,15) datetime(2024,2,15)] (UTC)
%   'MinFits'          3     an hour needs at least this many 5-min fits
%   'MinClusterShare'  0.5   share of the hour's classified distributions
%                            that the most frequent class must hold
%
% OUTPUTS:
%   A - hourly timetable (row time = hour start, UTC) with the variables
%       listed above
%
% DEPENDENCIES: EPCAPE/supersaturation/functions (read_posted_product.m)
%
% REFERENCES:
%   Dedrick, J. L., and coauthors, 2026: Quantitative estimates of upwind
%     and on-site particle scavenging and retrieved cloud supersaturations
%     from urban coastal stratocumulus during EPCAPE. J. Atmos. Sci., 83,
%     1061-1082, doi:10.1175/JAS-D-26-0004.1. Used here: Table 2 with its
%     footnotes, and supplement Texts S1 (mode fitting, Hoppel minimum) and
%     S2 (k-means classes).
%   Dedrick, J., L. Russell, A. I. Sedlacek III, C. Kuang, M. Zawadowicz,
%     and D. Lubin, 2024: Aerosol-correlated cloud activation for clean
%     conditions in the tropical Atlantic boundary layer during LASIC.
%     Geophys. Res. Lett., 51, e2023GL105798, doi:10.1029/2023GL105798.
%     (The mode-fitting algorithm, as cited by Dedrick et al. 2026; copied
%     from their reference list, not read by me.)
%   Berta, V., S. Han, A. Osawa, J. Dedrick, N. Maneenoi, and L. M. Russell,
%     2025: Aerosol quantification products at Mt. Soledad and Scripps Pier
%     during EPCAPE 2023-24. UC San Diego Library Digital Collections,
%     doi:10.6075/J0WM1DSC.
%   Hoppel, W. A., G. M. Frick, and R. E. Larson, 1986: Effect of
%     nonprecipitating clouds on the aerosol size distribution in the marine
%     boundary layer. Geophys. Res. Lett., 13, 125-128,
%     doi:10.1029/GL013i002p00125.
%
% By Andrew John Buggee, with help from Claude
%%

function A = hourly_pier_size_distribution(psd_file, varargin)


% -------------------------------------------------------------------
% ------------------------ Parse the inputs -------------------------
% -------------------------------------------------------------------

p = inputParser;
p.FunctionName = 'hourly_pier_size_distribution';
addParameter(p, 'TimeRange', [datetime(2023, 2, 15) datetime(2024, 2, 15)]);
addParameter(p, 'MinFits', 3, @(x) isnumeric(x) && isscalar(x) && x >= 1);
addParameter(p, 'MinClusterShare', 0.5, @(x) isnumeric(x) && isscalar(x) && x > 0 && x <= 1);
parse(p, varargin{:});
opt = p.Results;

if ~isfile(psd_file)
    error([newline, 'hourly_pier_size_distribution: file not found: %s', newline], psd_file);
end

% mode numbers that are fit bounds or starting values, not fitted values (cm-3)
stuck_values_cm3 = [0 500 8000];
stuck_tolerance  = 0.01;          % a number within 0.01 cm-3 of one of them counts as stuck
cluster_ids      = [1 2 3];       % 4 = indeterminate or noisy, ignored



% -------------------------------------------------------------------
% -------------------- Read the posted 5-min fits -------------------
% -------------------------------------------------------------------

PSD = read_posted_product(psd_file);            % timetable, 5-min rows, UTC

nacc = PSD.Pier_acc_N;                          % cm-3
nait = PSD.Pier_ait_N;                          % cm-3
dhm  = PSD.Pier_DHM;                            % micrometers
cls  = PSD.Pier_PSDkmeans;                      % 1, 2, 3, 4 or NaN

% Drop the fits in which the number of either mode is stuck on a bound or
% a starting value. All modes come from one fit, so the whole fit is
% dropped, not just the mode that is stuck.
acc_stuck = false(size(nacc));
ait_stuck = false(size(nait));
for stuck_value = stuck_values_cm3
    acc_stuck = acc_stuck | abs(nacc - stuck_value) < stuck_tolerance;
    ait_stuck = ait_stuck | abs(nait - stuck_value) < stuck_tolerance;
end
has_fit  = isfinite(nacc) & isfinite(nait);
good_fit = has_fit & ~acc_stuck & ~ait_stuck;

fprintf(['Pier size-distribution fits: %d of %d 5-min rows have a fit; %d (%.1f %%) are not used because ', ...
    'a mode number is stuck at 0, 500 or 8000 cm-3\n'], nnz(has_fit), numel(nacc), ...
    nnz(has_fit & ~good_fit), 100 * nnz(has_fit & ~good_fit) / nnz(has_fit));



% -------------------------------------------------------------------
% ---------------------- Reduce to hourly values --------------------
% -------------------------------------------------------------------

t_hour = (opt.TimeRange(1):hours(1):opt.TimeRange(2) - hours(1))';
n_h = numel(t_hour);

% hour [h, h + 1) that holds each 5-min interval start
k = floor(hours(PSD.time - opt.TimeRange(1)) + 1e-9) + 1;
in_grid = k >= 1 & k <= n_h;

use = good_fit & in_grid;
n_fits   = accumarray(k(use), 1, [n_h 1]);
nacc_cm3 = accumarray(k(use), nacc(use), [n_h 1], @median, NaN);
nait_cm3 = accumarray(k(use), nait(use), [n_h 1], @median, NaN);

use_dhm = use & isfinite(dhm);
dhm_um = accumarray(k(use_dhm), dhm(use_dhm), [n_h 1], @median, NaN);

% an hour with too few fits has no value
too_few = n_fits < opt.MinFits;
nacc_cm3(too_few) = NaN;
nait_cm3(too_few) = NaN;
dhm_um(too_few)   = NaN;

% the hour's class: count the 5-min distributions in each class, then take
% the most frequent one if it holds a large enough share
n_in_class = zeros(n_h, numel(cluster_ids));
for cc = 1:numel(cluster_ids)
    in_class = in_grid & cls == cluster_ids(cc);
    n_in_class(:, cc) = accumarray(k(in_class), 1, [n_h 1]);
end
[n_top, i_top] = max(n_in_class, [], 2);
n_classified = sum(n_in_class, 2);

cluster = cluster_ids(i_top)';
cluster(n_classified == 0 | n_top ./ n_classified < opt.MinClusterShare) = NaN;



% -------------------------------------------------------------------
% ------------------------------ Output -----------------------------
% -------------------------------------------------------------------

A = timetable(t_hour, nacc_cm3, nait_cm3, dhm_um, cluster, n_fits);
A.Properties.DimensionNames{1} = 'time';
A.Properties.VariableUnits = {'cm-3', 'cm-3', 'um', '', ''};


end
