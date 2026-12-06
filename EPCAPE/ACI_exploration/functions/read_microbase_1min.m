%% Reduce the ARM MICROBASE liquid-cloud profiles to column values on a 1-min grid (with a cache)
%
% DESCRIPTION:
%   MICROBASE (ARM datastream epcmicrobaseM1.c1, Scripps Pier; Wang et al.
%   2025) gives, every 4 s and every 30 m, the liquid water content (LWC)
%   and the droplet effective radius r_e of the cloud above the KAZR radar.
%   This function reads the daily files, turns every 4-s profile into a few
%   column values, and averages those onto the 1-min grid t_min of the ACI
%   scripts.
%
%   HOW MICROBASE GETS ITS NUMBERS (Wang et al. 2025, Secs. 4.2.3-4.2.5)
%     LWC   from the radar reflectivity Z, with the relation of Liao and
%           Sassen (1994), LWC = (N0 Z / 3.6)^(1/1.8) with N0 = 100 cm-3,
%           and then scaled so that the column integral equals the
%           microwave-radiometer liquid water path. At EPCAPE that is
%           stat2_lwp of mwrret1liljclouM1.c2 (the files' attribute
%           input_datastreams, and my check below). So the radar sets only
%           the SHAPE of the profile, LWC_i proportional to Z_i^0.5556
%           (their Eq. 3), and the radiometer sets the total.
%     r_e   from that LWC alone, for a log-normal size distribution of
%           width sigma = 0.35 and a FIXED droplet number N_d = 200 cm-3
%           (Frisch et al. 1995, as cited by Wang et al. 2025, Sec. 4.2.5):
%             r_e = exp(2.5 sigma^2) [3 LWC / (4 pi rho_w N_d exp(4.5 sigma^2))]^(1/3)
%           (their Eq. 4; exp(2.5 sigma^2) = 1.358).
%
%   !! The MICROBASE r_e therefore holds NO information on the droplet
%   number. At a given LWC it is the same whatever the aerosol. (My check,
%   4 Dec 2026: on 3 Jul 2023 every liquid gate matches the formula above,
%   with N_d = 200 cm-3 and sigma = 0.35, to 4 decimal places.)
%
%   THE COLUMN VALUES OF ONE PROFILE (definitions mine)
%   With w_i the integration weight of gate i (see below), LWC in g m-3 and
%   r_e in micrometers:
%     lwp_gm2  = sum_i w_i LWC_i                                     (g m-2)
%     tau      = (3 / (2 rho_w)) sum_i w_i LWC_i / r_e,i                 (unitless)
%     re_col   = sum_i w_i LWC_i / sum_i (w_i LWC_i / r_e,i)
%              = (3 / (2 rho_w)) lwp / tau                              (um)
%   tau is the visible optical depth the profile implies: the extinction of
%   each gate, beta = 3 Q_ext LWC / (4 rho_w r_e) with Q_ext = 2 (Grosvenor
%   et al. 2018, Eq. 6), summed over the column. re_col is the effective
%   radius of the vertically uniform cloud with the same lwp and tau. That
%   is how the MFRSR product defines its effective radius, LWP =
%   (2/3) rho_w tau r_e (Turner et al. 2021, Sec. 4.0), so re_col is the
%   MICROBASE value to compare with the MFRSR one. Combining the two
%   published relations into re_col is my derivation. In these units
%   3 / (2 rho_w) = 1.5 um per g m-2 (rho_w = 10^6 g m-3; my unit
%   conversion).
%
%   Also returned: re_top (r_e of the highest liquid gate), re_max (the
%   largest r_e of the column), the heights of the lowest and highest
%   liquid gate, the depth between them, the number of separate liquid
%   layers, and where in the layer the LWC peaks (peak_pos: 0 = lowest
%   liquid gate, 1 = highest). In an adiabatic cloud the LWC increases with
%   height (Grosvenor et al. 2018, Eq. 9), so peak_pos near 1; MICROBASE's
%   LWC follows Z^0.5556, and a few drizzle drops raise Z strongly, so a
%   peak lower in the layer hints at drizzle (my inference).
%
%   INTEGRATION WEIGHTS
%   MICROBASE integrates the LWC of each cloud layer with the trapezoid
%   rule (Wang et al. 2025, Sec. 4.2.3): the first and last gate of a layer
%   count half a gate (15 m), the others a whole gate (30 m). A layer of a
%   single gate therefore integrates to zero. With these weights lwp_gm2
%   equals stat2_lwp of mwrret1liljclouM1.c2 to within 1 % in 97 % of the
%   profiles of 15 Jul 2023 (my check, 4 Dec 2026). A plain sum over the
%   gates is 19 % larger (median), because the layers are only a few gates
%   deep. The same weights are used for tau, so that re_col and lwp are
%   consistent.
%
%   QUALITY CONTROL
%   The QC bits of liquid_effective_radius (read from the file attributes;
%   numbered from 1 as in bitget):
%     1 radar signal possibly out of detection range   (Indeterminate)
%     2 radar signal contains possible clutter          (Indeterminate)
%     3 value outside the min/max range (1.46-16 um)    (Indeterminate)
%     4 bad or questionable MWR liquid water path       (Indeterminate)
%     5 liquid precipitation indicated by precip flag   (Indeterminate)
%     6 bad or missing radar signal                     (Bad)
%   A profile is rejected when any of the bits in opt.rejectBits is set in
%   any of its liquid gates, or when any gate below opt.maxHeight_m is
%   missing (-9999). The other bits are kept, and the share of the column
%   liquid in gates with bit 2 (clutter_share) or bit 3 (range_share) is
%   returned so that the analysis can test them. Values of r_e above 16 um
%   are kept in the file (with bit 3 set), and they are kept here.
%
%   FROM 4-S PROFILES TO MINUTES
%   A minute gets the mean of the column values of its valid profiles that
%   contain liquid, and only if at least opt.minProfiles such profiles
%   exist (of the 15 in a minute). Profiles without liquid are not averaged
%   in as zeros, because the comparison is about the cloud when there is
%   cloud (my choice). n_prof and n_liq say how many profiles were valid
%   and how many had liquid.
%
%   Reading the year of files (365) took 90 s from the external drive on
%   4 Dec 2026. The result is saved to opt.cacheFile and loaded from there
%   the next time, if it was built with the same options.
%
% INPUTS:
%   folder - folder with the daily files epcmicrobaseM1.c1.YYYYMMDD.000000.nc.
%            Files starting with "._" (macOS metadata on exFAT drives) are skipped.
%   t_min  - the 1-min grid (datetime column, minute starts, UTC)
%   opt    - struct with the fields
%       maxHeight_m    only gates whose center is below this height are
%                      read and integrated (m above ground)
%       minProfiles    fewest valid 4-s profiles with liquid for a minute
%                      to get a value (1-15)
%       rejectBits     QC bits that reject a profile (see above), e.g. [4 5 6]
%       cacheFile      .mat file to load from / save to ("" = no cache)
%       rebuildCache   true = ignore the cache and read the files again
%
% OUTPUTS:
%   B - table with one row per grid minute (NaN where no value):
%       re_col_um      column-equivalent effective radius (um)
%       re_top_um      r_e of the highest liquid gate (um)
%       re_max_um      largest r_e in the column (um)
%       tau            optical depth implied by the profile (unitless)
%       lwp_gm2        column liquid water (g m-2)
%       base_m, top_m  center height of the lowest / highest liquid gate (m above ground)
%       depth_m        top_m - base_m + 30 m (m)
%       n_layers       number of separate runs of liquid gates
%       peak_pos       height of the LWC maximum within the layer (0 = base, 1 = top)
%       clutter_share  share of lwp in gates with QC bit 2 (0-1)
%       range_share    share of lwp in gates with QC bit 3 (0-1)
%       n_prof         number of valid 4-s profiles in the minute
%       n_liq          number of those that contain liquid
%
% REFERENCES:
%   Wang, M., K. Johnson, A. Zhou, S. E. Giangrande, and M. Jensen, 2025:
%     Continuous Baseline Microphysical Retrieval (MICROBASE) Value-Added
%     Product Report. U.S. DOE ARM User Facility, DOE/SC-ARM-TR-095.
%   Liao, L., and K. Sassen, 1994: Investigation of relationships between
%     Ka-band radar reflectivity and ice and liquid water contents. Atmos.
%     Res., 34, 231-248, doi:10.1016/0169-8095(94)90094-9.
%   Frisch, A. S., C. W. Fairall, and J. B. Snider, 1995: Measurement of
%     stratus cloud and drizzle parameters in ASTEX with a K-alpha-band
%     Doppler radar and a microwave radiometer. J. Atmos. Sci., 52,
%     2788-2799 (as cited by Wang et al. 2025; not read here).
%   Grosvenor, D. P., and coauthors, 2018: Remote sensing of droplet number
%     concentration in warm clouds. Rev. Geophys., 56, 409-453,
%     doi:10.1029/2017RG000593.
%   Turner, D. D., Q. Min, C. Lo, D. Zhang, and K. Gaustad, 2021: Cloud
%     Optical Properties from the Multifilter Shadowband Radiometer
%     (MFRSRCLDOD): An ARM Value-Added Product. DOE/SC-ARM-TR-047.
%   ARM data: MICROBASE, EPCAPE M1, doi:10.5439/1900609 (from the files).
%
% By Andrew John Buggee, with help from Claude
%%

function B = read_microbase_1min(folder, t_min, opt)


% Raise this number whenever the contents of the cache change (a new
% column, a different definition), so that an old cache is rebuilt.
cache_version = 1;

t_min = t_min(:);
n_min = numel(t_min);



% -------------------------------------------------------------------
% -------------------- Use the cache if it is valid -----------------
% -------------------------------------------------------------------

use_cache = isfield(opt, 'cacheFile') && strlength(string(opt.cacheFile)) > 0;

if use_cache && isfile(opt.cacheFile) && ~opt.rebuildCache

    cached = load(opt.cacheFile, 'B', 'cacheInfo');
    info = cached.cacheInfo;

    % valid only for this version, these options and this grid
    same = info.version == cache_version && ...
           info.maxHeight_m == opt.maxHeight_m && ...
           info.minProfiles == opt.minProfiles && ...
           isequal(sort(info.rejectBits(:))', sort(opt.rejectBits(:))') && ...
           height(cached.B) == n_min && info.t_first == t_min(1);

    if same
        fprintf('Loaded the MICROBASE 1-min values from the cache %s\n  (built %s)\n', opt.cacheFile, info.built);
        B = cached.B;
        return
    end

    fprintf('The MICROBASE cache is from an older version or other options. Reading the files again.\n');

end



% -------------------------------------------------------------------
% ------------------------- Find the files --------------------------
% -------------------------------------------------------------------

if ~isfolder(folder)
    error([newline, 'read_microbase_1min: folder not found: %s', newline, ...
           '(is the external drive connected?)', newline], folder);
end

listing = dir(fullfile(folder, 'epcmicrobaseM1.c1.*.nc'));
names = string({listing.name});
names = sort(names(~startsWith(names, "._")));          % skip macOS "._" metadata files

if isempty(names)
    error([newline, 'read_microbase_1min: no epcmicrobaseM1.c1.*.nc files in %s', newline], folder);
end



% -------------------------------------------------------------------
% ----------------------- Accumulators per minute -------------------
% -------------------------------------------------------------------

% the column values that are averaged over the liquid profiles of a minute
col_names = ["re_col_um" "re_top_um" "re_max_um" "tau" "lwp_gm2" "base_m" "top_m" ...
             "depth_m" "n_layers" "peak_pos" "clutter_share" "range_share"];
n_col = numel(col_names);

col_sum = zeros(n_min, n_col);      % sum of each column value over the liquid profiles
col_n   = zeros(n_min, n_col);      % number of finite values behind each sum
n_liq   = zeros(n_min, 1);          % number of valid profiles with liquid
n_prof  = zeros(n_min, 1);          % number of valid profiles

grid_start = t_min(1);
grid_end   = t_min(end) + minutes(1);

dz_m = 30;                          % gate spacing of the KAZR-ARSCL grid (m); checked below



% -------------------------------------------------------------------
% ------------------------- Read every day --------------------------
% -------------------------------------------------------------------

fprintf('Reading %d MICROBASE files from %s ...\n', numel(names), folder);
t_read = tic;

for ff = 1:numel(names)

    file = fullfile(folder, names(ff));

    % ----- time: "seconds since YYYY-MM-DD[ hh:mm:ss]" (UTC) -----
    units = string(ncreadatt(file, 'time', 'units'));
    tok = regexp(units, 'seconds since (\d{4}-\d{2}-\d{2})', 'tokens', 'once');
    if isempty(tok)
        error([newline, 'read_microbase_1min: unexpected time units "%s" in %s', newline], units, names(ff));
    end
    t0 = datetime(tok{1}, 'InputFormat', 'yyyy-MM-dd');
    t = t0 + seconds(double(ncread(file, 'time')));
    t = t(:);

    % skip a day that lies outside the grid
    if t(end) < grid_start || t(1) >= grid_end
        continue
    end

    % ----- heights: read only the gates below opt.maxHeight_m -----
    z_m = double(ncread(file, 'height'));
    z_m = z_m(:);
    if any(abs(diff(z_m) - dz_m) > 1e-3)
        error([newline, 'read_microbase_1min: the gates of %s are not %g m apart', newline], names(ff), dz_m);
    end
    n_z = find(z_m < opt.maxHeight_m, 1, 'last');
    z_m = z_m(1:n_z);

    % MATLAB reads the (time, height) variables as [height x time]
    lwc = double(ncread(file, 'liquid_water_content',       [1 1], [n_z Inf]));   % g m-3
    re  = double(ncread(file, 'liquid_effective_radius',    [1 1], [n_z Inf]));   % um
    qc  = double(ncread(file, 'qc_liquid_effective_radius', [1 1], [n_z Inf]));

    % ----- which profiles can be used -----
    missing = lwc == -9999 | isnan(lwc);                 % -9999 is the file's missing value
    liq = ~missing & lwc > 0;                            % gates with liquid

    reject = any(missing, 1);                            % any missing gate below maxHeight
    for b = opt.rejectBits
        reject = reject | any(liq & bitget(qc, b) > 0, 1);
    end

    % a liquid gate must have a positive radius (true in every file checked)
    reject = reject | any(liq & ~(re > 0), 1);

    valid = ~reject;

    % ----- trapezoid weights within each run of liquid gates -----
    above = [liq(2:end, :); false(1, size(liq, 2))];     % the gate above is liquid
    below = [false(1, size(liq, 2)); liq(1:end-1, :)];   % the gate below is liquid
    w = dz_m * liq;                                      % whole gate (m)
    w(liq & ~above) = w(liq & ~above) - dz_m / 2;        % top gate of a run counts half
    w(liq & ~below) = w(liq & ~below) - dz_m / 2;        % bottom gate of a run counts half

    L = lwc;   L(~liq) = 0;                              % LWC with zeros outside the cloud
    R = re;    R(~liq) = Inf;                            % so that L / R = 0 outside the cloud

    % ----- column values of every profile -----
    lwp   = sum(w .* L, 1);                              % g m-2
    s_ext = sum(w .* L ./ R, 1);                         % g m-2 per um
    tau   = 1.5 * s_ext;                                 % (3 / (2 rho_w)) = 1.5 um per g m-2
    re_col = lwp ./ s_ext;                               % um

    has_liq = valid & lwp > 0;                           % a lone liquid gate integrates to 0

    % lowest and highest liquid gate
    any_liq = any(liq, 1);
    [~, k_lo] = max(liq, [], 1);
    [~, k_hi_rev] = max(flipud(liq), [], 1);
    k_hi = n_z - k_hi_rev + 1;
    k_lo(~any_liq) = 1;   k_hi(~any_liq) = 1;            % placeholders, masked by has_liq

    n_t = numel(t);
    idx_hi = sub2ind([n_z n_t], k_hi, 1:n_t);
    re_top = re(idx_hi);                                 % r_e of the highest liquid gate
    re_max = max(re .* liq, [], 1);                      % largest r_e of the column

    base = z_m(k_lo)';                                   % m above ground
    top  = z_m(k_hi)';
    depth = top - base + dz_m;
    n_layers = sum(liq & ~below, 1);                     % number of runs of liquid gates

    [~, k_peak] = max(L, [], 1);                         % gate of the LWC maximum
    span = top - base;
    peak_pos = (z_m(k_peak)' - base) ./ span;
    peak_pos(span <= 0) = NaN;                           % one-gate layer: undefined

    clutter = liq & bitget(qc, 2) > 0;
    out_rng = liq & bitget(qc, 3) > 0;
    clutter_share = sum(w .* L .* clutter, 1) ./ lwp;
    range_share   = sum(w .* L .* out_rng, 1) ./ lwp;

    vals = [re_col; re_top; re_max; tau; lwp; base; top; depth; n_layers; peak_pos; ...
            clutter_share; range_share]';                % [n_t x n_col]

    % ----- accumulate onto the 1-min grid -----
    % minute [t, t + 1 min) holds the profile; 1e-9 guards the round-off at a boundary
    row = floor(seconds(t - grid_start) / 60 + 1e-9) + 1;
    in_grid = row >= 1 & row <= n_min;

    keep_v = in_grid & valid(:);
    n_prof = n_prof + accumarray(row(keep_v), 1, [n_min 1]);

    keep_l = in_grid & has_liq(:);
    n_liq = n_liq + accumarray(row(keep_l), 1, [n_min 1]);
    for cc = 1:n_col
        % only finite values count (peak_pos is NaN for a one-gate layer)
        x = vals(:, cc);
        ok = keep_l & isfinite(x);
        col_sum(:, cc) = col_sum(:, cc) + accumarray(row(ok), x(ok), [n_min 1]);
        col_n(:, cc)   = col_n(:, cc)   + accumarray(row(ok), 1,     [n_min 1]);
    end

    if mod(ff, 30) == 0
        fprintf('  %d of %d files (%.0f s)\n', ff, numel(names), toc(t_read));
    end

end

fprintf('  done: %d files in %.0f s\n', numel(names), toc(t_read));



% -------------------------------------------------------------------
% --------------------------- Minute means --------------------------
% -------------------------------------------------------------------

B = array2table(col_sum ./ col_n, 'VariableNames', cellstr(col_names));   % 0/0 = NaN
B.n_prof = n_prof;
B.n_liq  = n_liq;

% too few profiles with liquid: no value for the minute
too_few = n_liq < opt.minProfiles;
for cc = 1:n_col
    B.(col_names(cc))(too_few) = NaN;
end



% -------------------------------------------------------------------
% ---------------------------- Save ---------------------------------
% -------------------------------------------------------------------

if use_cache
    cacheInfo.version     = cache_version;
    cacheInfo.maxHeight_m = opt.maxHeight_m;
    cacheInfo.minProfiles = opt.minProfiles;
    cacheInfo.rejectBits  = opt.rejectBits;
    cacheInfo.t_first     = t_min(1);
    cacheInfo.n_files     = numel(names);
    cacheInfo.folder      = string(folder);
    cacheInfo.built       = string(datetime('now', 'Format', 'yyyy-MM-dd HH:mm'));
    save(opt.cacheFile, 'B', 'cacheInfo', '-v7.3');
    fprintf('Saved the MICROBASE 1-min values to %s\n', opt.cacheFile);
end


end
