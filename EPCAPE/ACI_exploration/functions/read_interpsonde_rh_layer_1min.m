%% Lowest saturated layer (RH >= a threshold) in the interpolated soundings, every minute (with a cache)
%
% DESCRIPTION:
%   A cloud base and cloud top from the soundings alone, on the 1-min grid of
%   the ACI scripts. ARM's INTERPOLATEDSONDE product (epcinterpolatedsondeM1.c1,
%   one file per day, 1-min time steps, 20 m height steps in the lowest 3 km)
%   interpolates the radiosonde profiles in time between launches. For every
%   minute this function finds the lowest saturated layer in the profile of
%   that minute:
%
%     base_m  the first level more than 30 m above ground where RH >= rh_thr_pct
%     top_m   the last level of the unbroken run of levels with RH >= rh_thr_pct
%             that starts at base_m (on the 20 m grid, "unbroken" means that
%             every 20 m level from base to top is saturated)
%
%   Only levels below 3000 m above ground are searched. A minute without such a
%   layer, or on a day without a file, gets NaN.
%
%   THE RULE. It is the rule of my function read_sonde_cloud_boundaries.m,
%   which applies it to the individual launches (1-s samples, gaps of up to
%   20 m bridged; my choice of method), so the two can be compared directly.
%   It is NOT the Wang and Rossow (1995) method of my older script
%   Hyperspectral_Cloud_Retrievals/VOCALS_REx/vocals_rex_data/radiosonde/
%   composite_radiosonde_analysis.m. That method looks for cloud where
%   RH >= 87 % (or 84-87 % with a rise of more than 3 % over the three levels
%   below) and ends the cloud where RH falls below 84 %, so its layers start
%   lower and are deeper than a 98 % layer. Setting rh_thr_pct = 87 here
%   reproduces only its main threshold, not its other criteria.
%
%   A CAUTION (my inference, not checked against the product documentation):
%   between two launches the profile of a minute is a time interpolation of
%   the two launches, so a saturated layer whose height changed between the
%   launches is blurred, and the RH of its levels can fall below the threshold.
%   Far from a launch the layer found here can therefore be too thin or
%   missing. Checked against the launches (read_sonde_cloud_boundaries.m) on
%   14 Dec 2026: two minutes after each of the 411 launches that have a layer
%   in both, the layer found here has a median depth of 220 m against 229 m
%   in the launch, with bases 7 m and tops 6 m apart (medians), so the
%   product and this rule reproduce the launches; the blurring concerns only
%   the minutes between launches.
%
%   CACHE. The result is saved to cache_file and reused when it was built from
%   the same folder, threshold, 1-min grid and cache version.
%
% INPUTS:
%   folder      - folder with the epcinterpolatedsondeM1.c1.*.nc files
%   t_min       - the 1-min grid (datetime column, UTC, minute starts)
%   rh_thr_pct  - RH threshold of the saturated layer (%), e.g. 98
%   cache_file  - .mat file for the cache ("" = no cache)
%   rebuild     - true = ignore the cache and read the files again
%
% OUTPUTS:
%   R - struct with one element per minute of t_min:
%       base_m, top_m   cloud base and top (m above ground; NaN = none)
%       has_file        true on a day with an interpolated-sonde file
%       n_files         number of files read
%
% DEPENDENCIES: nc_time_utc.m
%
% By Andrew John Buggee, with help from Claude
%%

function R = read_interpsonde_rh_layer_1min(folder, t_min, rh_thr_pct, cache_file, rebuild)

% raise this number whenever the contents of the cache change
cache_version = 2;                   % 2: adjacent 20 m levels are joined (version 1 split them; see maxGap_m)

maxHeight_m = 3000;                  % search for the layer below this height above ground (m)
minHeight_m = 30;                    % ... and above this one, as in read_sonde_cloud_boundaries.m (m)
maxGap_m    = 25;                    % largest step between two saturated levels of one layer (m). The levels
                                     % are 20 m apart, but the heights are stored in single precision, so a
                                     % step can be 20.0001 m: 25 m joins adjacent levels and bridges none missing

t_min = t_min(:);
n_min = numel(t_min);
use_cache = strlength(string(cache_file)) > 0;


% ----- use the cache if it is valid -----
if use_cache && isfile(cache_file) && ~rebuild
    cached = load(cache_file, 'R', 'cacheInfo');
    info = cached.cacheInfo;
    same = info.version == cache_version && strcmp(info.folder, char(folder)) && ...
           info.rh_thr_pct == rh_thr_pct && info.t_first == t_min(1) && info.n_min == n_min;
    if same
        fprintf('Loaded the RH >= %g %% sonde layer from the cache %s\n  (built %s)\n', rh_thr_pct, cache_file, info.built);
        R = cached.R;
        return
    end
    fprintf('The sonde-layer cache was built for another threshold or grid. Reading the files again.\n');
end


% ----- the daily files -----
files = dir(fullfile(folder, 'epcinterpolatedsondeM1.c1.*.nc'));
files = files(~startsWith({files.name}, '._'));        % skip macOS resource-fork files
if isempty(files)
    error([newline, 'read_interpsonde_rh_layer_1min: no interpolated-sonde files in %s', newline], folder);
end

R = struct();
R.base_m   = nan(n_min, 1);
R.top_m    = nan(n_min, 1);
R.has_file = false(n_min, 1);
R.n_files  = numel(files);

% the grid as UTC clock readings without a time zone, for the comparisons below
t_grid = t_min;
if ~isempty(t_grid.TimeZone)
    t_grid.TimeZone = 'UTC';
    t_grid.TimeZone = '';
end

tic
fprintf('Reading the RH profiles of %d interpolated-sonde files from %s ...\n', numel(files), folder);
for ff = 1:numel(files)

    file = fullfile(files(ff).folder, files(ff).name);

    % ----- heights (m above ground) of the levels that are searched -----
    height_km = double(ncread(file, 'height'));                  % km above mean sea level
    alt_m     = double(ncread(file, 'alt'));                     % site altitude, m above mean sea level
    z_agl_m   = 1000 * height_km(:) - alt_m;                     % m above ground
    n_z = find(z_agl_m <= maxHeight_m, 1, 'last');
    z_m = z_agl_m(1:n_z);

    % ----- relative humidity, stored as (time, height) in netCDF = (height x time) here -----
    rh   = double(ncread(file, 'rh',    [1 1], [n_z Inf]));      % %
    qcRh = double(ncread(file, 'qc_rh', [1 1], [n_z Inf]));
    rh(qcRh ~= 0 | rh <= -9998) = NaN;                           % failed QC = unknown = not saturated below

    % the rows of the 1-min grid for the times of the file (the file's times are mid-minute, hh:mm:30)
    t_file = nc_time_utc(file, 'time');                          % UTC clock, no time zone
    [found, row] = ismember(dateshift(t_file(:), 'start', 'minute'), t_grid);
    R.has_file(row(found)) = true;

    % ----- the lowest saturated layer of every minute of the file -----
    sat = rh >= rh_thr_pct & z_m > minHeight_m;                  % NaN compares false
    for jj = find(found(:))'
        kb = find(sat(:, jj), 1, 'first');
        if isempty(kb)
            continue
        end
        kt = kb;
        while kt < n_z
            nxt = find(sat((kt + 1):end, jj), 1, 'first');
            if isempty(nxt) || z_m(kt + nxt) - z_m(kt) > maxGap_m
                break
            end
            kt = kt + nxt;
        end
        R.base_m(row(jj)) = z_m(kb);
        R.top_m(row(jj))  = z_m(kt);
    end

end
fprintf('  done in %.0f s: %d minutes on a day with a file, %d of them with a layer\n', ...
        toc, nnz(R.has_file), nnz(isfinite(R.base_m)));


% ----- save the cache -----
if use_cache
    cacheInfo = struct('version', cache_version, 'folder', char(folder), 'rh_thr_pct', rh_thr_pct, ...
                       't_first', t_min(1), 'n_min', n_min, 'built', string(datetime('now'), 'yyyy-MM-dd HH:mm'));
    save(cache_file, 'R', 'cacheInfo', '-v7.3');
    fprintf('  saved to %s\n', cache_file);
end

end
