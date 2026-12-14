%% Temperature and pressure inside the cloud, from ARM's interpolated soundings, on a 1-min grid
%
% DESCRIPTION:
%   ARM's INTERPOLATEDSONDE product (epcinterpolatedsondeM1.c1, one file per
%   day; Jensen et al., doi:10.5439/1095316) interpolates the radiosondes in
%   time to a 1-min x 20-m grid of temperature, pressure and humidity. For
%   every minute of the 1-min grid that has a cloud base and a cloud top,
%   this function returns the temperature and the pressure at the heights
%
%       z_j = base + zstar_j * (top - base),      zstar_j in [0, 1],
%
%   i.e. at fixed fractions of the cloud depth (zstar = 0 is cloud base,
%   1 is cloud top). These levels are what compute_adiabaticity_Wood2005.m
%   needs to evaluate the adiabatic rate of increase of liquid water with
%   height, Gamma_ad, at the mean in-cloud temperature and pressure, as
%   Wood (2005, Sec. 3b) does (see scene_adiabaticity.m).
%
%   HEIGHTS. The interpolated-sonde heights are in km above mean sea level
%   (variable "height", comment "distance above mean sea level"), and the
%   site altitude is in "alt" (m). The cloud base and top of the 1-min grid
%   are in m above ground, so the sonde heights are converted with
%   z_agl = 1000 * height - alt.
%
%   QUALITY CONTROL. Values with a non-zero qc_temp / qc_bar_pres (in the
%   files checked, only bit 3, "data value not available", occurs) or equal
%   to the missing value -9999 become NaN.
%
%   TIME. The value of a minute is the sonde field at the middle of the
%   minute (minute start + 30 s), interpolated linearly in time and height
%   (griddedInterpolant). Minutes of days without a file stay NaN; the
%   column has_sonde says which minutes had a file.
%
%   Only the heights below 4 km above ground are read (the scenes have
%   cloud tops below 3 km), which keeps the reading fast.
%
%   CACHE. The result is saved to cache_file together with the base, top
%   and zstar it was computed for, and reused only when all three, the
%   folder and the cache version are the same.
%
% INPUTS:
%   folder      - folder with the daily epcinterpolatedsondeM1.c1.*.nc files
%   t_min       - the 1-min grid (datetime column, UTC, minute starts)
%   base_m      - cloud base of every minute (m above ground; NaN = none)
%   top_m       - cloud top of every minute (m above ground; NaN = none)
%   zstar       - row vector of fractions of the cloud depth (0-1)
%   cache_file  - .mat file for the cache ("" = no cache)
%   rebuild     - true = ignore the cache and read the files again
%
% OUTPUTS:
%   C - struct with the fields
%       temp_C     [n_min x numel(zstar)] temperature at the levels (deg C)
%       pres_hPa   [n_min x numel(zstar)] pressure at the levels (hPa)
%       has_sonde  [n_min x 1] true where an interpolated-sonde file covers the minute
%       zstar      the fractions used
%       n_files    number of daily files found
%
% DEPENDENCIES: nc_time_utc.m
%
% By Andrew John Buggee, with help from Claude
%%

function C = read_interpsonde_cloud_levels_1min(folder, t_min, base_m, top_m, zstar, cache_file, rebuild)

% raise this number whenever the contents of the cache change
cache_version = 1;

maxHeight_m = 4000;                  % read the sonde fields up to this height above ground (m)

t_min  = t_min(:);
base_m = base_m(:);
top_m  = top_m(:);
zstar  = zstar(:)';
n_min  = numel(t_min);
n_lev  = numel(zstar);
use_cache = strlength(string(cache_file)) > 0;


% ----- use the cache if it is valid -----
if use_cache && isfile(cache_file) && ~rebuild
    cached = load(cache_file, 'C', 'cacheInfo');
    info = cached.cacheInfo;
    same = info.version == cache_version && strcmp(info.folder, char(folder)) && ...
           info.t_first == t_min(1) && info.n_min == n_min && isequal(info.zstar, zstar) && ...
           isequaln(info.base_m, base_m) && isequaln(info.top_m, top_m);
    if same
        fprintf('Loaded the in-cloud temperature and pressure from the cache %s\n  (built %s)\n', cache_file, info.built);
        C = cached.C;
        return
    end
    fprintf('The interpolated-sonde cache was built for other cloud boundaries or settings. Reading the files again.\n');
end


% ----- the daily files -----
files = dir(fullfile(folder, 'epcinterpolatedsondeM1.c1.*.nc'));
if isempty(files)
    error([newline, 'read_interpsonde_cloud_levels_1min: no interpolated-sonde files in %s', newline], folder);
end

C = struct();
C.temp_C    = nan(n_min, n_lev);
C.pres_hPa  = nan(n_min, n_lev);
C.has_sonde = false(n_min, 1);
C.zstar     = zstar;
C.n_files   = numel(files);

% minutes that have both cloud boundaries
need = isfinite(base_m) & isfinite(top_m) & top_m > base_m;

% the grid as UTC clock readings without a time zone, for the comparisons below
t_grid = t_min;
if ~isempty(t_grid.TimeZone)
    t_grid.TimeZone = 'UTC';
    t_grid.TimeZone = '';
end

tic
fprintf('Reading %d interpolated-sonde files from %s ...\n', numel(files), folder);
for ff = 1:numel(files)

    file = fullfile(files(ff).folder, files(ff).name);

    % the UTC day of the file, from its name (epcinterpolatedsondeM1.c1.YYYYMMDD.hhmmss.nc)
    day_str = regexp(files(ff).name, '\.(\d{8})\.\d{6}\.nc$', 'tokens', 'once');
    if isempty(day_str)
        continue
    end
    day0 = datetime(day_str{1}, 'InputFormat', 'yyyyMMdd');
    in_day = t_grid >= day0 & t_grid < day0 + days(1);
    C.has_sonde(in_day) = true;

    rows = find(in_day & need);
    if isempty(rows)
        continue
    end

    % ----- read the fields below maxHeight_m -----
    height_km = double(ncread(file, 'height'));                  % km above mean sea level
    alt_m     = double(ncread(file, 'alt'));                     % site altitude, m above mean sea level
    z_agl_m   = 1000 * height_km(:) - alt_m;                     % m above ground
    n_z = find(z_agl_m <= maxHeight_m, 1, 'last');

    t_file = nc_time_utc(file, 'time');                          % UTC clock, no time zone
    t_sec  = seconds(t_file - day0);

    % stored as (time, height) in netCDF, i.e. (height x time) in MATLAB order
    temp  = double(ncread(file, 'temp',        [1 1], [n_z Inf]));   % deg C
    qcT   = double(ncread(file, 'qc_temp',     [1 1], [n_z Inf]));
    pres  = double(ncread(file, 'bar_pres',    [1 1], [n_z Inf]));   % kPa
    qcP   = double(ncread(file, 'qc_bar_pres', [1 1], [n_z Inf]));
    temp(qcT ~= 0 | temp <= -9998) = NaN;
    pres(qcP ~= 0 | pres <= -9998) = NaN;
    pres = 10 * pres;                                            % kPa -> hPa

    % interpolants over (time, height); the grid of the file is regular in both
    FT = griddedInterpolant({t_sec(:), z_agl_m(1:n_z)}, temp', 'linear', 'none');
    FP = griddedInterpolant({t_sec(:), z_agl_m(1:n_z)}, pres', 'linear', 'none');

    % query: the middle of each minute, at the fractions zstar of the cloud depth
    t_q = seconds(t_grid(rows) - day0) + 30;                     % s since the start of the day
    z_q = base_m(rows) + (top_m(rows) - base_m(rows)) * zstar;   % [n_rows x n_lev], m above ground
    T_q = repmat(t_q, 1, n_lev);

    C.temp_C(rows, :)   = FT(T_q, z_q);
    C.pres_hPa(rows, :) = FP(T_q, z_q);

end
fprintf('  done in %.0f s: %d of %d minutes with cloud boundaries are on a day with a sonde file\n', ...
        toc, nnz(need & C.has_sonde), nnz(need));


% ----- save the cache -----
if use_cache
    cacheInfo = struct('version', cache_version, 'folder', char(folder), 't_first', t_min(1), 'n_min', n_min, ...
                       'zstar', zstar, 'base_m', base_m, 'top_m', top_m, ...
                       'built', string(datetime('now'), 'yyyy-MM-dd HH:mm'));
    save(cache_file, 'C', 'cacheInfo', '-v7.3');
    fprintf('  saved to %s\n', cache_file);
end

end
