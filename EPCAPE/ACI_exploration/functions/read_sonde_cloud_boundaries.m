%% Cloud base, cloud top, inversion and Gamma_ad of every EPCAPE radiosonde (with a cache)
%
% DESCRIPTION:
%   An independent check of the cloud boundaries that the ceilometer and the
%   KAZR radar report. ARM's PBLHT sonde product (epcpblhtsonde1mcfarlM1.c1,
%   one file per launch, about 3 launches a day at EPCAPE) carries the
%   ascent itself (pressure, temperature, relative humidity, 1-s samples)
%   and three planetary-boundary-layer heights. For every launch this
%   function returns:
%
%     base<thr>_m, top<thr>_m  the lowest saturated layer: the first level
%               (above the lowest 30 m) where RH >= thr %, and the last level
%               of the run of RH >= thr % above it (gaps of up to 20 m bridged),
%               for each threshold in rh_thresholds_pct (my choice of method).
%     inv_base_m  the lowest level above the base<first thr> where the
%               temperature rises by at least 1 K over the next 100 m (the
%               base of the capping inversion; my choice of criterion).
%     heffter_m, liuliang_m   the PBL heights of the file (Heffter 1980 and
%               Liu and Liang 2010 methods, as named in the file; the methods
%               were not checked here), converted from above sea level to
%               above the launch site.
%     lcl_m     lifting condensation level of the first (surface) sample,
%               with Bolton's (1980) LCL temperature
%                   T_L = 1 / (1/(T - 55) - ln(RH/100)/2840) + 55   (T in K)
%               (written from memory; equation number not checked) and a dry
%               adiabat, z_LCL = (T - T_L) / Gamma_d, Gamma_d = 9.8 K km-1.
%     cw_gm4, t_cloud_C, p_cloud_hPa   Gamma_ad and the mean in-cloud
%               temperature and pressure of the saturated layer at the LAST
%               threshold, from compute_adiabaticity_Wood2005.m (Wood 2005,
%               Sec. 3b: Gamma_ad at the mean in-cloud T and p).
%
%   HEIGHTS. The files carry no height, so the height above the launch site
%   is integrated from the pressure with the hypsometric equation and the
%   virtual temperature (the hypsometric equation, e.g. Wallace and Hobbs
%   2006, Ch. 3; equation number not checked):
%       z_{i+1} = z_i + (R_d Tv_mean / g) ln(p_i / p_{i+1})
%   Only a monotonic ascent is used (pressure decreasing).
%
%   CACHE. The result is saved to cache_file and reused when it was built
%   from the same folder with the same thresholds and cache version.
%
% INPUTS:
%   folder              - folder with the epcpblhtsonde1mcfarlM1.c1.*.cdf files
%   rh_thresholds_pct   - row vector of RH thresholds (%), e.g. [95 98]
%   cache_file          - .mat file for the cache ("" = no cache)
%   rebuild             - true = ignore the cache and read the files again
%
% OUTPUTS:
%   SND - table, one row per launch: t_launch (datetime, UTC, no time zone)
%         and the columns above (m above the launch site; g m-4; deg C; hPa)
%
% DEPENDENCIES: nc_time_utc.m, compute_adiabaticity_Wood2005.m
%               (Hyperspectral_Cloud_Retrievals/VOCALS_REx)
%
% By Andrew John Buggee, with help from Claude
%%

function SND = read_sonde_cloud_boundaries(folder, rh_thresholds_pct, cache_file, rebuild)

% raise this number whenever the contents of the cache change
cache_version = 1;
use_cache = strlength(string(cache_file)) > 0;
rh_thresholds_pct = rh_thresholds_pct(:)';

if use_cache && isfile(cache_file) && ~rebuild
    cached = load(cache_file, 'SND', 'cacheInfo');
    info = cached.cacheInfo;
    if info.version == cache_version && strcmp(info.folder, char(folder)) && isequal(info.thresholds, rh_thresholds_pct)
        fprintf('Loaded the radiosonde cloud boundaries from the cache %s\n  (built %s)\n', cache_file, info.built);
        SND = cached.SND;
        return
    end
    fprintf('The radiosonde cache was built for another folder or thresholds. Reading the files again.\n');
end

Rd  = 287.04;                       % J kg-1 K-1, dry air
g   = 9.81;                         % m s-2
eps_ = 0.622;                       % R_d / R_v
es_Pa = @(TC) 611.2 * exp(17.67 * TC ./ (TC + 243.5));      % saturation vapour pressure, Bolton (1980)

files = dir(fullfile(folder, '*.cdf'));
n = numel(files);
nThr = numel(rh_thresholds_pct);

t_launch = NaT(n, 1);
baseThr = nan(n, nThr);  topThr = nan(n, nThr);
inv_base_m = nan(n, 1);  heffter_m = nan(n, 1);  liuliang_m = nan(n, 1);  lcl_m = nan(n, 1);
cw_gm4 = nan(n, 1);  t_cloud_C = nan(n, 1);  p_cloud_hPa = nan(n, 1);

tic
fprintf('Reading %d radiosonde files from %s ...\n', n, folder);
for ff = 1:n

    file = fullfile(files(ff).folder, files(ff).name);
    t  = nc_time_utc(file, 'time');
    p  = double(ncread(file, 'atm_pres'));          % hPa
    T  = double(ncread(file, 'air_temp'));          % deg C
    rh = double(ncread(file, 'rh'));                % %
    alt = double(ncread(file, 'alt'));              % m above sea level (launch site)

    ok = isfinite(p) & isfinite(T) & isfinite(rh) & p > 500 & p < 1100 & T > -80 & rh >= 0;
    p = p(ok);  T = T(ok);  rh = rh(ok);  t = t(ok);
    if numel(p) < 50
        continue
    end
    keep = [true; diff(p) < 0];                     % monotonic ascent only
    p = p(keep);  T = T(keep);  rh = rh(keep);  t = t(keep);
    t_launch(ff) = t(1);

    % hypsometric height above the launch site, with the virtual temperature
    e  = min(rh, 100) / 100 .* es_Pa(T);                          % Pa
    q  = eps_ * e ./ (p * 100 - (1 - eps_) * e);                  % specific humidity (kg kg-1)
    Tv = (T + 273.15) .* (1 + 0.608 * q);                          % K
    z  = [0; cumsum(Rd * 0.5 * (Tv(2:end) + Tv(1:end - 1)) / g .* log(p(1:end - 1) ./ p(2:end)))];

    % lowest saturated layer for every threshold
    for kk = 1:nThr
        sat = rh >= rh_thresholds_pct(kk) & z < 3000;
        kb = find(sat & z > 30, 1, 'first');
        if isempty(kb)
            continue
        end
        kt = kb;
        while kt < numel(z)
            nxt = find(sat((kt + 1):end), 1, 'first');
            if isempty(nxt) || z(kt + nxt) - z(kt) > 20
                break
            end
            kt = kt + nxt;
        end
        baseThr(ff, kk) = z(kb);
        topThr(ff, kk)  = z(kt);
    end

    % base of the capping inversion: T rises by >= 1 K over the next 100 m
    if isfinite(baseThr(ff, 1))
        for ii = find(z >= baseThr(ff, 1) & z < 2500)'
            jj = find(z >= z(ii) + 100, 1, 'first');
            if ~isempty(jj) && T(jj) - T(ii) >= 1
                inv_base_m(ff) = z(ii);
                break
            end
        end
    end

    % the file's PBL heights, from above sea level to above the launch site
    heffter_m(ff)  = double(ncread(file, 'pbl_height_heffter')) - alt;
    liuliang_m(ff) = double(ncread(file, 'pbl_height_liu_liang')) - alt;

    % LCL of the surface sample (Bolton 1980; dry adiabat)
    TK = T(1) + 273.15;
    TL = 1 / (1 / (TK - 55) - log(max(rh(1), 1) / 100) / 2840) + 55;
    lcl_m(ff) = (TK - TL) / 9.8e-3;

    % Gamma_ad at the mean in-cloud state of the saturated layer of the last threshold
    b = baseThr(ff, end);  tp = topThr(ff, end);
    if isfinite(b) && tp > b + 20
        lev = z >= b & z <= tp;
        adiab = compute_adiabaticity_Wood2005(z(lev), zeros(nnz(lev), 1), T(lev), p(lev), 'base_method', 'lowest_sample');
        cw_gm4(ff)      = adiab.Gamma_ad_kg_per_m4 * 1e3;          % kg m-4 -> g m-4
        t_cloud_C(ff)   = adiab.T_mean_C;
        p_cloud_hPa(ff) = adiab.P_mean_hPa;
    end

end

SND = table(t_launch, inv_base_m, heffter_m, liuliang_m, lcl_m, cw_gm4, t_cloud_C, p_cloud_hPa);
for kk = 1:nThr
    SND.(sprintf('base%d_m', rh_thresholds_pct(kk))) = baseThr(:, kk);
    SND.(sprintf('top%d_m', rh_thresholds_pct(kk)))  = topThr(:, kk);
end
SND = SND(~isnat(SND.t_launch), :);
fprintf('  done in %.0f s: %d launches\n', toc, height(SND));

if use_cache
    cacheInfo = struct('version', cache_version, 'folder', char(folder), 'thresholds', rh_thresholds_pct, ...
                       'built', string(datetime('now'), 'yyyy-MM-dd HH:mm'));
    save(cache_file, 'SND', 'cacheInfo');
    fprintf('  saved to %s\n', cache_file);
end

end
