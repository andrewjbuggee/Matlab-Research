%% Liquid water path that MWRRET v2 reports in clear sky: the radiometer's offset (with a cache)
%
% DESCRIPTION:
%   With no cloud overhead the true liquid water path is zero, so whatever
%   the retrieval reports in clear sky is its offset (median) and its noise
%   (spread). An offset of a few g m-2 matters for f_ad = LWP / LWP_ad of
%   thin clouds. This function reads ver2's LWP product (MWRRET v2,
%   phys_lwp of mwrret2turn.c1) and summarizes phys_lwp over the samples
%   that pass the same quality control as ver2 (qc_phys_lwp = 0 and
%   phys_qc_flag = 0, build_epcape_1min_inputs.m) and that the file's own
%   clearsky_flag marks as clear. The daytime (08-16 local standard time)
%   samples are summarized separately, because the scenes are daytime.
%
% INPUTS:
%   file        - the processed MWRRET v2 netCDF file
%   utc_offset_h- local standard time - UTC (h), for the daytime subset
%   cache_file  - .mat file for the cache ("" = no cache)
%   rebuild     - true = read the file again
%
% OUTPUTS:
%   T - table with one row each for "all clear samples" and "daytime clear
%       samples": n, mean, median, p5, p25, p75, p95 (g m-2)
%
% By Andrew John Buggee, with help from Claude
%%

function T = mwr_clear_sky_lwp(file, utc_offset_h, cache_file, rebuild)

cache_version = 1;
use_cache = strlength(string(cache_file)) > 0;
if use_cache && isfile(cache_file) && ~rebuild
    cached = load(cache_file, 'T', 'cacheInfo');
    if cached.cacheInfo.version == cache_version && strcmp(cached.cacheInfo.file, char(file))
        fprintf('Loaded the clear-sky LWP summary from the cache %s\n', cache_file);
        T = cached.T;
        return
    end
end

lwp = ncread(file, 'phys_lwp');                        % g m-2
qc  = ncread(file, 'qc_phys_lwp');
pqc = ncread(file, 'phys_qc_flag');
clr = ncread(file, 'clearsky_flag');
t   = nc_time_utc(file, 'time');

clear_ok = isfinite(lwp) & qc == 0 & pqc == 0 & clr == 1;
local_hour = hour(t + hours(utc_offset_h));
day_ok = clear_ok & local_hour >= 8 & local_hour <= 16;

T = table();
labels = ["all clear samples"; "daytime clear samples (08-16 local)"];
masks = {clear_ok, day_ok};
for kk = 1:2
    x = double(lwp(masks{kk}));
    q = prctile(x, [5 25 50 75 95]);
    T = [T; table(labels(kk), numel(x), mean(x), q(3), q(1), q(2), q(4), q(5), ...
        'VariableNames', {'samples', 'n', 'mean_gm2', 'median_gm2', 'p5_gm2', 'p25_gm2', 'p75_gm2', 'p95_gm2'})]; %#ok<AGROW>
end

if use_cache
    cacheInfo = struct('version', cache_version, 'file', char(file), 'built', string(datetime('now'), 'yyyy-MM-dd HH:mm'));
    save(cache_file, 'T', 'cacheInfo');
end

end
