%% FM-120 droplet size spectra at Mt. Soledad, and the width of each spectrum (with a cache)
%
% DESCRIPTION:
%   The FM-120 daily files (5-min averages; readme_FM120.md in the same
%   folder) hold the droplet number in 30 diameter bins, in # cm-3 per bin
%   (not normalized by the bin width). The bin limits are those of the
%   readme: 1-um wide from 2 to 14 um diameter (bins 1-12), 2-um wide from
%   14 to 50 um (bins 13-30). This function reads the bins and computes,
%   for every 5-min spectrum, from the moments M_k = sum_i n_i r_i^k with r_i
%   the radius at the middle of bin i (my approximation):
%
%     r_mean   = M1 / M0                          mean radius (um)
%     sigma_r  = (M2/M0 - r_mean^2)^(1/2)         standard deviation of the radius (um)
%     eps      = sigma_r / r_mean                 relative dispersion (Liu and Daum 2002)
%     r_e      = M3 / M2                          effective radius (um)
%     r_v      = (M3 / M0)^(1/3)                  volume-mean radius (um)
%     k        = (r_v / r_e)^3                    the k of Grosvenor et al. (2018, Eq. 7)
%     beta     = r_e / r_v = k^(-1/3)             the beta of Kim et al. (2008, Eq. 16) and
%                                                 Liu and Daum (2002), r_e = beta (3L/(4 pi rho_w N))^(1/3)
%
%   A broader spectrum (larger eps) has a larger beta and a smaller k, so at
%   the same liquid water content and droplet number its effective radius
%   is larger and its optical depth smaller: the dispersion effect (Liu and
%   Daum 2002, as summarized by Kim et al. 2008, Sec. 1).
%
%   The two diagnostics are linked; for example a gamma distribution of
%   shape parameter alpha has eps = (alpha + 1)^(-1/2) (my recollection of
%   the gamma moments; not used in the code).
%
%   RESOLUTION. With 1-um bins, a spectrum whose droplets are 6-10 um in
%   diameter is resolved by only about four bins, so eps is coarse and
%   biased; the bias is about the same for spectra of similar size, so the
%   comparison across aerosol conditions is more reliable than the value
%   itself (my judgement, not quantified here).
%
%   CACHE. The result is saved to cache_file and reused when it was built
%   from the same folder and cache version.
%
% INPUTS:
%   folder      - folder with the daily YYYY-MM-DD.csv files
%   cache_file  - .mat file for the cache ("" = no cache)
%   rebuild     - true = ignore the cache and read the files again
%
% OUTPUTS:
%   F - struct of column vectors, one element per 5-min interval:
%       time (datetime, UTC, interval start), nd_cm3, lwc_gm3 (the file's
%       totals), r_mean_um, sigma_r_um, eps, r_e_um, r_v_um, k, beta,
%       and the bin limits d_lo_um, d_hi_um (1 x 30)
%
% By Andrew John Buggee, with help from Claude
%%

function F = read_fm120_spectra(folder, cache_file, rebuild)

cache_version = 1;
use_cache = strlength(string(cache_file)) > 0;
if use_cache && isfile(cache_file) && ~rebuild
    cached = load(cache_file, 'F', 'cacheInfo');
    if cached.cacheInfo.version == cache_version && strcmp(cached.cacheInfo.folder, char(folder))
        fprintf('Loaded the FM-120 spectra from the cache %s\n  (built %s)\n', cache_file, cached.cacheInfo.built);
        F = cached.F;
        return
    end
end

% bin limits of readme_FM120.md (diameter, um)
d_lo_um = [2:13, 14:2:48];
d_hi_um = [3:14, 16:2:50];
r_mid_um = (d_lo_um + d_hi_um) / 4;                   % radius at the middle of each bin

files = dir(fullfile(folder, '*.csv'));
times = cell(numel(files), 1);  totals = cell(numel(files), 1);  bins = cell(numel(files), 1);

tic
fprintf('Reading %d FM-120 daily files from %s ...\n', numel(files), folder);
for ff = 1:numel(files)
    path = fullfile(files(ff).folder, files(ff).name);
    opts = detectImportOptions(path, 'VariableNamingRule', 'preserve', 'Delimiter', ',');
    names = strtrim(string(opts.VariableNames));
    nCol = find(names == "Number Conc (#/cm^3)", 1);
    lCol = find(names == "LWC (g/m^3)", 1);
    bCol = find(startsWith(names, "Bin "));
    if isempty(nCol) || isempty(lCol) || numel(bCol) ~= 30
        continue                                       % a file without the expected columns (e.g. header only)
    end
    opts.SelectedVariableNames = opts.VariableNames([1, nCol, lCol, bCol]);
    % some files have a blank cell that makes MATLAB guess "text" for a column: force numbers (blank -> NaN)
    opts = setvartype(opts, opts.VariableNames([nCol, lCol, bCol]), 'double');
    tab = readtable(path, opts);
    if height(tab) == 0
        continue
    end
    t = tab{:, 1};
    if ~isdatetime(t)
        t = datetime(string(t), 'InputFormat', 'yyyy-MM-dd HH:mm:ss');
    end
    fileDay = datetime(erase(files(ff).name, '.csv'), 'InputFormat', 'yyyy-MM-dd');
    own = t >= fileDay & t < fileDay + days(1);       % drop the next day's 00:00 row (readme)
    times{ff}  = t(own);
    totals{ff} = double(tab{own, 2:3});
    bins{ff}   = double(tab{own, 4:end});
end
time = vertcat(times{:});
tot  = vertcat(totals{:});
B    = vertcat(bins{:});                               % # cm-3 per bin
B(B < 0) = NaN;

M0 = sum(B, 2);
M1 = B * r_mid_um';
M2 = B * (r_mid_um .^ 2)';
M3 = B * (r_mid_um .^ 3)';

F = struct();
F.time       = time;
F.nd_cm3     = tot(:, 1);
F.lwc_gm3    = tot(:, 2);
F.r_mean_um  = M1 ./ M0;
F.sigma_r_um = sqrt(max(M2 ./ M0 - F.r_mean_um .^ 2, 0));
F.eps        = F.sigma_r_um ./ F.r_mean_um;
F.r_e_um     = M3 ./ M2;
F.r_v_um     = (M3 ./ M0) .^ (1/3);
F.k          = (F.r_v_um ./ F.r_e_um) .^ 3;
F.beta       = F.r_e_um ./ F.r_v_um;
F.d_lo_um    = d_lo_um;
F.d_hi_um    = d_hi_um;
fprintf('  done in %.0f s: %d five-minute spectra\n', toc, numel(time));

if use_cache
    cacheInfo = struct('version', cache_version, 'folder', char(folder), 'built', string(datetime('now'), 'yyyy-MM-dd HH:mm'));
    save(cache_file, 'F', 'cacheInfo');
    fprintf('  saved to %s\n', cache_file);
end

end
