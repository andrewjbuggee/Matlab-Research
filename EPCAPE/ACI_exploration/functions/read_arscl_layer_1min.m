%% Base and top of the lowest KAZR-ARSCL hydrometeor layer, and the ARSCL lidar cloud base, on a 1-min grid
%
% DESCRIPTION:
%   The ARSCL value-added product combines the KAZR cloud radar with the
%   ceilometer and micropulse lidar. Its file (here the processed EPCAPE
%   subset cloud_arscl_M1_*.nc, 4-s samples) holds, for up to 10
%   hydrometeor layers, the base and top heights, and one "cloud base best
%   estimate" from the lidars. This function reduces the 4-s samples to one
%   value per minute:
%
%     top1_m      median top of the LOWEST hydrometeor layer (m above ground).
%                 The radar sees the cloud top; this is the cloud top used for
%                 the cloud depth H = top - ceilometer base.
%     base1_m     median base of the lowest hydrometeor layer (m above ground).
%                 The radar also sees drizzle falling below the cloud, so this
%                 base can lie below the lidar cloud base when it drizzles.
%                 base1_m - (ceilometer base) is therefore used as a drizzle
%                 proxy (my choice; the same idea as the MICROBASE radar
%                 liquid base in aci_microbase_vs_mfrsr_re.m).
%     cbh_best_m  median ARSCL cloud base best estimate (lidar), for a check
%                 against the Pier ceilometer.
%     n_layer1    number of 4-s samples with a lowest layer in the minute.
%
%   The median, not the maximum, is used for the top (build_epcape_1min_inputs.m
%   stores the maximum of the highest layer's top in D.arscl_top_max_m for its
%   cloud-top filter): one high 4-s sample should not deepen the cloud of a
%   whole minute (my choice).
%
%   In the file the layers are stored as (layer x time) in MATLAB order
%   (build_epcape_1min_inputs.m reads them the same way), and an empty layer
%   slot holds -1 ("clear sky"). Only layer 1 is read, which keeps the memory
%   use small (7.9 million samples).
%
%   CACHE. The result is saved to cache_file and reused when it was built
%   for the same file, the same 1-min grid and the same cache version.
%
% INPUTS:
%   file        - the processed ARSCL netCDF file (string)
%   t_min       - the 1-min grid (datetime column, UTC, minute starts)
%   cache_file  - .mat file for the cache ("" = no cache)
%   rebuild     - true = ignore the cache and read the file again
%
% OUTPUTS:
%   L - table with one row per minute of t_min and the columns
%       top1_m, base1_m, cbh_best_m (m above ground) and n_layer1
%
% By Andrew John Buggee, with help from Claude
%%

function L = read_arscl_layer_1min(file, t_min, cache_file, rebuild)

% raise this number whenever the contents of the cache change
cache_version = 1;

t_min = t_min(:);
n_min = numel(t_min);
use_cache = strlength(string(cache_file)) > 0;


% ----- use the cache if it is valid -----
if use_cache && isfile(cache_file) && ~rebuild
    cached = load(cache_file, 'L', 'cacheInfo');
    info = cached.cacheInfo;
    same = info.version == cache_version && strcmp(info.file, char(file)) && ...
           info.n_min == n_min && info.t_first == t_min(1);
    if same
        fprintf('Loaded the ARSCL layer-1 values from the cache %s\n  (built %s)\n', cache_file, info.built);
        L = cached.L;
        return
    end
    fprintf('The ARSCL layer cache is from another version, file or grid. Reading the file again.\n');
end


% ----- read the file: time, and layer 1 only -----
tic
fprintf('Reading the ARSCL layers from %s ...\n', file);

% time: seconds since the epoch given in the units attribute, in the time zone of the grid
t = nc_time_utc(file, 'time', t_min);

% layer 1 of (layer x time): start [1 1], count [1 Inf]
base1 = double(ncread(file, 'cloud_layer_base_height', [1 1], [1 Inf]))';   % m above ground
top1  = double(ncread(file, 'cloud_layer_top_height',  [1 1], [1 Inf]))';   % m above ground
cbh   = double(ncread(file, 'cloud_base_best_estimate'));                   % m above ground

present = isfinite(base1) & base1 >= 0 & isfinite(top1) & top1 > base1;     % a real lowest layer
cbh(~(isfinite(cbh) & cbh > 0)) = NaN;                                      % no lidar base in the sample


% ----- reduce to the 1-min grid -----
% minute [t, t + 1 min) holds the sample; 1e-9 guards the round-off at a boundary
row = floor(seconds(t - t_min(1)) / 60 + 1e-9) + 1;
in_grid = row >= 1 & row <= n_min;

ok = in_grid & present;
L = table();
L.n_layer1   = accumarray(row(ok), 1,         [n_min 1], @sum,    0);
L.top1_m     = accumarray(row(ok), top1(ok),  [n_min 1], @median, NaN);
L.base1_m    = accumarray(row(ok), base1(ok), [n_min 1], @median, NaN);
okc = in_grid & isfinite(cbh);
L.cbh_best_m = accumarray(row(okc), cbh(okc), [n_min 1], @median, NaN);

fprintf('  done in %.0f s: %d minutes with a lowest ARSCL layer\n', toc, nnz(L.n_layer1 > 0));


% ----- save the cache -----
if use_cache
    cacheInfo = struct('version', cache_version, 'file', char(file), 'n_min', n_min, ...
                       't_first', t_min(1), 'built', string(datetime('now'), 'yyyy-MM-dd HH:mm'));
    save(cache_file, 'L', 'cacheInfo', '-v7.3');
    fprintf('  saved to %s\n', cache_file);
end

end
