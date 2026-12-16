%% The lowest 3 km of every EPCAPE radiosonde on one height grid (with a cache)
%
% DESCRIPTION:
%   Reads all launches with read_sonde_profile.m and interpolates
%   temperature and relative humidity to heights 0, 10, ..., 3000 m above
%   the Pier. The longwave analysis uses them to check the cloud-base
%   temperature estimate and to set up the model atmosphere.
%
%   Reading about 1100 files takes a minute or so; the result is cached.
%
% INPUTS:
%   folder     - folder with the launch files (*.cdf)
%   cache_file - .mat file for the cache ("" = no cache)
%   rebuild    - true = read the files again
%
% OUTPUTS:
%   SL - struct with
%       time        launch time (UTC), n_launches x 1
%       file        path of the file, string, n_launches x 1
%       z_m         the height grid (m), n_levels x 1
%       temp_K      temperature (K), n_levels x n_launches
%       rh_pct      relative humidity (%), n_levels x n_launches
%       p_sfc_hPa   pressure of the lowest sample (hPa), n_launches x 1
%       pwv_mm      precipitable water vapor (mm), n_launches x 1
%
% DEPENDENCIES: read_sonde_profile.m
%
% By Andrew John Buggee, with help from Claude
%%

function SL = read_sonde_low_levels(folder, cache_file, rebuild)

cache_version = 1;
use_cache = strlength(string(cache_file)) > 0;

if use_cache && isfile(cache_file) && ~rebuild
    cached = load(cache_file, 'SL', 'cacheInfo');
    if cached.cacheInfo.version == cache_version && strcmp(cached.cacheInfo.folder, char(folder))
        [~, name, ext] = fileparts(cache_file);
        fprintf('Loaded the radiosonde levels from the cache %s\n', [char(name) char(ext)]);
        SL = cached.SL;
        return
    end
end

files = dir(fullfile(folder, '*.cdf'));
n_files = numel(files);
if n_files == 0
    error([newline, 'read_sonde_low_levels: no .cdf files in %s', newline], folder);
end

z_m = (0:10:3000)';                                    % height grid (m)

SL.time      = NaT(n_files, 1);
SL.file      = strings(n_files, 1);
SL.z_m       = z_m;
SL.temp_K    = nan(numel(z_m), n_files);
SL.rh_pct    = nan(numel(z_m), n_files);
SL.p_sfc_hPa = nan(n_files, 1);
SL.pwv_mm    = nan(n_files, 1);

fprintf('Reading %d radiosonde files from %s ...\n', n_files, folder);
timer = tic;

for ff = 1:n_files

    file = fullfile(files(ff).folder, files(ff).name);
    snd = read_sonde_profile(file);
    if ~snd.ok
        continue
    end

    SL.time(ff)      = snd.time;
    SL.file(ff)      = string(file);
    SL.p_sfc_hPa(ff) = snd.p_hPa(1);
    SL.pwv_mm(ff)    = snd.pwv_mm;

    [z_unique, keep] = unique(snd.z_m);                % interp1 needs distinct heights
    SL.temp_K(:, ff) = interp1(z_unique, snd.temp_K(keep), z_m, 'linear', NaN);
    SL.rh_pct(:, ff) = interp1(z_unique, snd.rh_pct(keep), z_m, 'linear', NaN);

end

read_ok = ~isnat(SL.time);
for name = ["time" "file" "p_sfc_hPa" "pwv_mm"]
    SL.(name) = SL.(name)(read_ok);
end
SL.temp_K = SL.temp_K(:, read_ok);
SL.rh_pct = SL.rh_pct(:, read_ok);
fprintf('  %d launches read in %.0f s\n', nnz(read_ok), toc(timer));

if use_cache
    cacheInfo = struct('version', cache_version, 'folder', char(folder), 'built', char(datetime('now')));
    save(cache_file, 'SL', 'cacheInfo');
    fprintf('  saved to %s\n', cache_file);
end

end
