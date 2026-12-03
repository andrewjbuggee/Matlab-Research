%% Load every EPCAPE measurement the aerosol-cloud-radiation exploration needs (with a cache)
%
% DESCRIPTION:
%   Collects, for the whole EPCAPE campaign (15 Feb 2023 - 14 Feb 2024, UTC),
%
%   D  a 1-min timetable at the Scripps Pier:
%        the columns of build_epcape_1min_inputs.m (shortwave irradiance and
%        its clear-sky estimate, sun angle, liquid water path, ceilometer
%        cloud base and fraction, KAZR-ARSCL layers, rain flags), plus
%        nd_cm3      NDROP droplet number concentration (read_ndrop_1min.m)
%        tau_mfrsr   MFRSR cloud optical depth        (read_mfrsr_cldod_1min.m)
%        re_um       MFRSR effective radius, micrometers
%        sky_cover   MFRSR fraction of the sky dome covered by cloud (0-1)
%        temp_degC, rh_pct, lcl_m   surface air temperature, relative
%                    humidity and lifting condensation level
%                    (read_surface_met_1min.m, lcl_height_m.m)
%   H  an hourly timetable of the Pier CCN spectra (cm-3 at 0.1, 0.2, 0.4,
%      0.6, 0.8, 1.0 % supersaturation), Dedrick's low-cloud flag and posted
%      supersaturations (load_hourly_ccn_and_supersaturation.m). The
%      setpoints of the columns of H.ccn_cm3 are stored in
%      H.Properties.UserData.ccnSetpoints_pct.
%   A  an hourly timetable of the Pier aerosol size-distribution fits:
%      accumulation- and Aitken-mode number, Hoppel minimum diameter and
%      the size-distribution class (hourly_pier_size_distribution.m)
%   fm the 5-min FM-120 cloud-probe record at Mt. Soledad
%      (read_fm120_daily_files.m)
%
%   Reading the netCDF files takes a few minutes, so the result is saved
%   to paths.cacheFile and loaded from there the next time. The base 1-min
%   grid and the NDROP droplet number are themselves cached by the
%   SW_trans_vs_CCN scripts; those caches are reused when they exist.
%
% INPUTS:
%   paths - struct with the fields
%       cacheFile     .mat file to load from / save to
%       baseCache     SW_trans_vs_CCN/output/epcape_1min_inputs.mat (used if present)
%       ndropCache    SW_trans_vs_CCN/output/ndrop_1min_<qc>.mat    (used if present)
%       ndropFolder   folder with the daily NDROP files epcndropmfrsrM1.c1.*.nc
%       mfrsr         cod_mfrsr_M1_<dates>.nc
%       met           met_M1_<dates>.nc
%       psdFits       Dedrick's posted Pier size-distribution fits (.txt)
%       products      folder with Dedrick's posted aerosol products
%       files         struct of file paths for build_epcape_1min_inputs.m
%                     (only needed when baseCache does not exist)
%   opt   - struct with the fields
%       rebuildCache  true = ignore paths.cacheFile and read everything again
%       ndropQc       "strict" or "bad" (see read_ndrop_1min.m)
%       mfrsrQc       "strict" or "bad" (see read_mfrsr_cldod_1min.m)
%
% OUTPUTS:
%   D, H, A, fm - as described above
%
% DEPENDENCIES (add to the path first):
%   EPCAPE/SW_trans_vs_CCN/functions, EPCAPE/SW_transmittance,
%   EPCAPE/Dedrick_2026_coupled_cases, EPCAPE/supersaturation/functions
%
% By Andrew John Buggee, with help from Claude
%%

function [D, H, A, fm] = load_epcape_aci_inputs(paths, opt)

% Raise this number whenever the contents of the cache change (a new
% column, a new field), so that an old cache file is rebuilt, not reused.
cache_version = 3;


% -------------------------------------------------------------------
% -------------------- Use the cache if it is valid -----------------
% -------------------------------------------------------------------

if isfile(paths.cacheFile) && ~opt.rebuildCache

    cached = load(paths.cacheFile, 'D', 'H', 'A', 'fm', 'cacheInfo');

    % the cache is only valid for this version of the loader and for the
    % QC choices it was built with
    same_version = isfield(cached.cacheInfo, 'version') && cached.cacheInfo.version == cache_version;
    same_qc = cached.cacheInfo.ndropQc == string(opt.ndropQc) && ...
              cached.cacheInfo.mfrsrQc == string(opt.mfrsrQc);

    if same_version && same_qc
        fprintf('Loaded the inputs from the cache %s\n  (built %s)\n', paths.cacheFile, cached.cacheInfo.built);
        D = cached.D;   H = cached.H;   A = cached.A;   fm = cached.fm;
        return
    end

    fprintf('The cache is from an older version or other QC settings. Reading everything again.\n');

end



% -------------------------------------------------------------------
% ---------------- The base 1-min grid (Pier, Mt. Soledad) ----------
% -------------------------------------------------------------------

if isfile(paths.baseCache)
    fprintf('Loading the base 1-min grid from %s\n', paths.baseCache);
    base = load(paths.baseCache, 'D', 'fm');
    D  = base.D;
    fm = base.fm;
else
    fprintf('Building the base 1-min grid from the netCDF files (several minutes) ...\n');
    [D, ~, fm] = build_epcape_1min_inputs(paths.files);
end

time_range = [D.time(1), D.time(end) + minutes(1)];     % [start, end) of the grid, UTC



% -------------------------------------------------------------------
% ---------------- NDROP droplet number concentration ---------------
% -------------------------------------------------------------------

have_nd_cache = false;
if isfile(paths.ndropCache)
    nd = load(paths.ndropCache, 'nd_cm3', 't_nd');
    have_nd_cache = isequal(nd.t_nd, D.time);          % must be on the same grid
end

if have_nd_cache
    fprintf('Loading the NDROP droplet number from %s\n', paths.ndropCache);
    D.nd_cm3 = nd.nd_cm3;
else
    fprintf('Reading NDROP (%s QC) ...\n', opt.ndropQc);
    D.nd_cm3 = read_ndrop_1min(paths.ndropFolder, D.time, opt.ndropQc);
end



% -------------------------------------------------------------------
% ------- MFRSR cloud optical depth, effective radius, sky cover ----
% -------------------------------------------------------------------

fprintf('Reading the MFRSR cloud optical depth product (%s QC) ...\n', opt.mfrsrQc);
mfrsr = read_mfrsr_cldod_1min(paths.mfrsr, D.time, opt.mfrsrQc);

D.tau_mfrsr = mfrsr.tau;
D.re_um     = mfrsr.re_um;
D.sky_cover = mfrsr.sky_cover;



% -------------------------------------------------------------------
% ------------ Surface meteorology and the LCL (1 min) --------------
% -------------------------------------------------------------------

fprintf('Reading the surface meteorology ...\n');
met = read_surface_met_1min(paths.met, D.time);

D.temp_degC = met.temp_degC;
D.rh_pct    = met.rh_pct;
D.lcl_m     = met.lcl_m;



% -------------------------------------------------------------------
% ---------------------- Hourly aerosol data ------------------------
% -------------------------------------------------------------------

fprintf('Reading the Pier CCN spectra and the size-distribution fits ...\n');
[H, ccn_setpoints_pct] = load_hourly_ccn_and_supersaturation(paths.products, fm, 'TimeRange', time_range);
A = hourly_pier_size_distribution(paths.psdFits, 'TimeRange', time_range);

% the supersaturation setpoints of the columns of H.ccn_cm3 travel with the table
H.Properties.UserData.ccnSetpoints_pct = ccn_setpoints_pct;

% the two hourly tables must share one time grid, because later code
% indexes them with the same hour number
if ~isequal(H.time, A.time)
    error([newline, 'load_epcape_aci_inputs: the hourly CCN and size-distribution tables are on different grids', newline]);
end



% -------------------------------------------------------------------
% ---------------------------- Save ---------------------------------
% -------------------------------------------------------------------

cacheInfo.version = cache_version;
cacheInfo.ndropQc = string(opt.ndropQc);
cacheInfo.mfrsrQc = string(opt.mfrsrQc);
cacheInfo.built   = string(datetime('now', 'Format', 'yyyy-MM-dd HH:mm'));

save(paths.cacheFile, 'D', 'H', 'A', 'fm', 'cacheInfo', '-v7.3');
fprintf('Saved the inputs to %s\n', paths.cacheFile);


end
