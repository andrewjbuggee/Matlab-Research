%% SW transmittance of adiabatic clouds from libRadtran, for a table of cases
%
% DESCRIPTION:
%   Computes, for every row of a table of cases, the quantity that the
%   EPCAPE analysis takes from the pyranometer:
%
%       T_SW = downwelling SW irradiance at the surface under the cloud
%              -----------------------------------------------------------
%              downwelling SW irradiance at the surface without the cloud
%
%   Both irradiances are direct plus diffuse and are integrated over the
%   solar spectrum. The observed T_SW divides the measured irradiance by
%   the clear-sky estimate of Long and Ackerman (2000), which is fitted to
%   clear periods and so contains the usual aerosol of the site but knows
%   nothing about the aerosol on the cloudy day itself. The same is done
%   here: the clear-sky run holds the background aerosol only, and an
%   aerosol layer that a case adds is present in the cloudy run only.
%
%   One row of the table is one cloudy calculation. The steps are
%     1. fill in every setting that the table does not give, from R;
%     2. build the cloud of each case (adiabatic_cloud_profile.m) and write
%        its file; write the aerosol files and the uvspec input files;
%     3. write one clear-sky input for every different combination of sun
%        angle, atmosphere, surface and background aerosol;
%     4. run everything (run_uvspec_batch.m) and read the irradiances;
%     5. save the result, so that the next call with the same request
%        returns at once.
%
%   THE CACHE. The result is saved in R.cacheFolder as
%   libradtran_<experiment>.mat (and .csv). A later call returns the saved
%   result if, and only if, the completed table of cases and the settings
%   that affect the physics are identical to the saved ones. Columns that
%   do not define the calculation (labels) play no part in that test. Set
%   R.rerun = true to force a new calculation.
%
% INPUTS:
%   cases      - table with the columns lwp_gm2 (g m-2), nd_cm3 (cm-3) and
%                sza_deg (degrees). Any of the settings listed under R
%                (first block) may be added as a column to change it case
%                by case. Three more optional columns add an aerosol layer
%                to the cloudy run:
%                  addPlacement  "none", "below" (surface to cloud base),
%                                "inside" (cloud base to cloud top) or
%                                "above" (cloud top to R.addAboveThickness_km higher)
%                  addAod550     its optical depth at 550 nm
%                  addSsa        its single-scattering albedo
%                Other columns (labels, for example) are carried along.
%   R          - struct of settings
%       --- defaults of the per-case settings ---
%       method         "reptran_mie", "reptran_hu" or "kato2_hu" (write_uvspec_input_file.m)
%       atmosphere     name of a profile in libRadtran's data/atmmod, e.g. "afglms"
%       pwv_mm         precipitable water vapor (mm)
%       albedo         surface albedo
%       nStreams       number of streams of DISORT
%       cloudBase_km   cloud-base height (km)
%       fad            adiabatic fraction f_ad
%       cw_gm4         adiabatic condensation rate c_w (g m-4)
%       k              (r_v / r_e)^3
%       nCloudLayers   number of cloud layers
%       baseAod550, baseSsa, baseG, baseAngstrom, baseTop_km
%                      background aerosol: optical depth at 550 nm, single-
%                      scattering albedo, asymmetry parameter, Angstrom
%                      exponent, and the height it reaches (km), uniform
%                      from the surface
%       addG, addAngstrom   asymmetry parameter and Angstrom exponent of an added layer
%       --- settings that are the same for all cases ---
%       wavelength_nm        [shortest longest] wavelength (nm)
%       reLimits_um          range of effective radius of the Mie table (um)
%       addAboveThickness_km thickness of an aerosol layer placed above the cloud (km)
%       libradtranFolder     the libRadtran installation (holds bin/uvspec and data/)
%       runFolder            where the input and output files of uvspec go
%       cacheFolder          where the result is saved
%       nWorkers             number of uvspec runs at a time
%       rerun                true = ignore the cache
%   experiment - short name of this set of cases (letters, digits, underscores)
%
% OUTPUTS:
%   cases - the completed table, with the added columns
%       sw_down_Wm2        downwelling SW irradiance at the surface under the cloud (W m-2)
%       sw_down_clear_Wm2  the same without the cloud (W m-2)
%       T_sw               their ratio
%       sw_up_Wm2          upwelling SW irradiance at the surface under the cloud (W m-2)
%       cloud_thickness_m, re_top_um, tau_analytic, n_re_clipped   from adiabatic_cloud_profile.m
%   info  - struct: from_cache, seconds, n_runs, n_clear, folder, cacheFile
%
% DEPENDENCIES: adiabatic_cloud_profile.m, write_uvspec_cloud_file.m,
%   write_uvspec_aerosol_files.m, write_uvspec_input_file.m,
%   run_uvspec_batch.m, read_uvspec_broadband.m
%
% REFERENCES:
%   Long, C. N., and T. P. Ackerman, 2000: Identification of clear skies
%     from broadband pyranometer measurements and calculation of downwelling
%     shortwave cloud effects. J. Geophys. Res., 105, 15609-15626.
%     (publication details from memory)
%
% By Andrew John Buggee, with help from Claude
%%

function [cases, info] = libradtran_sw_transmittance(cases, R, experiment)

experiment = char(experiment);

% ---------------------------------------------------------------------
% ----------- 1. Complete the table of cases with the defaults ---------
% ---------------------------------------------------------------------

settingNames = ["method" "atmosphere" "pwv_mm" "albedo" "nStreams" "cloudBase_km" "fad" "cw_gm4" "k" ...
                "nCloudLayers" "wcModify" "baseAod550" "baseSsa" "baseG" "baseAngstrom" "baseTop_km" ...
                "addPlacement" "addAod550" "addSsa" "addG" "addAngstrom"];
settingDefaults = {string(R.method), string(R.atmosphere), R.pwv_mm, R.albedo, R.nStreams, R.cloudBase_km, R.fad, R.cw_gm4, R.k, ...
                   R.nCloudLayers, "", R.baseAod550, R.baseSsa, R.baseG, R.baseAngstrom, R.baseTop_km, ...
                   "none", 0, 1, R.addG, R.addAngstrom};

n_cases = height(cases);
for ss = 1:numel(settingNames)
    if ~ismember(settingNames(ss), cases.Properties.VariableNames)
        cases.(settingNames(ss)) = repmat(settingDefaults{ss}, n_cases, 1);
    elseif isstring(settingDefaults{ss})
        cases.(settingNames(ss)) = string(cases.(settingNames(ss)));
    end
end

% the part of the table that defines the calculation, in a fixed column order
request = cases(:, ["lwp_gm2" "nd_cm3" "sza_deg" settingNames]);


% ---------------------------------------------------------------------
% ------------------- Is this request already cached? ------------------
% ---------------------------------------------------------------------

signature.request              = request;
signature.wavelength_nm        = R.wavelength_nm;
signature.reLimits_um          = R.reLimits_um;
signature.addAboveThickness_km = R.addAboveThickness_km;
signature.libradtranFolder     = char(R.libradtranFolder);

cacheFile = fullfile(R.cacheFolder, ['libradtran_' experiment '.mat']);

% the columns that the calculation adds to the table
resultNames = ["sw_down_Wm2" "sw_down_clear_Wm2" "T_sw" "sw_up_Wm2" "cloud_thickness_m" "re_top_um" "tau_analytic" "n_re_clipped"];

if isfile(cacheFile) && ~R.rerun
    stored = load(cacheFile);
    if isfield(stored, 'signature') && isequaln(stored.signature, signature)
        % only the results are taken from the cache; every other column
        % (labels, for example) stays as the caller gave it
        for rr = 1:numel(resultNames)
            cases.(resultNames(rr)) = stored.cases.(resultNames(rr));
        end
        info  = stored.info;
        info.from_cache = true;
        return
    end
end


% ---------------------------------------------------------------------
% ------------- 2. Clouds, aerosol and input files per case ------------
% ---------------------------------------------------------------------

folder = fullfile(R.runFolder, experiment);
if ~isfolder(folder), mkdir(folder); end

dataPath = [char(fullfile(R.libradtranFolder, 'data')) filesep];
uvspec   = fullfile(R.libradtranFolder, 'bin', 'uvspec');

cloudyInp   = strings(n_cases, 1);
thickness_m = NaN(n_cases, 1);  re_top_um = NaN(n_cases, 1);  tau_analytic = NaN(n_cases, 1);  n_clipped = NaN(n_cases, 1);

aerosolKeys  = strings(0, 1);            % one entry per different aerosol arrangement written so far
aerosolLists = strings(0, 1);            % ... and its list file

for cc = 1:n_cases

    c = request(cc, :);

    % ----- the cloud -----
    % the Hu and Stamnes (1993) parameterization starts at 2.5 um
    reLimits_um = R.reLimits_um;
    if endsWith(c.method, "hu"), reLimits_um(1) = max(reLimits_um(1), 2.5); end

    cloud = adiabatic_cloud_profile(c.lwp_gm2, c.nd_cm3, c.cloudBase_km, c.fad * c.cw_gm4, c.k, c.nCloudLayers, reLimits_um);

    cloudFile = fullfile(folder, sprintf('cloud_%04d.dat', cc));
    write_uvspec_cloud_file(cloud, cloudFile);

    thickness_m(cc) = cloud.thickness_m;  re_top_um(cc) = cloud.re_top_um;
    tau_analytic(cc) = cloud.tau_analytic;  n_clipped(cc) = cloud.n_clipped;

    % ----- the aerosol of the cloudy run: background, plus the added layer if any -----
    slabs = background_slab(c);
    switch c.addPlacement
        case "none"
            % nothing added
        case "below"
            slabs(end + 1) = added_slab(c, 0, cloud.z_km(1)); %#ok<AGROW>
        case "inside"
            slabs(end + 1) = added_slab(c, cloud.z_km(1), cloud.z_km(end)); %#ok<AGROW>
        case "above"
            slabs(end + 1) = added_slab(c, cloud.z_km(end), cloud.z_km(end) + R.addAboveThickness_km); %#ok<AGROW>
        otherwise
            error('libradtran_sw_transmittance:placement', 'Unknown addPlacement "%s".', c.addPlacement);
    end
    [aerosolList, aerosolKeys, aerosolLists] = aerosol_list_for(slabs, folder, aerosolKeys, aerosolLists);

    % ----- the input file -----
    run = uvspec_run_settings(c, R, dataPath);
    run.cloudFile       = string(cloudFile);
    run.aerosolListFile = aerosolList;
    run.wcModify        = strtrim(split(c.wcModify, ";"));

    cloudyInp(cc) = fullfile(folder, sprintf('cloudy_%04d.INP', cc));
    write_uvspec_input_file(cloudyInp(cc), run);

end


% ---------------------------------------------------------------------
% ------------------------ 3. Clear-sky references ---------------------
% ---------------------------------------------------------------------

% a clear-sky run is defined by the sun, the atmosphere, the surface and the background aerosol
clearNames = ["sza_deg" "method" "atmosphere" "pwv_mm" "albedo" "nStreams" "baseAod550" "baseSsa" "baseG" "baseAngstrom" "baseTop_km"];
[clearCases, ~, clearOfCase] = unique(request(:, clearNames), 'rows', 'stable');
n_clear = height(clearCases);

clearInp = strings(n_clear, 1);
for kk = 1:n_clear

    c = clearCases(kk, :);

    [aerosolList, aerosolKeys, aerosolLists] = aerosol_list_for(background_slab(c), folder, aerosolKeys, aerosolLists);

    run = uvspec_run_settings(c, R, dataPath);
    run.cloudFile       = "";
    run.aerosolListFile = aerosolList;
    run.wcModify        = "";

    clearInp(kk) = fullfile(folder, sprintf('clear_%04d.INP', kk));
    write_uvspec_input_file(clearInp(kk), run);

end


% ---------------------------------------------------------------------
% ------------------------- 4. Run, and read ---------------------------
% ---------------------------------------------------------------------

batch = run_uvspec_batch([cloudyInp; clearInp], uvspec, R.nWorkers);

if batch.n_failed > 0
    error('libradtran_sw_transmittance:failed', '%d of %d uvspec runs gave no output. First one: %s\n%s', ...
        batch.n_failed, batch.n_runs, batch.failed(1), batch.first_error);
end

down_Wm2 = NaN(n_cases, 1);  up_Wm2 = NaN(n_cases, 1);
for cc = 1:n_cases
    [down_Wm2(cc), ~, up_Wm2(cc)] = read_uvspec_broadband(replace(cloudyInp(cc), ".INP", ".OUT"), request.method(cc));
end

clear_Wm2 = NaN(n_clear, 1);
for kk = 1:n_clear
    clear_Wm2(kk) = read_uvspec_broadband(replace(clearInp(kk), ".INP", ".OUT"), clearCases.method(kk));
end

cases.sw_down_Wm2       = down_Wm2;
cases.sw_down_clear_Wm2 = clear_Wm2(clearOfCase);
cases.T_sw              = cases.sw_down_Wm2 ./ cases.sw_down_clear_Wm2;
cases.sw_up_Wm2         = up_Wm2;
cases.cloud_thickness_m = thickness_m;
cases.re_top_um         = re_top_um;
cases.tau_analytic      = tau_analytic;
cases.n_re_clipped      = n_clipped;

assert(all(isfinite(cases.T_sw)), 'Some uvspec outputs could not be read; look in %s', folder);


% ---------------------------------------------------------------------
% ------------------------------ 5. Save -------------------------------
% ---------------------------------------------------------------------

info.from_cache = false;
info.seconds    = batch.seconds;
info.n_runs     = batch.n_runs;
info.n_clear    = n_clear;
info.folder     = folder;
info.cacheFile  = cacheFile;
info.computed   = string(datetime('now'));

if ~isfolder(R.cacheFolder), mkdir(R.cacheFolder); end
save(cacheFile, 'cases', 'info', 'signature');
writetable(cases, replace(cacheFile, '.mat', '.csv'));

end


%% ----- local functions -----

function slab = background_slab(c)
% the background aerosol of one case: uniform from the surface to baseTop_km
slab = struct('z_bottom_km', 0, 'z_top_km', c.baseTop_km, 'aod550', c.baseAod550, ...
              'angstrom', c.baseAngstrom, 'ssa', c.baseSsa, 'g', c.baseG);
end


function slab = added_slab(c, z_bottom_km, z_top_km)
% the aerosol layer that a case adds to the cloudy run
slab = struct('z_bottom_km', z_bottom_km, 'z_top_km', z_top_km, 'aod550', c.addAod550, ...
              'angstrom', c.addAngstrom, 'ssa', c.addSsa, 'g', c.addG);
end


function [listFile, keys, lists] = aerosol_list_for(slabs, folder, keys, lists)
% Return the list file of this aerosol arrangement, writing its files only
% the first time the arrangement is met (many cases share the background).
slabs = slabs([slabs.aod550] > 0);
if isempty(slabs)
    listFile = "";
    return
end
key = string(sprintf('%.9g_', [slabs.z_bottom_km; slabs.z_top_km; slabs.aod550; slabs.angstrom; slabs.ssa; slabs.g]));
found = find(keys == key, 1);
if isempty(found)
    listFile = write_uvspec_aerosol_files(slabs, folder, sprintf('aerosol_%04d', numel(keys) + 1));
    keys(end + 1, 1)  = key;
    lists(end + 1, 1) = listFile;
else
    listFile = lists(found);
end
end


function run = uvspec_run_settings(c, R, dataPath)
% the settings of write_uvspec_input_file.m that the cloudy and the clear run share
run.dataPath       = string(dataPath);
run.atmosphereFile = string(fullfile(dataPath, 'atmmod', char(c.atmosphere + ".dat")));
run.method         = c.method;
run.wavelength_nm  = R.wavelength_nm;
run.pwv_mm         = c.pwv_mm;
run.sza_deg        = c.sza_deg;
run.albedo         = c.albedo;
run.nStreams       = c.nStreams;
end
