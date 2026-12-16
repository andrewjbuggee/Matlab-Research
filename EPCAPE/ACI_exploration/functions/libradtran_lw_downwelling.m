%% Downwelling longwave irradiance at the surface under adiabatic clouds, from libRadtran, for a table of cases
%
% DESCRIPTION:
%   The longwave companion of libradtran_sw_transmittance.m. For every row
%   of a table of cases it computes the broadband thermal irradiance that a
%   pyrgeometer at the surface would receive under a horizontally uniform
%   cloud (or under clear sky, for a liquid water path of 0). These are
%   SIMULATED irradiances, not measurements.
%
%   One row of the table is one calculation. The steps are
%     1. fill in the settings that the table does not give, from R;
%     2. build the cloud of each case (adiabatic_cloud_profile.m), and write
%        its file and the uvspec input file;
%     3. run everything (run_uvspec_batch.m) and read the two irradiances;
%     4. save the result, so that the next call with the same request
%        returns at once.
%
%   THE CALCULATION. Thermal source, 2.5 to 100 um, band model REPTRAN
%   (Gasteiger et al. 2014), solver DISORT. The surface is black and has the
%   temperature of the lowest level of the atmosphere file. Droplets: Mie
%   table of libRadtran (gamma size distribution), or the parameterization
%   of Hu and Stamnes (1993).
%
%   A NOTE ON "output_process sum". With REPTRAN the spectral output is per
%   band, so summing the output gives the broadband irradiance in W m-2 (the
%   user's guide describes this for thermal calculations).
%
%   CHECK (15 Dec 2026, clear sky, libRadtran's standard atmospheres with the
%   settings below): LW down at the surface of 349.6 (midlatitude summer),
%   286.5 (US standard) and 172.4 W m-2 (midlatitude winter). I have not
%   compared them with a published line-by-line calculation.
%
%   THE CACHE works as in libradtran_sw_transmittance.m: the result is
%   returned from R.cacheFolder if the completed table, the settings and
%   the CONTENT of the atmosphere files are the same as before.
%
% INPUTS:
%   cases      - table, one row per calculation, with the columns
%                  lwp_gm2         liquid water path (g m-2); 0 = clear sky
%                  nd_cm3          droplet number (cm-3); not used in clear sky
%                  cloudBase_km    cloud-base height (km)
%                  atmosphereFile  path of the atmosphere file (string)
%                Optional columns, taken from R if absent: gasModel, optics,
%                nStreams, fad, cw_gm4, k, nCloudLayers. Others are carried along.
%   R          - struct of settings
%       gasModel       "reptran coarse" or "reptran medium" (mol_abs_param of uvspec)
%       optics         "mie interpolate" or "hu" (wc_properties of uvspec)
%       nStreams       number of streams of DISORT
%       fad            adiabatic fraction f_ad
%       cw_gm4         adiabatic condensation rate c_w (g m-4)
%       k              (r_v / r_e)^3
%       nCloudLayers   number of cloud layers
%       wavelength_nm  [shortest longest] wavelength (nm)
%       reLimits_um    range of effective radius of the Mie table (um)
%       libradtranFolder, runFolder, cacheFolder, nWorkers, rerun   as in
%                      libradtran_sw_transmittance.m
%   experiment - short name of this set of cases (letters, digits, underscores)
%
% OUTPUTS:
%   cases - the completed table, with the added columns
%       lw_down_Wm2, lw_up_Wm2       irradiances at the surface (W m-2)
%       cloud_thickness_m, re_top_um from adiabatic_cloud_profile.m
%   info  - struct: from_cache, seconds, n_runs, folder, cacheFile, computed
%
% DEPENDENCIES: adiabatic_cloud_profile.m, write_uvspec_cloud_file.m,
%   run_uvspec_batch.m
%
% REFERENCES:
%   Emde, C., and Coauthors, 2016: The libRadtran software package for
%     radiative transfer calculations (version 2.0.1). Geosci. Model Dev., 9,
%     1647-1672, doi:10.5194/gmd-9-1647-2016. (details from memory)
%   Gasteiger, J., and Coauthors, 2014: Representative wavelengths absorption
%     parameterization applied to satellite channels and spectral bands. J.
%     Quant. Spectrosc. Radiat. Transfer, 148, 99-115,
%     doi:10.1016/j.jqsrt.2014.06.024. (details from memory)
%   Hu, Y. X., and K. Stamnes, 1993: An accurate parameterization of the
%     radiative properties of water clouds suitable for use in climate
%     models. J. Climate, 6, 728-742. (details from memory)
%
% By Andrew John Buggee, with help from Claude
%%

function [cases, info] = libradtran_lw_downwelling(cases, R, experiment)

experiment = char(experiment);


% ---------------------------------------------------------------------
% ----------- 1. Complete the table of cases with the defaults ---------
% ---------------------------------------------------------------------

n_cases = height(cases);
settingNames    = ["gasModel" "optics" "nStreams" "fad" "cw_gm4" "k" "nCloudLayers"];
settingDefaults = {string(R.gasModel), string(R.optics), R.nStreams, R.fad, R.cw_gm4, R.k, R.nCloudLayers};

for ss = 1:numel(settingNames)
    if ~ismember(settingNames(ss), cases.Properties.VariableNames)
        cases.(settingNames(ss)) = repmat(settingDefaults{ss}, n_cases, 1);
    end
end
cases.atmosphereFile = string(cases.atmosphereFile);

% The condensation rate c_w of low clouds is 1e-3 to 3e-3 g m-4 (my function adiabatic_lwc_lapse_rate.m,
% after Grosvenor et al. 2018, Eq. 14). A value far outside that range is in other units, and would give a
% cloud of the wrong thickness and droplet size without any other sign of trouble.
if any(cases.cw_gm4 < 0.5e-3 | cases.cw_gm4 > 5e-3)
    error([newline, 'libradtran_lw_downwelling: cw_gm4 must be in g m-4 (about 2e-3), got %g to %g', newline], ...
        min(cases.cw_gm4), max(cases.cw_gm4));
end


% ---------------------------------------------------------------------
% ------------------- Is this request already cached? ------------------
% ---------------------------------------------------------------------

% The atmosphere enters the test through a number computed from the content
% of its file, so a changed profile under an old file name is noticed.
[atm_files, ~, atm_index] = unique(cases.atmosphereFile, 'stable');
atm_checksum = zeros(numel(atm_files), 1);
for aa = 1:numel(atm_files)
    bytes = double(fileread(atm_files(aa)));
    atm_checksum(aa) = mod(sum(bytes .* mod(1:numel(bytes), 65521)), 2^40);
end

signature.request          = cases(:, ["lwp_gm2" "nd_cm3" "cloudBase_km" settingNames]);
signature.atmosphere       = atm_checksum(atm_index);
signature.wavelength_nm    = R.wavelength_nm;
signature.reLimits_um      = R.reLimits_um;
signature.libradtranFolder = char(R.libradtranFolder);

cacheFile   = fullfile(R.cacheFolder, ['libradtran_lw_' experiment '.mat']);
resultNames = ["lw_down_Wm2" "lw_up_Wm2" "cloud_thickness_m" "re_top_um"];

if isfile(cacheFile) && ~R.rerun
    stored = load(cacheFile);
    if isfield(stored, 'signature') && isequaln(stored.signature, signature)
        for rr = 1:numel(resultNames)
            cases.(resultNames(rr)) = stored.cases.(resultNames(rr));
        end
        info = stored.info;
        info.from_cache = true;
        return
    end
end


% ---------------------------------------------------------------------
% ------------------- 2. Clouds and input files per case ---------------
% ---------------------------------------------------------------------

folder = fullfile(R.runFolder, experiment);
if ~isfolder(folder), mkdir(folder); end

dataPath = [char(fullfile(R.libradtranFolder, 'data')) filesep];
uvspec   = fullfile(R.libradtranFolder, 'bin', 'uvspec');

inpFiles    = strings(n_cases, 1);
thickness_m = nan(n_cases, 1);
re_top_um   = nan(n_cases, 1);

for cc = 1:n_cases

    c = cases(cc, :);

    % ----- everything that the clear and the cloudy runs share -----
    lines = ["data_files_path " + dataPath
             "atmosphere_file " + c.atmosphereFile
             "source thermal"
             "wavelength " + compose("%g %g", R.wavelength_nm(1), R.wavelength_nm(2))
             "mol_abs_param " + c.gasModel
             "rte_solver disort"
             "number_of_streams " + c.nStreams
             "albedo 0.0"                                  % a black surface
             "zout sur"
             "output_user edn eup"                         % diffuse down and up; a thermal run has no direct beam
             "output_process sum"
             "quiet"];

    % ----- the cloud -----
    if c.lwp_gm2 > 0

        reLimits_um = R.reLimits_um;
        if c.optics == "hu", reLimits_um(1) = max(reLimits_um(1), 2.5); end       % lower end of that parameterization

        cloud = adiabatic_cloud_profile(c.lwp_gm2, c.nd_cm3, c.cloudBase_km, c.fad * c.cw_gm4, c.k, c.nCloudLayers, reLimits_um);
        thickness_m(cc) = cloud.thickness_m;
        re_top_um(cc)   = cloud.re_top_um;

        cloudFile = fullfile(folder, sprintf('cloud_%04d.dat', cc));
        write_uvspec_cloud_file(cloud, cloudFile);

        lines = [lines
                 "wc_file 1D " + cloudFile
                 "wc_properties " + c.optics
                 "disort_intcor off"];                     %#ok<AGROW>  intensity corrections: not needed for irradiance
    end

    inpFiles(cc) = fullfile(folder, sprintf('case_%04d.INP', cc));
    writelines(lines, inpFiles(cc));

end


% ---------------------------------------------------------------------
% ------------------------- 3. Run, and read ---------------------------
% ---------------------------------------------------------------------

batch = run_uvspec_batch(inpFiles, uvspec, R.nWorkers);

if batch.n_failed > 0
    error([newline, 'libradtran_lw_downwelling: %d of %d uvspec runs gave no output. First one: %s\n%s', newline], ...
        batch.n_failed, batch.n_runs, batch.failed(1), batch.first_error);
end

lw_down_Wm2 = nan(n_cases, 1);  lw_up_Wm2 = nan(n_cases, 1);
for cc = 1:n_cases
    values = sscanf(fileread(replace(inpFiles(cc), ".INP", ".OUT")), '%f');      % two numbers: down, up
    lw_down_Wm2(cc) = values(1);
    lw_up_Wm2(cc)   = values(2);
end

cases.lw_down_Wm2       = lw_down_Wm2;
cases.lw_up_Wm2         = lw_up_Wm2;
cases.cloud_thickness_m = thickness_m;
cases.re_top_um         = re_top_um;


% ---------------------------------------------------------------------
% ------------------------------ 4. Save -------------------------------
% ---------------------------------------------------------------------

info.from_cache = false;
info.seconds    = batch.seconds;
info.n_runs     = batch.n_runs;
info.folder     = folder;
info.cacheFile  = cacheFile;
info.computed   = string(datetime('now'));

if ~isfolder(R.cacheFolder), mkdir(R.cacheFolder); end
save(cacheFile, 'cases', 'info', 'signature');

end
