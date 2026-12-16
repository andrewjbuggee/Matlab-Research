%% Longwave closure: libRadtran with the launch's own sounding against the pyrgeometer
%
% DESCRIPTION:
%   For each chosen launch, computes the downwelling longwave at the surface
%   from the measured temperature and humidity profile, with or without the
%   cloud that was overhead, and puts it next to what the pyrgeometer
%   measured in the minutes around the launch. If the two agree under black
%   cloud and under clear sky, then the pyrgeometer, the cloud-base height
%   and the model set-up can all be trusted to that accuracy. This is a
%   comparison of a simulation with a measurement, not a validation: both
%   have errors.
%
%   The atmosphere is the launch (read_sonde_profile.m) with its lowest level
%   set to the temperature and vapor pressure of the surface tower, and a
%   standard profile above the top of the ascent
%   (write_uvspec_atmosphere_file.m). The cloud is an adiabatic cloud with
%   the measured liquid water path, its base at the ceilometer cloud base,
%   and one droplet number for all launches. For black cloud that number
%   does not matter.
%
% INPUTS:
%   L          - table of launches (launches_with_surface_data.m), only the
%                rows to compute; uses file, time, temp_K,
%                vapor_pressure_hPa, cbh_m, lwp_gm2
%   with_cloud - logical column: true = put the cloud in
%   nd_cm3     - droplet number of every cloud (cm-3)
%   R          - settings of libradtran_lw_downwelling.m, plus
%                templateFile (standard atmosphere) and co2_ppm
%   experiment - short name for the cache
%
% OUTPUTS:
%   model_lw_Wm2 - simulated LW down at the surface (W m-2), one per launch
%   info         - struct from libradtran_lw_downwelling.m
%
% DEPENDENCIES: read_sonde_profile.m, write_uvspec_atmosphere_file.m,
%   libradtran_lw_downwelling.m
%
% By Andrew John Buggee, with help from Claude
%%

function [model_lw_Wm2, info] = sonde_lw_closure(L, with_cloud, nd_cm3, R, experiment)

n = height(L);
folder = fullfile(R.runFolder, experiment + "_atmospheres");
if ~isfolder(folder), mkdir(folder); end

atmosphereFile = strings(n, 1);
for ll = 1:n

    snd = read_sonde_profile(L.file(ll));

    % the sonde needs some seconds to adjust after release: the tower gives the surface air
    snd.temp_K(1) = L.temp_K(ll);
    snd.e_hPa(1)  = L.vapor_pressure_hPa(ll);

    atmosphereFile(ll) = fullfile(folder, "sonde_" + string(L.time(ll), 'yyyyMMdd_HHmm') + ".dat");
    write_uvspec_atmosphere_file(snd, R.templateFile, R.co2_ppm, atmosphereFile(ll));

end

cases = table();
cases.lwp_gm2        = L.lwp_gm2;
cases.lwp_gm2(~with_cloud) = 0;                        % clear sky
cases.nd_cm3         = repmat(nd_cm3, n, 1);
cases.cloudBase_km   = L.cbh_m / 1000;
cases.cloudBase_km(~with_cloud) = 0;
cases.atmosphereFile = atmosphereFile;

[cases, info] = libradtran_lw_downwelling(cases, R, experiment);
model_lw_Wm2 = cases.lw_down_Wm2;

end
