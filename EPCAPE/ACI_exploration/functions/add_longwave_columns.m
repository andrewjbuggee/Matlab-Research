%% Add the longwave irradiance and the variables that control it to the 1-min grid
%
% DESCRIPTION:
%   Takes the 1-min timetable D of load_epcape_aci_inputs.m and adds
%
%     lw_Wm2, lw_clear_Wm2   measured LW down and its clear-sky estimate
%                            (read_radflux_lw.m), W m-2
%     clearsky_status        the RADFLUX clear-sky flag
%     temp_K                 surface air temperature (K)
%     vapor_pressure_hPa     vapor pressure of the surface air (hPa), from
%                            the relative humidity and Bolton's (1980)
%                            saturation vapor pressure
%     cloud_base_temp_K      temperature at the ceilometer cloud base (K),
%                            cloud_base_temperature_K.m
%     bb_air_Wm2             sigma T^4 of the surface air (W m-2)
%     bb_cloud_Wm2           sigma T^4 of the cloud base (W m-2)
%
%   The last two are what the surface air and the cloud base would send
%   down if they were black. They are the natural predictors of the
%   longwave under cloud, because the flux is a weighted sum of emissions at
%   these two temperatures (Shupe and Intrieri 2004, Eq. 2b; the weights are
%   fitted in the script). Using the surface air for the whole layer below
%   the cloud is my simplification.
%
%   The RADFLUX samples are matched to the grid by minute, not by position.
%
% INPUTS:
%   D            - 1-min timetable with temp_degC, rh_pct, pier_cbh_m, lcl_m
%   radflux_file - the combined RADFLUX netCDF file
%   lapse_decoupled_Kkm - see cloud_base_temperature_K.m
%
% OUTPUTS:
%   D       - the same timetable with the new columns
%   qc_info - struct from read_radflux_lw.m (how many samples passed QC)
%
% DEPENDENCIES: read_radflux_lw.m, cloud_base_temperature_K.m
%
% REFERENCES:
%   Bolton, D., 1980: The computation of equivalent potential temperature.
%     Mon. Wea. Rev., 108, 1046-1053 (saturation vapor pressure, his Eq. 10;
%     equation number from memory).
%   Shupe, M. D., and J. M. Intrieri, 2004: Cloud radiative forcing of the
%     Arctic surface: The influence of cloud properties, surface albedo, and
%     solar zenith angle. J. Climate, 17, 616-628.
%
% By Andrew John Buggee, with help from Claude
%%

function [D, qc_info] = add_longwave_columns(D, radflux_file, lapse_decoupled_Kkm)

sigma_Wm2K4 = 5.670374419e-8;                          % Stefan-Boltzmann constant (W m-2 K-4)



% -------------------------------------------------------------------
% ------------- The radiometer samples on the 1-min grid ------------
% -------------------------------------------------------------------

rad = read_radflux_lw(radflux_file);
qc_info = rad.qc_info;

% row of D that holds each sample (the small number guards against rounding)
row = floor(minutes(rad.time - D.time(1)) + 1e-9) + 1;
on_grid = row >= 1 & row <= height(D);

for name = ["lw_Wm2" "lw_clear_Wm2" "clearsky_status"]
    column = nan(height(D), 1);
    column(row(on_grid)) = rad.(name)(on_grid);
    D.(name) = column;
end



% -------------------------------------------------------------------
% ------------- Surface air, cloud base, and their emission ---------
% -------------------------------------------------------------------

D.temp_K = D.temp_degC + 273.15;

saturation_hPa = 6.112 * exp(17.67 * D.temp_degC ./ (D.temp_degC + 243.5));     % Bolton (1980)
D.vapor_pressure_hPa = D.rh_pct / 100 .* saturation_hPa;

D.cloud_base_temp_K = cloud_base_temperature_K(D.temp_K, D.pier_cbh_m, D.lcl_m, lapse_decoupled_Kkm);

D.bb_air_Wm2   = sigma_Wm2K4 * D.temp_K .^ 4;
D.bb_cloud_Wm2 = sigma_Wm2K4 * D.cloud_base_temp_K .^ 4;

end
