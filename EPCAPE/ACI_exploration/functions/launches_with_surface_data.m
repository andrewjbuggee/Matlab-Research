%% Pair every radiosonde with the surface measurements around its launch
%
% DESCRIPTION:
%   For each launch, averages the 1-min grid over +/- half_window_min and
%   reads the sounding at the ceilometer cloud base. The result is used for
%   three things in the longwave analysis: to check the cloud-base
%   temperature that cloud_base_temperature_K.m estimates from the surface
%   air, to set the model atmosphere to typical EPCAPE conditions, and to
%   compare libRadtran with the pyrgeometer launch by launch.
%
% INPUTS:
%   SL              - struct from read_sonde_low_levels.m
%   D               - 1-min timetable with the columns of add_longwave_columns.m
%   half_window_min - minutes on either side of the launch (10 in the analysis)
%
% OUTPUTS:
%   L - table, one row per launch
%       time, file, p_sfc_hPa, pwv_mm       from the sounding
%       cloud_fraction                      mean ceilometer cloud fraction (0-1)
%       cbh_m, lcl_m                        median cloud base and LCL (m)
%       lwp_gm2                             mean liquid water path (g m-2)
%       temp_K, vapor_pressure_hPa          mean surface air (tower)
%       lw_Wm2, lw_clear_Wm2                mean LW down and clear-sky estimate (W m-2)
%       clear_share                         share of the minutes that RADFLUX calls clear (0-1)
%       is_night                            sun below the horizon at launch
%       sonde_temp_cb_K, sonde_rh_cb_pct    the sounding at the ceilometer cloud base
%       sonde_temp_sfc_K, sonde_rh_sfc_pct  the lowest sounding level
%
% By Andrew John Buggee, with help from Claude
%%

function L = launches_with_surface_data(SL, D, half_window_min)

n = numel(SL.time);
L = table(SL.time, SL.file, SL.p_sfc_hPa, SL.pwv_mm, 'VariableNames', {'time', 'file', 'p_sfc_hPa', 'pwv_mm'});

new_columns = ["cloud_fraction" "cbh_m" "lcl_m" "lwp_gm2" "temp_K" "vapor_pressure_hPa" "lw_Wm2" "lw_clear_Wm2" ...
               "clear_share" "cos_sza" "sonde_temp_cb_K" "sonde_rh_cb_pct"];
for name = new_columns
    L.(name) = nan(n, 1);
end

launch_row = round(minutes(SL.time - D.time(1))) + 1;           % row of D at the launch minute

for ll = 1:n

    rows = (launch_row(ll) - half_window_min):(launch_row(ll) + half_window_min);
    rows = rows(rows >= 1 & rows <= height(D));
    if isempty(rows)
        continue                                                % launch outside the 1-min grid
    end

    L.cloud_fraction(ll)     = mean(D.pier_cloud_frac(rows), 'omitnan');
    L.lcl_m(ll)              = median(D.lcl_m(rows), 'omitnan');
    L.lwp_gm2(ll)            = mean(D.lwp_gm2(rows), 'omitnan');
    L.temp_K(ll)             = mean(D.temp_K(rows), 'omitnan');
    L.vapor_pressure_hPa(ll) = mean(D.vapor_pressure_hPa(rows), 'omitnan');
    L.lw_Wm2(ll)             = mean(D.lw_Wm2(rows), 'omitnan');
    L.lw_clear_Wm2(ll)       = mean(D.lw_clear_Wm2(rows), 'omitnan');
    L.clear_share(ll)        = mean(ismember(D.clearsky_status(rows), [1 2 3]));
    L.cos_sza(ll)            = mean(D.cos_sza(rows), 'omitnan');

    % the cloud base needs at least 5 minutes with a ceilometer reading
    if nnz(isfinite(D.pier_cbh_m(rows))) >= 5
        L.cbh_m(ll)           = median(D.pier_cbh_m(rows), 'omitnan');
        L.sonde_temp_cb_K(ll) = interp1(SL.z_m, SL.temp_K(:, ll), L.cbh_m(ll));
        L.sonde_rh_cb_pct(ll) = interp1(SL.z_m, SL.rh_pct(:, ll), L.cbh_m(ll));
    end

end

L.sonde_temp_sfc_K = SL.temp_K(1, :)';
L.sonde_rh_sfc_pct = SL.rh_pct(1, :)';
L.is_night = L.cos_sza < 0;

end
