%% Read the surface air and ARM's own LCL for every EPCAPE radiosonde launch
%
% DESCRIPTION:
%   For every launch this function returns three things:
%
%   (1) The FIRST READING of the sounding: temperature, humidity, pressure.
%       It does not come from the radiosonde. ARM replaces the first point
%       with the reading of the automatic weather station at the launch site
%       (MAWS), because the sensors of the sonde need moving air (ARM SONDE
%       handbook, DOE/SC-ARM-TR-029, 2025, Sec. 1.2.2). It is the surface
%       parcel of SONDEPARAM, which is "the parcel at the lowest sounding
%       data level" (Zhou et al. 2022, Sec. 4).
%   (2) The FIRST FLIGHT READINGS of the sonde's own sensors: the median of
%       the samples after the first one whose pressure is within layer_hPa
%       of the first (my choice of layer), and their mean height above the
%       launch point.
%   (3) The surface-parcel LCL of ARM's SONDEPARAM product (variable lcl,
%       parcel_type 1), as delivered: m above MEAN SEA LEVEL. It is kept only
%       if data_quality is 0 for the whole launch (the file has no qc_lcl).
%
%   SONDEPARAM files hold no temperature, humidity or pressure, so (1) and
%   (2) are read from ARM's PBLHT files of the same launches, which carry
%   the profile. Those profile variables have no QC flags; only missing
%   values are removed here.
%
% INPUTS:
%   profile_folder    - folder with epcpblhtsonde1mcfarlM1.c1.<date>.<time>.cdf
%   sondeparam_folder - folder with epcsondeparamM1.c1.<date>.<time>.nc
%   layer_hPa         - depth of the layer of (2), hPa (8 m per hPa near the surface)
%
% OUTPUTS:
%   launches - table, one row per launch:
%       time              launch time (UTC, no time zone)
%       temp_degC, rh_pct, pres_hPa                 first reading (MAWS)
%       air_temp_degC, air_rh_pct, air_pres_hPa     first flight readings
%       air_height_m      their height above the launch point (m)
%       lcl_arm_msl_m     SONDEPARAM surface-parcel LCL (m above mean sea level)
%
% DEPENDENCIES: nc_time_utc.m (ACI_exploration/functions)
%
% REFERENCES:
%   Keeler, E., 2025: Balloon-Borne Sounding System (SONDE) Instrument
%     Handbook. DOE/SC-ARM-TR-029.
%   Zhou, A., S. E. Giangrande, D. Wang, and M. Jensen, 2022: Convective
%     Parameters Derived from Radiosonde Data (SONDEPARAM) Value-Added
%     Product Report. DOE/SC-ARM-TR-284.
%
% By Andrew John Buggee, with help from Claude
%%

function launches = read_launch_surface_air(profile_folder, sondeparam_folder, layer_hPa)


% -------------------------------------------------------------------
% ----------------------- Find the files ----------------------------
% -------------------------------------------------------------------

files = dir(fullfile(profile_folder, 'epcpblhtsonde1mcfarlM1.c1.*.cdf'));
if isempty(files)
    error([newline, 'read_launch_surface_air: no radiosonde files in %s', newline], profile_folder);
end

n = numel(files);
n_samples = 40;             % samples read from the start of each profile (1.2 s apart, about 6 m each)

time = NaT(n, 1);
[temp_degC, rh_pct, pres_hPa, air_temp_degC, air_rh_pct, air_pres_hPa, air_height_m, lcl_arm_msl_m] = deal(nan(n, 1));

Rd_JkgK = 287.04;           % gas constant of dry air (J kg-1 K-1)
g_ms2   = 9.81;             % acceleration of gravity (m s-2)



% -------------------------------------------------------------------
% ------------------------- One launch at a time --------------------
% -------------------------------------------------------------------

for ff = 1:n

    % ----- (1) and (2): the start of the profile -----
    file = fullfile(files(ff).folder, files(ff).name);
    t = nc_time_utc(file, 'time');
    m = min(n_samples, numel(t));

    p  = double(ncread(file, 'atm_pres', 1, m));        % hPa
    T  = double(ncread(file, 'air_temp', 1, m));        % deg C
    rh = double(ncread(file, 'rh', 1, m));              % %, with respect to liquid water

    good = isfinite(p) & isfinite(T) & isfinite(rh) & p > 0 & T > -100 & rh >= 0;      % missing = -9999
    time(ff) = t(1);

    if good(1)

        temp_degC(ff) = T(1);
        rh_pct(ff)    = rh(1);
        pres_hPa(ff)  = p(1);

        % the sonde's own sensors, just above the launch point
        near = good & p >= p(1) - layer_hPa;
        near(1) = false;                                % the first reading is the MAWS
        if any(near)
            air_temp_degC(ff) = median(T(near));
            air_rh_pct(ff)    = median(rh(near));
            air_pres_hPa(ff)  = median(p(near));
            % hydrostatic height of that pressure above the first reading
            air_height_m(ff) = Rd_JkgK * (T(1) + 273.15) / g_ms2 * log(p(1) / air_pres_hPa(ff));
        end

    end

    % ----- (3) ARM's LCL of the same launch: the file with the same date and time -----
    parts = split(string(files(ff).name), '.');
    file = fullfile(sondeparam_folder, "epcsondeparamM1.c1." + parts(3) + "." + parts(4) + ".nc");
    if isfile(file)
        parcel = double(ncread(file, 'parcel_type'));
        lcl_km = double(ncread(file, 'lcl', [1 1], [Inf 1]));       % (parcel, time); the same at every time
        lcl_km = lcl_km(parcel == 1);                               % 1 = surface parcel
        quality = double(ncread(file, 'data_quality'));
        if isfinite(lcl_km) && lcl_km > -100 && all(quality == 0)
            lcl_arm_msl_m(ff) = 1000 * lcl_km;                      % km -> m
        end
    end

end

launches = table(time, temp_degC, rh_pct, pres_hPa, air_temp_degC, air_rh_pct, air_pres_hPa, air_height_m, lcl_arm_msl_m);


end
