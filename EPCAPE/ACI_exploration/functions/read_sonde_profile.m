%% Read one EPCAPE radiosonde launch as a clean profile against height
%
% DESCRIPTION:
%   Reads pressure, temperature and relative humidity of one launch from the
%   ARM pblhtsonde files of the Pier site, keeps the ascent, and computes the
%   height above the launch site from the hypsometric equation with the
%   virtual temperature (textbook). The reading and cleaning rules are those
%   of read_sonde_cloud_boundaries.m, with one difference: samples up to
%   10 hPa are kept, because a longwave calculation needs the whole column.
%
% INPUTS:
%   file - path of one file epcpblhtsonde1mcfarlM1.c1.<date>.<time>.cdf
%
% OUTPUTS:
%   snd - struct of column vectors, from the surface up
%       time       launch time (datetime, UTC), scalar
%       z_m        height above the launch site (m)
%       p_hPa      pressure (hPa)
%       temp_K     temperature (K)
%       rh_pct     relative humidity (%), as measured
%       e_hPa      vapor pressure (hPa), from the relative humidity limited to
%                  100 % and Bolton's (1980) saturation vapor pressure
%       pwv_mm     precipitable water vapor of the sounding (mm), scalar
%       ok         false if the file has fewer than 50 good samples
%
% DEPENDENCIES: nc_time_utc.m
%
% REFERENCES:
%   Bolton, D., 1980: The computation of equivalent potential temperature.
%     Mon. Wea. Rev., 108, 1046-1053 (publication details from memory).
%
% By Andrew John Buggee, with help from Claude
%%

function snd = read_sonde_profile(file)

Rd_JkgK = 287.04;                                      % gas constant of dry air (J kg-1 K-1)
g_ms2   = 9.81;                                        % gravitational acceleration (m s-2)
epsilon = 0.622;                                       % ratio of the gas constants of dry air and vapor (-)

time   = nc_time_utc(file, 'time');
p_hPa  = double(ncread(file, 'atm_pres'));             % hPa
T_degC = double(ncread(file, 'air_temp'));             % deg C
rh_pct = double(ncread(file, 'rh'));                   % %

% good samples only, then the monotonic ascent
good = isfinite(p_hPa) & isfinite(T_degC) & isfinite(rh_pct) & ...
       p_hPa > 10 & p_hPa < 1100 & T_degC > -90 & T_degC < 60 & rh_pct >= 0;
time = time(good);  p_hPa = p_hPa(good);  T_degC = T_degC(good);  rh_pct = rh_pct(good);

snd = struct('time', NaT, 'z_m', [], 'p_hPa', [], 'temp_K', [], 'rh_pct', [], 'e_hPa', [], 'pwv_mm', NaN, 'ok', false);
if numel(p_hPa) < 50
    return
end

lowest_so_far = cummin(p_hPa);                         % the lowest pressure reached up to each sample
ascent = [true; p_hPa(2:end) < lowest_so_far(1:end - 1)];
p_hPa = p_hPa(ascent);  T_degC = T_degC(ascent);  rh_pct = rh_pct(ascent);

% vapor pressure, specific humidity, virtual temperature
e_hPa = min(rh_pct, 100) / 100 .* (6.112 * exp(17.67 * T_degC ./ (T_degC + 243.5)));
q     = epsilon * e_hPa ./ (p_hPa - (1 - epsilon) * e_hPa);                     % specific humidity (kg kg-1)
Tv_K  = (T_degC + 273.15) .* (1 + 0.608 * q);                                   % virtual temperature (K)

% hypsometric height above the launch site, layer by layer
dz_m = Rd_JkgK / g_ms2 * 0.5 * (Tv_K(1:end - 1) + Tv_K(2:end)) .* log(p_hPa(1:end - 1) ./ p_hPa(2:end));

snd.time   = time(1);
snd.z_m    = [0; cumsum(dz_m)];
snd.p_hPa  = p_hPa;
snd.temp_K = T_degC + 273.15;
snd.rh_pct = rh_pct;
snd.e_hPa  = e_hPa;
snd.pwv_mm = sum(0.5 * (q(1:end - 1) + q(2:end)) .* (-diff(p_hPa)) * 100) / g_ms2;     % kg m-2 = mm
snd.ok     = true;

end
