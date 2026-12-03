%% Rate at which the liquid water content of an adiabatic cloud increases with height
%
% DESCRIPTION:
%   A parcel of saturated air that rises without mixing cools at the moist
%   adiabatic lapse rate, and the vapor it can no longer hold condenses. The
%   liquid water content L of such a parcel therefore rises with height
%   above cloud base at a rate c_w = dL/dz, called the "condensation rate"
%   or the "water content lapse rate". Grosvenor et al. (2018, Eq. 14) give
%
%       c_w = rho_a (c_p / L_v) (Gamma_m - Gamma_d)
%
%   where rho_a is the air density, c_p the specific heat of dry air, L_v
%   the latent heat of vaporization, and Gamma_d = -g/c_p and Gamma_m the
%   dry and the moist adiabatic rates of temperature change with height
%   (both negative). In this function the lapse rates are written as
%   positive numbers (rates of cooling), so the bracket becomes
%   (g/c_p - Gamma_s), with Gamma_s the moist adiabatic lapse rate.
%
%   WHAT IS FROM A SOURCE AND WHAT IS NOT
%   * The expression for c_w is Grosvenor et al. (2018, Eq. 14); c_p =
%     1004 J kg-1 K-1 and g = 9.81 m s-2 are the values they quote with it.
%   * The moist adiabatic lapse rate is the standard expression
%         Gamma_s = g (1 + L_v r_s / (R_d T)) / (c_p + L_v^2 r_s eps / (R_d T^2))
%     with r_s the saturation mixing ratio (American Meteorological
%     Society Glossary of Meteorology, entry "moist-adiabatic lapse rate";
%     written here from memory: check it before citing).
%   * The saturation vapor pressure is Bolton's (1980) fit,
%         e_s = 6.112 exp(17.67 T_c / (T_c + 243.5))  hPa,  T_c in deg C
%     (his Eq. 10; the equation number is from memory).
%   * L_v = 2.501e6 - 2370 T_c  J kg-1 is a common linear fit (constants
%     from memory; Bolton 1980 gives a fit of this form).
%   * Putting these four pieces into one function is mine.
%
%   CHECK (run 2 Dec 2026): at 288 K and 975 hPa this function gives
%   Gamma_s = 4.74 K km-1 and c_w = 2.40e-3 g m-4; at 283 K and 850 hPa,
%   c_w = 2.01e-3 g m-4. A hand calculation of the same formulas gave
%   2.41e-3 and 2.02e-3 (rounded intermediate steps). I have not compared
%   the function with a published table of c_w. Grosvenor et al. (2018,
%   Sec. 2.3.4) state that c_w depends weakly on pressure and more
%   strongly on temperature, and adopt 8 % as its uncertainty.
%
% INPUTS:
%   temp_K   - air temperature in the cloud (K), any array size
%   pres_hPa - air pressure in the cloud (hPa), same size or scalar
%
% OUTPUTS:
%   c_w_gm4         - condensation rate dL/dz (g m-3 per m = g m-4)
%   gamma_moist_Kkm - moist adiabatic lapse rate (K km-1, positive = cooling with height)
%
% REFERENCES:
%   Grosvenor, D. P., and Coauthors, 2018: Remote sensing of droplet number
%     concentration in warm clouds: A review of the current state of
%     knowledge and perspectives. Rev. Geophys., 56, 409-453,
%     doi:10.1029/2017RG000593. (Eq. 14 and Sec. 2.3.4)
%   Bolton, D., 1980: The computation of equivalent potential temperature.
%     Mon. Wea. Rev., 108, 1046-1053. (publication details from memory)
%
% By Andrew John Buggee, with help from Claude
%%

function [c_w_gm4, gamma_moist_Kkm] = adiabatic_lwc_lapse_rate(temp_K, pres_hPa)

% ----- physical constants -----
g_ms2      = 9.81;         % gravitational acceleration (m s-2)
cp_JkgK    = 1004;         % specific heat of dry air at constant pressure (J kg-1 K-1)
Rd_JkgK    = 287.04;       % gas constant of dry air (J kg-1 K-1)
epsilon    = 0.622;        % ratio of the molar masses of water vapor and dry air (-)

% ----- saturation vapor pressure and mixing ratio -----
temp_degC = temp_K - 273.15;
es_hPa    = 6.112 * exp(17.67 * temp_degC ./ (temp_degC + 243.5));    % Bolton (1980)
rs_kgkg   = epsilon * es_hPa ./ (pres_hPa - es_hPa);                   % saturation mixing ratio (kg kg-1)

% ----- latent heat of vaporization (J kg-1) -----
Lv_Jkg = 2.501e6 - 2370 * temp_degC;

% ----- moist adiabatic lapse rate (K m-1, positive) -----
gamma_moist_Km = g_ms2 * (1 + Lv_Jkg .* rs_kgkg ./ (Rd_JkgK * temp_K)) ./ ...
    (cp_JkgK + Lv_Jkg .^ 2 .* rs_kgkg * epsilon ./ (Rd_JkgK * temp_K .^ 2));

% ----- density of the saturated air (kg m-3), with the virtual-temperature correction -----
qs_kgkg   = rs_kgkg ./ (1 + rs_kgkg);                                  % specific humidity (kg kg-1)
rho_kgm3  = 100 * pres_hPa ./ (Rd_JkgK * temp_K .* (1 + 0.608 * qs_kgkg));

% ----- condensation rate, Grosvenor et al. (2018, Eq. 14) -----
gamma_dry_Km = g_ms2 / cp_JkgK;                                        % dry adiabatic lapse rate (K m-1)
c_w_kgm4     = rho_kgm3 .* (cp_JkgK ./ Lv_Jkg) .* (gamma_dry_Km - gamma_moist_Km);

c_w_gm4         = 1000 * c_w_kgm4;         % kg m-4 -> g m-4
gamma_moist_Kkm = 1000 * gamma_moist_Km;   % K m-1  -> K km-1

end
