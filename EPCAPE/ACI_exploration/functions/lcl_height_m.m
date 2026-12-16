%% Height of the lifting condensation level (LCL) with the formula of Bolton (1980)
%
% DESCRIPTION:
%   NOT THE DEFAULT. The ACI scripts use the exact expression of Romps
%   (2017), lcl_height_romps2017_m.m. This function is the alternative,
%   chosen with S.lclMethod = "bolton1980".
%
%   The lifting condensation level is the height at which a parcel of
%   surface air, lifted without mixing, becomes saturated. In a well-mixed
%   ("coupled") marine boundary layer the cloud base sits at the LCL of the
%   surface air, because the same air fills the whole layer. A cloud base
%   well above the surface LCL means the cloud layer is decoupled from the
%   surface, and aerosol measured at the surface may not be the aerosol
%   that feeds the cloud (Jones et al. 2011).
%
%   Two steps:
%
%   (1) Temperature at the LCL, from the surface temperature T (K) and
%       relative humidity U (%), Bolton (1980, eq. 22):
%
%           T_L = 1 / [ 1/(T - 55) - ln(U/100)/2840 ] + 55
%
%       (The equation number is confirmed by Romps 2017, who prints the
%       height form of this formula as his Eq. 2.)
%
%   (2) Height at which the parcel reaches T_L. Below the LCL the parcel
%       is unsaturated and cools at the dry adiabatic lapse rate
%       Gamma_d = g / c_pd, so
%
%           z_LCL = (T - T_L) / Gamma_d
%
%       This is Eq. (2) of Romps (2017) with one change of mine: the heat
%       capacity of dry air, c_pd, in place of that of the moist parcel.
%       It neglects the small effect of water vapor on c_p (about 1 %).
%
%   CHECK (run 1 Dec 2026): for T = 290 K, U = 80 % this function gives
%   T_L = 285.74 K and z_LCL = 436 m. The rule of thumb of about 125 m per
%   kelvin of dew-point depression (Lawrence 2005) gives 434 m for the same
%   air (dew-point depression 3.47 K from the Magnus formula with the
%   constants 17.625 and 243.04 deg C; that the constants are the ones in
%   Lawrence 2005 is from memory).
%
% INPUTS:
%   temp_degC - surface air temperature (degrees Celsius), any array size
%   rh_pct    - relative humidity with respect to liquid water (%), same size
%
% OUTPUTS:
%   z_lcl_m - LCL height above the measurement level (m). NaN where an
%             input is NaN or the humidity is outside (0, 100] %.
%   T_lcl_K - temperature at the LCL (K)
%
% REFERENCES:
%   Bolton, D., 1980: The computation of equivalent potential temperature.
%     Mon. Wea. Rev., 108, 1046-1053,
%     doi:10.1175/1520-0493(1980)108<1046:TCOEPT>2.0.CO;2.
%   Jones, C. R., C. S. Bretherton, and D. Leon, 2011: Coupled vs. decoupled
%     boundary layers in VOCALS-REx. Atmos. Chem. Phys., 11, 7143-7153,
%     doi:10.5194/acp-11-7143-2011.
%   Lawrence, M. G., 2005: The relationship between relative humidity and
%     the dewpoint temperature in moist air: A simple conversion and
%     applications. Bull. Amer. Meteor. Soc., 86, 225-233,
%     doi:10.1175/BAMS-86-2-225.
%   Romps, D. M., 2017: Exact expression for the lifting condensation level.
%     J. Atmos. Sci., 74, 3891-3900, doi:10.1175/JAS-D-17-0102.1.
%
% By Andrew John Buggee, with help from Claude
%%

function [z_lcl_m, T_lcl_K] = lcl_height_m(temp_degC, rh_pct)


% -------------------------------------------------------------------
% ------------------------- Check the inputs ------------------------
% -------------------------------------------------------------------

if ~isequal(size(temp_degC), size(rh_pct))
    error([newline, 'lcl_height_m: temp_degC and rh_pct must be the same size', newline]);
end



% -------------------------------------------------------------------
% -------------------------- Constants ------------------------------
% -------------------------------------------------------------------

g_ms2     = 9.81;       % acceleration of gravity (m s-2)
cp_dry    = 1005;       % specific heat of dry air at constant pressure (J kg-1 K-1)
gamma_dry = g_ms2 / cp_dry;     % dry adiabatic lapse rate (K m-1), about 9.8 K per km



% -------------------------------------------------------------------
% ------------------- Bolton (1980) LCL temperature -----------------
% -------------------------------------------------------------------

T_K = temp_degC + 273.15;

% a relative humidity of 0 % or above 100 % has no LCL above the surface
valid = isfinite(T_K) & isfinite(rh_pct) & rh_pct > 0 & rh_pct <= 100;

T_lcl_K = nan(size(T_K));
T_lcl_K(valid) = 1 ./ ( 1 ./ (T_K(valid) - 55) - log(rh_pct(valid) / 100) / 2840 ) + 55;



% -------------------------------------------------------------------
% --------------- Dry adiabatic ascent to that temperature ----------
% -------------------------------------------------------------------

z_lcl_m = (T_K - T_lcl_K) / gamma_dry;      % NaN where T_lcl_K is NaN


end
