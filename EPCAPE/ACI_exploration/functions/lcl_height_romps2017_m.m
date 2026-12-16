%% Height of the lifting condensation level (LCL) from the exact expression of Romps (2017)
%
% DESCRIPTION:
%   The lifting condensation level is the height at which a parcel of
%   surface air, lifted without mixing, becomes saturated with respect to
%   liquid water. Romps (2017) derived an exact, explicit expression for it.
%   It is exact for constant heat capacities; the uncertainty of the
%   measured vapor pressures is worth about 5 m (his Sec. 5 and Fig. 3b).
%   The height (Eq. 22c) assumes that the layer below the LCL is well
%   mixed, and is very nearly right if it is not (his Sec. 3).
%
%   It needs the air at ONE level only, not a profile.
%
%   This is the default LCL of the ACI scripts. The older function
%   lcl_height_m.m (Bolton 1980) is kept as the alternative.
%
%   THE EXPRESSION, Romps (2017), Eq. (22), for a parcel with temperature T,
%   pressure p and relative humidity RH (0-1, with respect to liquid):
%
%       T_LCL = c T / W_{-1}( RH^(1/a) c e^c )                       (22a)
%       p_LCL = p (T_LCL / T)^(c_pm / R_m)                           (22b)
%       z_LCL = z + (c_pm / g) (T - T_LCL)                           (22c)
%       a     = c_pm / R_m + (c_vl - c_pv) / R_v                     (22d)
%       b     = -[ E_0v - (c_vv - c_vl) T_trip ] / (R_v T)           (22e)
%       c     = b / a                                                (22f)
%
%   W_{-1} is the lower branch of the Lambert W function, the solution w of
%   w e^w = y with w <= -1. R_m and c_pm are the gas constant and the heat
%   capacity of the moist parcel, weighted by its mass fraction of water
%   vapor q_v (Eqs. 16-17):
%
%       R_m  = (1 - q_v) R_a  + q_v R_v
%       c_pm = (1 - q_v) c_pa + q_v c_pv
%
%   q_v follows from the vapor pressure p_v = RH p_v*(T), with the
%   saturation vapor pressure p_v* of Eq. (4), and the ideal gas law
%   p_v = (R_v q_v / R_m) p given in the text above Eq. (20). Solving that
%   law for q_v is a rearrangement of mine (not printed in the paper):
%
%       q_v = R_a p_v / [ R_v p + (R_a - R_v) p_v ]
%
%   The pressure enters only through q_v, so the LCL depends on it very
%   weakly (Romps 2017, Sec. 5).
%
%   HOW W_{-1} IS COMPUTED (the numerical scheme is mine, not from Romps).
%   MATLAB's lambertw needs the Symbolic Math Toolbox, so the equation is
%   solved here with Newton's method. Taking the logarithm of w e^w = y,
%   with y = RH^(1/a) c e^c and both w and y negative, gives
%
%       f(w) = w + ln(-w) - [ ln(RH)/a + ln(-c) + c ] = 0,   f'(w) = 1 + 1/w
%
%   The start is w = c, the exact solution for RH = 1. For w < -1 the
%   function f is increasing and concave, so after the first step Newton's
%   method approaches the solution from one side and cannot overshoot it.
%
% INPUTS:
%   temp_degC - surface air temperature (degrees Celsius), any array size
%   rh_pct    - relative humidity with respect to liquid water (%), same size
%   pres_hPa  - air pressure (hPa), same size or a scalar
%
% OUTPUTS:
%   z_lcl_m    - LCL height above the measurement level (m). NaN where an
%                input is NaN or the humidity is not positive. A humidity
%                above 100 % (possible within the error of the sensor) is
%                treated as 100 %, which puts the LCL at the measurement
%                level, 0 m (my choice).
%   T_lcl_K    - temperature at the LCL (K)
%   p_lcl_hPa  - pressure at the LCL (hPa)
%
% REFERENCES:
%   Romps, D. M., 2017: Exact expression for the lifting condensation level.
%     J. Atmos. Sci., 74, 3891-3900, doi:10.1175/JAS-D-17-0102.1.
%
% CHECKS (run 15 Dec 2026):
%   - Romps (2017, Sec. 4) quotes an LCL of 1435 m for 300 K and RH = 50 %,
%     and of 1180 m for 260 K and RH = 50 % over ice. This function gives
%     1433.8 m and 1177.5 m at 1000 hPa, the same once rounded to 5 m as the
%     heights in the paper appear to be.
%   - 2000 random parcels (253-313 K, RH 2-100 %, 700-1050 hPa): a bisection
%     for the temperature at which the lifted parcel saturates, which uses
%     Eqs. (4) and (20) and no Lambert W, agrees to 2e-11 m.
%   - For the 1-min air at the Scripps Pier during EPCAPE, Bolton (1980) with
%     a dry adiabat (lcl_height_m.m) is lower by a median of 3.3 m, and never
%     differs by more than 12.4 m.
%
% By Andrew John Buggee, with help from Claude
%%

function [z_lcl_m, T_lcl_K, p_lcl_hPa] = lcl_height_romps2017_m(temp_degC, rh_pct, pres_hPa)


% -------------------------------------------------------------------
% ------------------------- Check the inputs ------------------------
% -------------------------------------------------------------------

if ~isequal(size(temp_degC), size(rh_pct))
    error([newline, 'lcl_height_romps2017_m: temp_degC and rh_pct must be the same size', newline]);
end

if isscalar(pres_hPa)
    pres_hPa = repmat(pres_hPa, size(temp_degC));           % one pressure for every sample
elseif ~isequal(size(pres_hPa), size(temp_degC))
    error([newline, 'lcl_height_romps2017_m: pres_hPa must be a scalar or the same size as temp_degC', newline]);
end

% a pressure in kPa or Pa would go unnoticed, because the LCL hardly depends on it
p_typical_hPa = median(pres_hPa(isfinite(pres_hPa)));
if p_typical_hPa < 200 || p_typical_hPa > 1200
    error([newline, 'lcl_height_romps2017_m: the median pressure is %g. Is it in hPa?', newline], p_typical_hPa);
end



% -------------------------------------------------------------------
% -------------- Constants (values of Romps 2017) -------------------
% -------------------------------------------------------------------

g_ms2    = 9.81;            % acceleration of gravity (m s-2), text below Eq. (2)

T_trip_K  = 273.16;         % triple-point temperature of water (K), Eq. (8)
p_trip_Pa = 611.65;         % triple-point vapor pressure (Pa), Eq. (7)
E0v_Jkg   = 2.3740e6;       % specific internal energy, vapor minus liquid, at the triple point (J kg-1), Eq. (9)

Ra_JkgK  = 287.04;          % gas constant of dry air (J kg-1 K-1), Eq. (18)
Rv_JkgK  = 461;             % gas constant of water vapor (J kg-1 K-1), Eq. (11)

cva_JkgK = 719;             % heat capacity of dry air at constant volume (J kg-1 K-1), Eq. (19)
cvv_JkgK = 1418;            % heat capacity of water vapor at constant volume (J kg-1 K-1), Eq. (6)
cvl_JkgK = 4119;            % heat capacity of liquid water (J kg-1 K-1), Eq. (12)

cpa_JkgK = cva_JkgK + Ra_JkgK;      % dry air at constant pressure, text below Eq. (17)
cpv_JkgK = cvv_JkgK + Rv_JkgK;      % water vapor at constant pressure, text below Eq. (4)



% -------------------------------------------------------------------
% -------------------------- The moist parcel -----------------------
% -------------------------------------------------------------------

% outputs are NaN wherever an input is missing or the air holds no vapor
z_lcl_m   = nan(size(temp_degC));
T_lcl_K   = nan(size(temp_degC));
p_lcl_hPa = nan(size(temp_degC));

valid = isfinite(temp_degC) & isfinite(rh_pct) & isfinite(pres_hPa) & rh_pct > 0;
if ~any(valid(:))
    return
end

T_K  = temp_degC(valid) + 273.15;
p_Pa = pres_hPa(valid) * 100;
RH   = min(rh_pct(valid) / 100, 1);         % 0-1; readings above 100 % count as saturated

% saturation vapor pressure over liquid water (Pa), Eq. (4)
latent_Jkg = E0v_Jkg - (cvv_JkgK - cvl_JkgK) * T_trip_K;       % the bracket shared by Eqs. (4) and (22e)
p_sat_Pa = p_trip_Pa * (T_K / T_trip_K).^((cpv_JkgK - cvl_JkgK) / Rv_JkgK) .* ...
           exp(latent_Jkg / Rv_JkgK * (1/T_trip_K - 1./T_K));

% mass fraction of water vapor (kg kg-1), from the ideal gas law (see the header)
p_v_Pa = RH .* p_sat_Pa;
q_v    = Ra_JkgK * p_v_Pa ./ (Rv_JkgK * p_Pa + (Ra_JkgK - Rv_JkgK) * p_v_Pa);

% gas constant and heat capacity of the moist air, Eqs. (16) and (17)
Rm_JkgK  = (1 - q_v) * Ra_JkgK  + q_v * Rv_JkgK;
cpm_JkgK = (1 - q_v) * cpa_JkgK + q_v * cpv_JkgK;



% -------------------------------------------------------------------
% ------------------- Eq. (22): temperature at the LCL --------------
% -------------------------------------------------------------------

a = cpm_JkgK ./ Rm_JkgK + (cvl_JkgK - cpv_JkgK) / Rv_JkgK;      % Eq. (22d)
b = -latent_Jkg ./ (Rv_JkgK * T_K);                             % Eq. (22e)
c = b ./ a;                                                     % Eq. (22f), about -2.8 near the surface

% w = W_{-1}( RH^(1/a) c e^c ) by Newton's method (see the header)
log_y = log(RH) ./ a + log(-c) + c;
w = c;                                                          % exact for RH = 1
max_iterations = 50;                                            % a handful is enough
converged = false;

for ii = 1:max_iterations

    step = (w + log(-w) - log_y) ./ (1 + 1./w);
    w = w - step;

    if max(abs(step)) < 1e-12
        converged = true;
        break
    end

end

if ~converged
    error([newline, 'lcl_height_romps2017_m: the Lambert W iteration did not converge', newline]);
end

T_lcl = c .* T_K ./ w;                                          % Eq. (22a)



% -------------------------------------------------------------------
% ----------------- Eq. (22): pressure and height -------------------
% -------------------------------------------------------------------

T_lcl_K(valid)   = T_lcl;
p_lcl_hPa(valid) = p_Pa .* (T_lcl ./ T_K).^(cpm_JkgK ./ Rm_JkgK) / 100;     % Eq. (22b)
z_lcl_m(valid)   = cpm_JkgK / g_ms2 .* (T_K - T_lcl);                       % Eq. (22c), above the sensor


end
