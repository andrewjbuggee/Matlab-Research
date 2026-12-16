%% An idealized sounding under and above a low marine cloud
%
% DESCRIPTION:
%   Builds the temperature and humidity profile for the libRadtran grid of
%   the longwave analysis from a few numbers:
%
%     * Surface to cloud base: well mixed. The temperature falls at the dry
%       adiabatic rate and the water vapor mixing ratio is constant. Its value
%       is the one that just saturates the air at the cloud base, so the cloud
%       base is the lifting condensation level of this air (a coupled cloud).
%     * Cloud base to inversion base: saturated, moist adiabatic
%       (adiabatic_lwc_lapse_rate.m).
%     * Inversion: the temperature rises linearly by inversionJump_K over
%       inversionDepth_m.
%     * Above: the temperature falls at freeLapse_Kkm down to a smallest
%       value of 216 K, with a constant relative humidity up to 12 km, and
%       5 parts per million by volume of water vapor above that.
%
%   Only textbook physics goes into the profile; the arrangement and the
%   numbers are my choice. The script sets them to the medians of the
%   launches made under low cloud and prints the comparison. A mean of the
%   real soundings would not do, because averaging smears the inversion,
%   whose height differs from launch to launch.
%
% INPUTS:
%   P - struct with the fields
%       surfaceTemp_K, surfacePres_hPa
%       cloudBase_m         height of the cloud base (m)
%       inversionBase_m     height where the inversion starts (m)
%       inversionDepth_m    its thickness (m)
%       inversionJump_K     temperature rise across it (K)
%       freeLapse_Kkm       cooling with height above it (K km-1)
%       freeRh_pct          relative humidity above it (%)
%
% OUTPUTS:
%   snd - struct of column vectors from the surface up: z_m, p_hPa, temp_K,
%         e_hPa (vapor pressure), and the scalars pwv_mm (precipitable water
%         vapor, mm) and cloudBaseTemp_K. The same fields that
%         read_sonde_profile.m returns, so both can be written to a libRadtran
%         file by write_uvspec_atmosphere_file.m.
%
% DEPENDENCIES: adiabatic_lwc_lapse_rate.m
%
% By Andrew John Buggee, with help from Claude
%%

function snd = low_cloud_sounding(P)

g_ms2    = 9.81;                                       % gravitational acceleration (m s-2)
cp_JkgK  = 1004;                                       % specific heat of dry air (J kg-1 K-1)
Rd_JkgK  = 287.04;                                     % gas constant of dry air (J kg-1 K-1)
epsilon  = 0.622;                                      % ratio of the gas constants of dry air and vapor (-)
coldest_K        = 216;                                % temperature of the tropopause (K)
tropospheretop_m = 12000;                              % constant relative humidity up to here (m)
stratosphere_vmr = 5e-6;                               % water vapor above it, volume mixing ratio (-)

es_hPa = @(T_K) 6.112 * exp(17.67 * (T_K - 273.15) ./ (T_K - 29.65));     % Bolton (1980)


% ----- heights: 25 m steps in the lowest 2 km, with the boundaries of the layers added -----
inversion_top_m = P.inversionBase_m + P.inversionDepth_m;
z_m = [0:25:2000, 2250:250:5000, 6000:1000:25000, P.cloudBase_m, P.inversionBase_m, inversion_top_m];
z_m = unique(z_m(:));
n_levels = numel(z_m);

temp_K = nan(n_levels, 1);  p_hPa = nan(n_levels, 1);  e_hPa = nan(n_levels, 1);


% ----- mixing ratio of the well-mixed layer: saturation at the cloud base -----
cloud_base_temp_K = P.surfaceTemp_K - g_ms2 / cp_JkgK * P.cloudBase_m;
mean_temp_K       = 0.5 * (P.surfaceTemp_K + cloud_base_temp_K);
cloud_base_hPa    = P.surfacePres_hPa * exp(-g_ms2 * P.cloudBase_m / (Rd_JkgK * mean_temp_K));
mixing_ratio      = epsilon * es_hPa(cloud_base_temp_K) / (cloud_base_hPa - es_hPa(cloud_base_temp_K));    % kg kg-1

vapor_hPa = @(w, p) w * p / (epsilon + w);             % vapor pressure from the mixing ratio (hPa)


% ----- integrate upward, level by level -----
temp_K(1) = P.surfaceTemp_K;
p_hPa(1)  = P.surfacePres_hPa;
e_hPa(1)  = vapor_hPa(mixing_ratio, p_hPa(1));

for ii = 2:n_levels

    dz_m = z_m(ii) - z_m(ii - 1);

    if z_m(ii) <= P.cloudBase_m                                                  % well-mixed layer
        temp_K(ii) = temp_K(ii - 1) - g_ms2 / cp_JkgK * dz_m;
    elseif z_m(ii) <= P.inversionBase_m                                          % in the cloud layer
        [~, gamma_moist_Kkm] = adiabatic_lwc_lapse_rate(temp_K(ii - 1), p_hPa(ii - 1));
        temp_K(ii) = temp_K(ii - 1) - gamma_moist_Kkm / 1000 * dz_m;
    elseif z_m(ii) <= inversion_top_m                                            % inversion
        temp_K(ii) = temp_K(ii - 1) + P.inversionJump_K * dz_m / P.inversionDepth_m;
    else                                                                         % free troposphere
        temp_K(ii) = max(temp_K(ii - 1) - P.freeLapse_Kkm / 1000 * dz_m, coldest_K);
    end

    % hydrostatic pressure with the mean temperature of the step
    p_hPa(ii) = p_hPa(ii - 1) * exp(-g_ms2 * dz_m / (Rd_JkgK * 0.5 * (temp_K(ii) + temp_K(ii - 1))));

    if z_m(ii) <= P.cloudBase_m
        e_hPa(ii) = min(vapor_hPa(mixing_ratio, p_hPa(ii)), es_hPa(temp_K(ii)));
    elseif z_m(ii) <= P.inversionBase_m
        e_hPa(ii) = es_hPa(temp_K(ii));                                          % saturated
    elseif z_m(ii) <= tropospheretop_m
        e_hPa(ii) = P.freeRh_pct / 100 * es_hPa(temp_K(ii));
    else
        e_hPa(ii) = stratosphere_vmr * p_hPa(ii);
    end

end


% ----- output -----
q = epsilon * e_hPa ./ (p_hPa - (1 - epsilon) * e_hPa);                          % specific humidity (kg kg-1)

snd.z_m    = z_m;
snd.p_hPa  = p_hPa;
snd.temp_K = temp_K;
snd.e_hPa  = e_hPa;
snd.pwv_mm = sum(0.5 * (q(1:end - 1) + q(2:end)) .* (-diff(p_hPa)) * 100) / g_ms2;    % kg m-2 = mm
snd.cloudBaseTemp_K = cloud_base_temp_K;

end
