%% Adiabaticity of each cloud scene from ground-based measurements (Wood 2005 definition)
%
% DESCRIPTION:
%   Wood (2005, Part I, Sec. 3b) defines the overall adiabaticity of a
%   cloud's vertically integrated liquid water as
%
%       f_ad = LWP / LWP_ad,        LWP_ad = (1/2) Gamma_ad (z_top - z_base)^2
%
%   with Gamma_ad the adiabatic rate of increase of liquid water content
%   with height, "calculated using the mean in-cloud temperature and
%   pressure". He computed it from aircraft profiles. Here every term comes
%   from the ground instead:
%
%     LWP       microwave radiometer (the MWRRET v2 LWP of the scenes)
%     z_base    Pier ceilometer cloud base
%     z_top     top of the lowest KAZR-ARSCL hydrometeor layer
%     Gamma_ad  at the mean in-cloud temperature and pressure, from the
%               interpolated soundings at fixed fractions of the cloud depth
%               (read_interpsonde_cloud_levels_1min.m)
%
%   Gamma_ad and the in-cloud means are computed by Andrew's
%   compute_adiabaticity_Wood2005.m (Hyperspectral_Cloud_Retrievals/
%   VOCALS_REx), so that the ground-based and the in-situ (VOCALS-REx,
%   ORACLES) adiabaticities share one implementation of the thermodynamics.
%   That function is written for an aircraft profile; it is called here
%   with the sonde levels between cloud base and cloud top as the "profile"
%   and with base_method 'lowest_sample', so that its cloud base is the
%   ceilometer base. Its liquid-water inputs are set to zero because only
%   its Gamma_ad and its in-cloud mean temperature and pressure are used;
%   the f_ad below uses the radiometer LWP instead of an in-situ profile.
%   (Using that function this way is my choice.)
%
%   UNITS. compute_adiabaticity_Wood2005.m returns Gamma_ad in kg m-3 per
%   m (= kg m-4); here it is converted to g m-4 (x 1000), the unit of c_w
%   in the other scripts of this folder, so that LWP_ad is in g m-2 when
%   the depth is in m.
%
% INPUTS:
%   base_m    - cloud base of each scene (m above ground), n x 1
%   top_m     - cloud top of each scene (m above ground), n x 1
%   temp_C    - temperature at the levels base + zstar (top - base), n x n_lev (deg C)
%   pres_hPa  - pressure at the same levels, n x n_lev (hPa)
%   lwp_gm2   - liquid water path of each scene (g m-2), n x 1
%   zstar     - the fractions of the cloud depth of the levels, 1 x n_lev
%
% OUTPUTS:
%   A - table, one row per scene, with the columns
%       depth_m          z_top - z_base (m)
%       t_cloud_C        mean in-cloud temperature (deg C)
%       p_cloud_hPa      mean in-cloud pressure (hPa)
%       gamma_m_Kkm      moist adiabatic lapse rate at that state (K km-1)
%       cw_gm4           Gamma_ad (g m-4)
%       lwp_ad_gm2       (1/2) Gamma_ad depth^2 (g m-2)
%       f_ad             LWP / LWP_ad
%
% DEPENDENCIES: compute_adiabaticity_Wood2005.m (Hyperspectral_Cloud_Retrievals/VOCALS_REx)
%
% By Andrew John Buggee, with help from Claude
%%

function A = scene_adiabaticity(base_m, top_m, temp_C, pres_hPa, lwp_gm2, zstar)

n = numel(base_m);
zstar = zstar(:)';

A = table();
A.depth_m     = top_m(:) - base_m(:);
A.t_cloud_C   = nan(n, 1);
A.p_cloud_hPa = nan(n, 1);
A.gamma_m_Kkm = nan(n, 1);
A.cw_gm4      = nan(n, 1);

ok = isfinite(A.depth_m) & A.depth_m > 0 & all(isfinite(temp_C), 2) & all(isfinite(pres_hPa), 2);

for ii = find(ok)'

    altitude_m = base_m(ii) + A.depth_m(ii) * zstar;            % the sonde levels inside the cloud
    adiab = compute_adiabaticity_Wood2005(altitude_m, zeros(size(altitude_m)), temp_C(ii, :), pres_hPa(ii, :), ...
                                          'base_method', 'lowest_sample');

    A.t_cloud_C(ii)   = adiab.T_mean_C;
    A.p_cloud_hPa(ii) = adiab.P_mean_hPa;
    A.gamma_m_Kkm(ii) = adiab.Gamma_m_K_per_km;
    A.cw_gm4(ii)      = adiab.Gamma_ad_kg_per_m4 * 1e3;         % kg m-4 -> g m-4

end

A.lwp_ad_gm2 = 0.5 * A.cw_gm4 .* A.depth_m .^ 2;                 % g m-2 (Wood 2005, Sec. 3b)
A.f_ad       = lwp_gm2(:) ./ A.lwp_ad_gm2;

end
