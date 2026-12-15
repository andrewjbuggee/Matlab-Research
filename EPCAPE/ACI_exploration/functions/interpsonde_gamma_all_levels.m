%% Gamma_ad of each scene from every 20-m level of the interpolated sounding inside the cloud
%
% DESCRIPTION:
%   A check of how scene_adiabaticity.m samples the sounding. There, the
%   temperature and pressure are taken at five fixed fractions of the cloud
%   depth and averaged over the scene's passing minutes. Here, for each
%   scene, the interpolated sounding at the scene's middle minute is taken
%   at EVERY level of its 20-m grid between cloud base and cloud top (the
%   base and top themselves added by linear interpolation), and passed to
%   compute_adiabaticity_Wood2005.m, which evaluates Gamma_ad at the
%   depth-weighted mean in-cloud temperature and pressure (Wood 2005,
%   Sec. 3b). Gamma_ad at the cloud base alone is returned too.
%
% INPUTS:
%   folder   - folder with the daily epcinterpolatedsondeM1.c1.*.nc files
%   t_mid    - middle minute of each scene (datetime, UTC)
%   base_m   - cloud base of each scene (m above ground)
%   top_m    - cloud top of each scene (m above ground)
%
% OUTPUTS:
%   G - table, one row per scene: n_levels, cw_all_gm4 (Gamma_ad from all
%       levels), cw_base_gm4 (Gamma_ad at the cloud base), t_cloud_C, p_cloud_hPa
%
% DEPENDENCIES: nc_time_utc.m, compute_adiabaticity_Wood2005.m
%
% By Andrew John Buggee, with help from Claude
%%

function G = interpsonde_gamma_all_levels(folder, t_mid, base_m, top_m)

n = numel(t_mid);
G = table(zeros(n, 1), nan(n, 1), nan(n, 1), nan(n, 1), nan(n, 1), ...
    'VariableNames', {'n_levels', 'cw_all_gm4', 'cw_base_gm4', 't_cloud_C', 'p_cloud_hPa'});

t_mid = t_mid(:);
if ~isempty(t_mid.TimeZone)
    t_mid.TimeZone = 'UTC';  t_mid.TimeZone = '';
end
need = isfinite(base_m) & isfinite(top_m) & top_m > base_m & ~isnat(t_mid);
days_needed = unique(dateshift(t_mid(need), 'start', 'day'));

for dd = 1:numel(days_needed)
    file = fullfile(folder, "epcinterpolatedsondeM1.c1." + string(days_needed(dd), 'yyyyMMdd') + ".000030.nc");
    if ~isfile(file)
        continue
    end
    z_agl = 1000 * double(ncread(file, 'height')) - double(ncread(file, 'alt'));    % m above ground
    nz = find(z_agl <= 4000, 1, 'last');
    z_agl = z_agl(1:nz);
    tf = nc_time_utc(file, 'time');
    T = double(ncread(file, 'temp', [1 1], [nz Inf]));                % (height x time), deg C
    P = 10 * double(ncread(file, 'bar_pres', [1 1], [nz Inf]));       % hPa
    T(T <= -9998) = NaN;  P(P <= 0) = NaN;

    rows = find(need & dateshift(t_mid, 'start', 'day') == days_needed(dd));
    for ii = rows'
        [~, jt] = min(abs(tf - t_mid(ii)));                          % the sounding minute nearest the scene middle
        inside = z_agl > base_m(ii) & z_agl < top_m(ii);
        z_lev = [base_m(ii); z_agl(inside); top_m(ii)];
        T_lev = interp1(z_agl, T(:, jt), z_lev);
        P_lev = interp1(z_agl, P(:, jt), z_lev);
        if any(~isfinite(T_lev)) || any(~isfinite(P_lev))
            continue
        end
        a  = compute_adiabaticity_Wood2005(z_lev, zeros(size(z_lev)), T_lev, P_lev, 'base_method', 'lowest_sample');
        ab = compute_adiabaticity_Wood2005(z_lev(1:2), [0; 0], [T_lev(1); T_lev(1)], [P_lev(1); P_lev(1)], ...
                                           'base_method', 'lowest_sample');      % the state at the base only
        G.n_levels(ii)    = numel(z_lev);
        G.cw_all_gm4(ii)  = a.Gamma_ad_kg_per_m4 * 1e3;
        G.cw_base_gm4(ii) = ab.Gamma_ad_kg_per_m4 * 1e3;
        G.t_cloud_C(ii)   = a.T_mean_C;
        G.p_cloud_hPa(ii) = a.P_mean_hPa;
    end
end

end
