%% Temperature at the ceilometer cloud base, estimated from the surface air
%
% DESCRIPTION:
%   A low cloud radiates to the surface at about the temperature of its
%   base, so the longwave analysis needs that temperature every minute.
%   Radiosondes measure it only a few times a day. This function carries the
%   surface air up to the cloud base instead:
%
%     * below the lifting condensation level (LCL) the air cools at the dry
%       adiabatic rate, g / c_p = 9.8 K km-1 (a well-mixed layer);
%     * between the LCL and a cloud base that lies above it, it cools at
%       lapse_decoupled_Kkm.
%
%   WHAT IS FROM A SOURCE AND WHAT IS NOT. The dry adiabatic rate is
%   textbook physics. The two-part profile and the rate used above the LCL
%   are my choice. A cloud base well above the LCL means a decoupled layer,
%   whose mean lapse rate lies between the moist and the dry adiabat. The
%   value 6.5 K km-1 was picked because it leaves no mean error against the
%   launches.
%
%   CHECK (exploratory run, 15 Dec 2026): 466 radiosondes released at the
%   Pier under low cloud, sounding temperature at the ceilometer cloud base
%   minus this estimate:  mean +0.04 K, standard deviation 0.64 K. A dry
%   adiabat all the way up is 0.68 K too cold on average (standard deviation
%   1.24 K). Part 3 of aci_exploration_lw_downwelling repeats the check.
%
% INPUTS:
%   temp_K              - surface air temperature (K)
%   cbh_m               - cloud-base height above the station (m)
%   lcl_m               - lifting condensation level above the station (m)
%   lapse_decoupled_Kkm - cooling with height between the LCL and the cloud
%                         base (K km-1); 6.5 in the analysis
%
% OUTPUTS:
%   cloud_base_temp_K   - temperature at the cloud base (K); NaN where an
%                         input is missing
%
% By Andrew John Buggee, with help from Claude
%%

function cloud_base_temp_K = cloud_base_temperature_K(temp_K, cbh_m, lcl_m, lapse_decoupled_Kkm)

g_ms2   = 9.81;                                        % gravitational acceleration (m s-2)
cp_JkgK = 1004;                                        % specific heat of dry air (J kg-1 K-1)
gamma_dry_Km       = g_ms2 / cp_JkgK;                  % dry adiabatic lapse rate (K m-1)
gamma_decoupled_Km = lapse_decoupled_Kkm / 1000;       % (K m-1)

% min and max ignore NaN, so missing inputs are put back at the end
below_lcl_m = min(cbh_m, lcl_m);                       % part of the way that is below the LCL (m)
above_lcl_m = max(cbh_m - lcl_m, 0);                   % part of the way that is above it (m)

cloud_base_temp_K = temp_K - gamma_dry_Km * below_lcl_m - gamma_decoupled_Km * above_lcl_m;

cloud_base_temp_K(~isfinite(temp_K) | ~isfinite(cbh_m) | ~isfinite(lcl_m)) = NaN;

end
