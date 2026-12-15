%% The saturated-layer depth of the nearest radiosonde launch, for every averaging window
%
% DESCRIPTION:
%   Gives every window (cloud scene) the cloud base, top and depth of the
%   radiosonde launch nearest to it in time. This is the sonde depth of Part 6
%   and Figure 2 of aci_cloud_depth_adiabaticity.m (13 Dec 2026), where the
%   median f_ad was 0.70: the lowest layer with RH >= 98 % of the ascent itself
%   (read_sonde_cloud_boundaries.m), NOT of ARM's soundings interpolated in
%   time (read_interpsonde_rh_layer_1min.m). Between two launches the
%   interpolated humidity is a blend of two profiles, so the layer that stays
%   above 98 % is thinner than in either of them, and f_ad, which goes as
%   1/H^2, comes out too large.
%
%   WHICH LAUNCH. A sonde launched at t crosses the low cloud at about
%   t + cross_delay_min (2 min, at an ascent rate of about 5 m/s). The gap
%   between a launch and a window is 0 if the crossing falls inside the
%   window, and otherwise the time from the crossing to the nearer edge of the
%   window. Every window takes the launch whose crossing is closest to its
%   middle, and gets no depth if the gap is larger than max_gap_min.
%     max_gap_min = 0   only windows that a sonde crossed (exactly the method
%                       of the figure)
%     max_gap_min > 0   also windows up to that many minutes before or after a
%                       crossing, on the assumption that the cloud depth has
%                       not changed in between (my extension)
%   Launches without a saturated layer are skipped, so such a window can take
%   the depth of the next nearest launch, if that one is within max_gap_min.
%
% INPUTS:
%   t_window        - start time of every window (datetime, UTC)
%   window_min      - length of the windows (min)
%   SND             - table of read_sonde_cloud_boundaries.m, one row per launch
%   rh_thr_pct      - the RH threshold of the layer (%); SND must hold the
%                     columns base<rh>_m and top<rh>_m, and it must be the last
%                     threshold SND was built with, the one its c_w belongs to
%   max_gap_min     - largest gap between launch and window (min)
%   cross_delay_min - time from launch to the cloud (min)
%
% OUTPUTS:
%   L - table with one row per window:
%       base_m, top_m, depth_m   the saturated layer (m above ground; m)
%       cw_gm4, t_cloud_C        adiabatic condensation rate (g m-4) and mean
%                                in-cloud temperature (deg C) of that launch
%       gap_min                  time between the window and the nearest launch
%                                that has a layer (min); given for EVERY
%                                window, also beyond max_gap_min
%       depth_any_m              the depth of that launch whatever the gap (m)
%
% By Andrew John Buggee, with help from Claude
%%

function L = launch_depth_on_windows(t_window, window_min, SND, rh_thr_pct, max_gap_min, cross_delay_min)

base_name = sprintf('base%d_m', rh_thr_pct);
top_name  = sprintf('top%d_m',  rh_thr_pct);
if ~all(ismember({base_name, top_name}, SND.Properties.VariableNames))
    error([newline, 'launch_depth_on_windows: the launches have no layer for RH >= %g %%', newline], rh_thr_pct);
end

% the windows as UTC clock readings without a time zone, as the launch times are
t_window = t_window(:);
if ~isempty(t_window.TimeZone)
    t_window.TimeZone = 'UTC';
    t_window.TimeZone = '';
end

% only launches that found a saturated layer, and whose c_w could be computed
% (read_sonde_cloud_boundaries.m needs a layer of more than 20 m for c_w)
use = isfinite(SND.(base_name)) & SND.(top_name) > SND.(base_name) & isfinite(SND.cw_gm4);
SND = SND(use, :);
t_cross = SND.t_launch + minutes(cross_delay_min);                  % the sonde is in the cloud (UTC)


% ----- the launch nearest to the middle of every window -----
t_middle = t_window + minutes(window_min / 2);
[~, nearest] = min(abs(t_middle - t_cross'), [], 2);                % (windows x launches), minimum over launches
t_near = t_cross(nearest);

% time from the crossing to the window: 0 inside it, otherwise to its nearer edge
before = minutes(t_window - t_near);                                % > 0: the sonde came before the window
after  = minutes(t_near - (t_window + minutes(window_min)));        % > 0: the sonde came after the window
gap_min = max(0, max(before, after));


% ----- the layer of that launch, where the launch is close enough in time -----
L = table();
L.base_m      = SND.(base_name)(nearest);
L.top_m       = SND.(top_name)(nearest);
L.cw_gm4      = SND.cw_gm4(nearest);
L.t_cloud_C   = SND.t_cloud_C(nearest);
L.depth_any_m = L.top_m - L.base_m;
L.gap_min     = gap_min;

too_far = gap_min > max_gap_min;
L{too_far, ["base_m" "top_m" "cw_gm4" "t_cloud_C"]} = NaN;
L.depth_m = L.top_m - L.base_m;

end
