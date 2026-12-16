%% Build the longwave analysis table: one row per averaging window of cloud-scene minutes, day and night
%
% DESCRIPTION:
%   The longwave version of build_scene_windows.m. It averages the cloud-
%   scene minutes (find_cloud_scenes_lw.m) over consecutive windows of
%   S.averageWindow_min minutes and attaches the aerosol and the droplet
%   measurements. Each row is one "cloud scene", one data point of the
%   analysis. Every average is taken over ONLY the minutes of the window
%   that pass every filter. A window is kept when at least S.minPassFraction
%   of its minutes pass and its mean liquid water path lies between
%   S.sceneLwpMin_gm2 and S.lwpMax_gm2.
%
%   WHERE EACH COLUMN COMES FROM
%   time                 window start, UTC
%   block_day            the bootstrap block: the 24 h from noon to noon,
%                        local standard time, labelled with the date of the
%                        first noon. A night then lies inside one block,
%                        instead of being cut in two at midnight (my choice).
%   local_hour           local standard time of the middle of the window (h)
%   n_pass               passing minutes behind the window
%   lw_Wm2, lw_sd_Wm2    mean and standard deviation of LW down (W m-2)
%   lw_clear_Wm2         mean clear-sky estimate (W m-2)
%   lwp_gm2, lwp_sd_gm2  mean and standard deviation of the liquid water path (g m-2)
%   temp_K, vapor_pressure_hPa, cloud_base_temp_K, bb_air_Wm2, bb_cloud_Wm2
%                        surface air and cloud base (add_longwave_columns.m)
%   cbh_m, lcl_m, cbh_minus_lcl_m      cloud base, LCL, smoothed difference (m)
%   coupled, decoupled   below / not below S.maxCbhAboveLcl_m (both false if unknown)
%   mu0_day              cosine of the solar zenith angle, 0 at night
%   is_day, is_night     sun higher than 90 - S.daySzaMax_deg / below the horizon
%   nd_cm3, re_um        NDROP droplet number and MFRSR effective radius
%                        (daytime only)
%   sky_cover            MFRSR sky cover (daytime only), 0-1
%   ccn_cm3              Pier CCN at the six supersaturation setpoints (n x 6)
%   nacc_cm3, nait_cm3   accumulation- and Aitken-mode aerosol number (cm-3)
%   psd_class            size-distribution class (1 Broad Accumulation,
%                        2 Bimodal, 3 Broad Aitken; NaN = none or mixed)
%   fm_nd_cm3, fm_ed_um  FM-120 droplet number and effective diameter in the
%                        cloud at Mt. Soledad, hourly (day and night)
%
%   Variables with gaps (cloud base, LCL, NDROP, MFRSR) are averaged over
%   the passing minutes that have a value, and kept only if at least
%   S.minCoverage of the passing minutes have one. Hourly values are placed
%   on the windows by hourly_values_on_windows.m: a window is NaN if any of
%   its passing minutes lies in an hour without a value.
%
% INPUTS:
%   D    - 1-min timetable (load_epcape_aci_inputs.m + add_longwave_columns.m)
%   pass - logical column: the cloud-scene minutes
%   M    - struct of masks from find_cloud_scenes_lw.m (uses M.cbh_minus_lcl_m)
%   H    - hourly timetable of CCN
%   A    - hourly timetable of the aerosol size-distribution fits
%   C    - hourly table of in-cloud FM-120 means (hourly_fm120_in_cloud.m) on
%          the hours of H; hours with rain are left out
%   S    - settings: averageWindow_min, minPassFraction, minCoverage,
%          sceneLwpMin_gm2, lwpMax_gm2, maxCbhAboveLcl_m, utcOffset_h,
%          daySzaMax_deg
%
% OUTPUTS:
%   W - timetable, one row per kept window
%
% DEPENDENCIES: EPCAPE/SW_transmittance (window_mean.m), EPCAPE/
%   SW_trans_vs_CCN/functions (hourly_values_on_windows.m)
%
% By Andrew John Buggee, with help from Claude
%%

function W = build_scene_windows_lw(D, pass, M, H, A, C, S)


% -------------------------------------------------------------------
% ------------------------- Check the inputs ------------------------
% -------------------------------------------------------------------

needed_fields = ["averageWindow_min" "minPassFraction" "minCoverage" "sceneLwpMin_gm2" "lwpMax_gm2" ...
                 "maxCbhAboveLcl_m" "utcOffset_h" "daySzaMax_deg"];
missing = needed_fields(~isfield(S, cellstr(needed_fields)));
if ~isempty(missing)
    error([newline, 'build_scene_windows_lw: S is missing the field(s): %s', newline], strjoin(missing, ', '));
end
if numel(pass) ~= height(D)
    error([newline, 'build_scene_windows_lw: pass must have one element per row of D', newline]);
end
if ~isequal(C.time, H.time) || ~isequal(A.time, H.time)
    error([newline, 'build_scene_windows_lw: H, A and C must share the same hours', newline]);
end

window_min = S.averageWindow_min;



% -------------------------------------------------------------------
% ---------------- Passing minutes in every window ------------------
% -------------------------------------------------------------------

counter = nan(height(D), 1);
counter(pass) = 1;
[t_win, ~, n_pass] = window_mean(D.time, counter, window_min);

W = timetable(t_win(:), n_pass(:), 'VariableNames', {'n_pass'});
W.Properties.DimensionNames{1} = 'time';



% -------------------------------------------------------------------
% ------- Variables that every passing minute has: plain means ------
% -------------------------------------------------------------------

% (find_cloud_scenes_lw.m has already required a value of each of these)
always = ["lw_Wm2" "lw_clear_Wm2" "lwp_gm2" "temp_K" "vapor_pressure_hPa" "bb_air_Wm2"];
for name = always
    W.(name) = passing_mean(D.time, D.(name), pass, window_min);
end

% spread inside the window (standard deviation with divisor n). The scene
% mean is subtracted first, so that no digits are lost in the squares.
W.lw_sd_Wm2  = passing_sd(D.time, D.lw_Wm2,  W.time, W.lw_Wm2,  pass, window_min);
W.lwp_sd_gm2 = passing_sd(D.time, D.lwp_gm2, W.time, W.lwp_gm2, pass, window_min);

% sun: 0 at night, so that a fit can carry day and night together
W.cos_sza = passing_mean(D.time, D.cos_sza, pass, window_min);
W.mu0_day = passing_mean(D.time, max(D.cos_sza, 0), pass, window_min);



% -------------------------------------------------------------------
% --------------------- Variables with gaps -------------------------
% -------------------------------------------------------------------

D.cbh_minus_lcl_m = M.cbh_minus_lcl_m;                          % smoothed, from find_cloud_scenes_lw.m

source_names = ["pier_cbh_m" "lcl_m" "cbh_minus_lcl_m" "cloud_base_temp_K" "bb_cloud_Wm2" "nd_cm3" "re_um" "sky_cover"];
window_names = ["cbh_m"      "lcl_m" "cbh_minus_lcl_m" "cloud_base_temp_K" "bb_cloud_Wm2" "nd_cm3" "re_um" "sky_cover"];

for vv = 1:numel(source_names)
    [x_win, n_val] = passing_mean(D.time, D.(source_names(vv)), pass, window_min);
    x_win(n_val < S.minCoverage * W.n_pass) = NaN;              % too few of the passing minutes have a value
    W.(window_names(vv)) = x_win;
end



% -------------------------------------------------------------------
% ------------------- Hourly values on the windows ------------------
% -------------------------------------------------------------------

n_setpoints = size(H.ccn_cm3, 2);
W.ccn_cm3 = nan(height(W), n_setpoints);
for jj = 1:n_setpoints
    W.ccn_cm3(:, jj) = hourly_values_on_windows(D.time, pass, H.time, H.ccn_cm3(:, jj), window_min);
end

W.nacc_cm3 = hourly_values_on_windows(D.time, pass, A.time, A.nacc_cm3, window_min);
W.nait_cm3 = hourly_values_on_windows(D.time, pass, A.time, A.nait_cm3, window_min);

% the class is a label: a window that straddles two classes gets none
psd_class = hourly_values_on_windows(D.time, pass, A.time, A.cluster, window_min);
psd_class(psd_class ~= round(psd_class)) = NaN;
W.psd_class = psd_class;

% droplets at Mt. Soledad, without the hours that had rain there
dry_hour = ~C.rain;
fm_nd = C.nd_cm3;  fm_nd(~dry_hour) = NaN;
fm_ed = C.ed_um;   fm_ed(~dry_hour) = NaN;
W.fm_nd_cm3 = hourly_values_on_windows(D.time, pass, C.time, fm_nd, window_min);
W.fm_ed_um  = hourly_values_on_windows(D.time, pass, C.time, fm_ed, window_min);



% -------------------------------------------------------------------
% -------------------------- Keep the windows -----------------------
% -------------------------------------------------------------------

enough  = W.n_pass >= ceil(S.minPassFraction * window_min);
in_range = W.lwp_gm2 >= S.sceneLwpMin_gm2 & W.lwp_gm2 <= S.lwpMax_gm2;       % NaN fails
W = W(enough & in_range & isfinite(W.lw_Wm2), :);



% -------------------------------------------------------------------
% --------------------------- Derived columns -----------------------
% -------------------------------------------------------------------

local_time = W.time + hours(S.utcOffset_h);                     % local standard time of the window start

% noon-to-noon block: moving the clock back 12 h puts noon at midnight
W.block_day  = dateshift(local_time - hours(12), 'start', 'day');
W.local_hour = hour(local_time) + minute(local_time) / 60 + window_min / 120;

W.is_day   = W.cos_sza > cosd(S.daySzaMax_deg);
W.is_night = W.cos_sza < 0;

W.coupled   = W.cbh_minus_lcl_m <  S.maxCbhAboveLcl_m;
W.decoupled = W.cbh_minus_lcl_m >= S.maxCbhAboveLcl_m;


end



%% ------------------------------------------------------------------
%  --------------- Window mean over the passing minutes --------------
%  -------------------------------------------------------------------

function [x_win, n_val] = passing_mean(t, x, pass, window_min)

x(~pass) = NaN;                                                 % only the passing minutes count
[~, x_win, n_val] = window_mean(t, x, window_min);
x_win = x_win(:);
n_val = n_val(:);

end


%% ------------------------------------------------------------------
%  --------- Window standard deviation over the passing minutes ------
%  -------------------------------------------------------------------

function sd_win = passing_sd(t, x, t_win, x_win, pass, window_min)

% each minute's deviation from the mean of its own window (the windows are
% consecutive, so the row of a minute's window follows from its time)
window_of_minute = floor(minutes(t - t_win(1)) / window_min + 1e-9) + 1;
deviation = x - x_win(window_of_minute);

sd_win = sqrt(passing_mean(t, deviation .^ 2, pass, window_min));

end
