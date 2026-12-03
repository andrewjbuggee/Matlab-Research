%% Build the analysis table: one row per averaging window of cloud-scene minutes
%
% DESCRIPTION:
%   Averages the cloud-scene minutes (find_cloud_scenes.m) over consecutive,
%   non-overlapping windows of S.averageWindow_min minutes, and attaches
%   the aerosol measurements to each window. Each row of the result is one
%   "cloud scene" that the analysis treats as a data point.
%
%   Every average is taken over ONLY the minutes of the window that pass
%   every filter, so the transmittance, the liquid water path, the droplet
%   number and the aerosol all describe the same minutes.
%
%   A window is kept when at least S.minPassFraction of its minutes pass.
%
%   WHERE EACH COLUMN COMES FROM
%   time              window start, UTC
%   local_day         the local (PST = UTC - 8 h) calendar day of the window.
%                     All daylight hours of one day at this longitude share
%                     one local day (they straddle 00 UTC), so this is the
%                     block used by the day-block bootstrap.
%   T_sw              shortwave transmittance: mean SW down / mean clear-sky
%                     SW down (average_passing_minutes.m, sw_transmittance.m)
%   lwp_gm2           liquid water path, g m-2 (microwave radiometer)
%   sza_deg, mu0      solar zenith angle (degrees) and its cosine
%   n_pass            number of passing minutes behind the window
%   nd_cm3            NDROP droplet number concentration, cm-3
%   tau_mfrsr         MFRSR cloud optical depth (415 nm)
%   re_um             MFRSR effective radius, micrometers
%   sky_cover         MFRSR sky cover (0-1)
%   cbh_m, lcl_m      ceilometer cloud base and surface LCL, m
%   cbh_minus_lcl_m   their smoothed difference (find_cloud_scenes.m), m
%   coupled, decoupled   logical: cbh_minus_lcl_m below / not below
%                     S.maxCbhAboveLcl_m (both false when it is unknown)
%   ccn_cm3           Pier CCN number at the six supersaturation setpoints,
%                     cm-3 (n x 6; the setpoints are in S.ccnSetpoints_pct)
%   nacc_cm3, nait_cm3   accumulation- and Aitken-mode aerosol number, cm-3
%   dhm_um            Hoppel minimum diameter, micrometers
%   psd_class         aerosol size-distribution class (1 Broad Accumulation,
%                     2 Bimodal, 3 Broad Aitken; NaN = none)
%   low_cloud_period  true in the hours Dedrick et al. (2026) flagged as
%                     low-cloud periods
%   tau_star          1 / T_sw - 1, the "transmittance optical depth"
%                     (unitless). See the note below.
%
%   The 1-min variables that are not available in every minute (NDROP,
%   MFRSR, cloud base, LCL) are averaged over the passing minutes that have
%   a value, and the window value is kept only if at least S.minCoverage of
%   the passing minutes have one. The hourly aerosol values are placed on
%   the windows by hourly_values_on_windows.m: each minute takes the value
%   of its hour, and a window is NaN if any passing minute lacks a value.
%
%   NOTE ON tau_star (my own definition, not from a paper)
%   For a cloud that does not absorb, over a dark surface, the two-stream
%   transmittance is T = 1 / (1 + tau (1 - g) / 2) (Bohren and Clothiaux
%   2006, as quoted in Eq. 7.21 of the ACI literature review; I have not
%   checked the book itself). Solving for tau gives
%       tau (1 - g) / 2 = 1 / T - 1  =  tau_star.
%   So tau_star is proportional to the optical depth that a plane-parallel,
%   conservative cloud would need to produce the measured broadband
%   transmittance, and ln(tau_star) is linear in ln(tau). The rearrangement
%   and the name are mine. T_sw is capped at S.maxTswForLog before the
%   transform so that the logarithm stays finite for the few windows with
%   T_sw near or above 1 (cloud-edge enhancement, very thin cloud).
%
% INPUTS:
%   D    - 1-min timetable from load_epcape_aci_inputs.m
%   pass - logical column: the cloud-scene minutes (find_cloud_scenes.m)
%   M    - struct of masks from find_cloud_scenes.m (uses M.cbh_minus_lcl_m)
%   H    - hourly timetable of CCN (load_hourly_ccn_and_supersaturation.m)
%   A    - hourly timetable of size-distribution fits (hourly_pier_size_distribution.m)
%   S    - struct of settings with the fields
%            averageWindow_min   window length, minutes
%            minPassFraction     fewest passing minutes, as a fraction of the window
%            minCoverage         fewest passing minutes with a value, as a
%                                fraction of the passing minutes
%            szaMax_deg          largest solar zenith angle, degrees
%            maxCbhAboveLcl_m    coupled if cloud base - LCL is below this, m
%            utcOffset_h         local time - UTC, hours (-8 for PST)
%            maxTswForLog        cap on T_sw before the tau_star transform
%
% OUTPUTS:
%   W - timetable, one row per kept window
%
% DEPENDENCIES: EPCAPE/SW_trans_vs_CCN/functions (average_passing_minutes.m,
%   hourly_values_on_windows.m), EPCAPE/SW_transmittance (window_mean.m)
%
% REFERENCES:
%   Bohren, C. F., and E. E. Clothiaux, 2006: Fundamentals of Atmospheric
%     Radiation. Wiley-VCH (two-stream transmittance, Sec. 5.2).
%   Dedrick, J. L., and coauthors, 2026: J. Atmos. Sci., 83, 1061-1082,
%     doi:10.1175/JAS-D-26-0004.1.
%
% By Andrew John Buggee, with help from Claude
%%

function W = build_scene_windows(D, pass, M, H, A, S)


% -------------------------------------------------------------------
% ------------------------- Check the inputs ------------------------
% -------------------------------------------------------------------

needed_fields = ["averageWindow_min" "minPassFraction" "minCoverage" "szaMax_deg" ...
                 "maxCbhAboveLcl_m" "utcOffset_h" "maxTswForLog"];
missing = needed_fields(~isfield(S, cellstr(needed_fields)));
if ~isempty(missing)
    error([newline, 'build_scene_windows: S is missing the field(s): %s', newline], strjoin(missing, ', '));
end

if numel(pass) ~= height(D)
    error([newline, 'build_scene_windows: pass must have one element per row of D', newline]);
end

window_min = S.averageWindow_min;

% fewest passing minutes a window needs
min_pass_minutes = ceil(S.minPassFraction * window_min);



% -------------------------------------------------------------------
% -------- Transmittance, LWP and sun angle of every window ---------
% -------------------------------------------------------------------

W = average_passing_minutes(D, pass, window_min, min_pass_minutes, S.szaMax_deg);

W.mu0 = cosd(W.sza_deg);



% -------------------------------------------------------------------
% ------------- 1-min variables with gaps: window means -------------
% -------------------------------------------------------------------

% name in D (or in M), and the name of the column in W
D.cbh_minus_lcl_m = M.cbh_minus_lcl_m;                 % smoothed, from find_cloud_scenes.m

source_names = ["nd_cm3" "tau_mfrsr" "re_um" "sky_cover" "pier_cbh_m" "lcl_m" "cbh_minus_lcl_m"];
window_names = ["nd_cm3" "tau_mfrsr" "re_um" "sky_cover" "cbh_m"      "lcl_m" "cbh_minus_lcl_m"];

for vv = 1:numel(source_names)

    x = D.(source_names(vv));
    x(~pass) = NaN;                                    % only the passing minutes count

    [~, x_win, n_val] = window_mean(D.time, x, window_min);

    % too few of the passing minutes have a value: no window value
    x_win(n_val < S.minCoverage * W.n_pass) = NaN;

    W.(window_names(vv)) = x_win;

end



% -------------------------------------------------------------------
% ------------------- Hourly aerosol on the windows -----------------
% -------------------------------------------------------------------

n_setpoints = size(H.ccn_cm3, 2);
W.ccn_cm3 = nan(height(W), n_setpoints);
for jj = 1:n_setpoints
    W.ccn_cm3(:, jj) = hourly_values_on_windows(D.time, pass, H.time, H.ccn_cm3(:, jj), window_min);
end

W.nacc_cm3 = hourly_values_on_windows(D.time, pass, A.time, A.nacc_cm3, window_min);
W.nait_cm3 = hourly_values_on_windows(D.time, pass, A.time, A.nait_cm3, window_min);
W.dhm_um   = hourly_values_on_windows(D.time, pass, A.time, A.dhm_um,   window_min);

% The class is a label, not a number: a window that straddles two hours
% with different classes averages to a non-integer and gets no class.
psd_class = hourly_values_on_windows(D.time, pass, A.time, A.cluster, window_min);
psd_class(psd_class ~= round(psd_class)) = NaN;
W.psd_class = psd_class;

% Dedrick's low-cloud flag: true only if every passing minute lies in a flagged hour
low_cloud = hourly_values_on_windows(D.time, pass, H.time, double(H.low_cloud_period == 1), window_min);
W.low_cloud_period = low_cloud == 1;



% -------------------------------------------------------------------
% -------------------------- Keep the windows -----------------------
% -------------------------------------------------------------------

% average_passing_minutes.m already set T_sw = NaN where too few minutes pass
W = W(isfinite(W.T_sw) & isfinite(W.lwp_gm2) & W.n_pass >= min_pass_minutes, :);



% -------------------------------------------------------------------
% --------------------------- Derived columns -----------------------
% -------------------------------------------------------------------

% local calendar day (the bootstrap block)
W.local_day = dateshift(W.time + hours(S.utcOffset_h), 'start', 'day');

% coupled / decoupled (both false where cloud base or LCL is unknown)
W.coupled   = W.cbh_minus_lcl_m <  S.maxCbhAboveLcl_m;
W.decoupled = W.cbh_minus_lcl_m >= S.maxCbhAboveLcl_m;

% the transmittance optical depth (see the header note)
W.tau_star = 1 ./ min(W.T_sw, S.maxTswForLog) - 1;


end
