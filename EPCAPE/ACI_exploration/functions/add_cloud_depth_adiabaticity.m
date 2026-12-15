%% Cloud depth and adiabaticity of every cloud scene, from three depth sources
%
% DESCRIPTION:
%   Adds to the 1-min timetable D and to the scene table W the cloud depth H
%   from three sources, picks one of them with S.depthSource, and computes the
%   adiabaticity of every scene with that depth.
%
%   THE THREE DEPTH SOURCES (m above ground)
%     "radar_ceilometer"  top of the lowest KAZR-ARSCL hydrometeor layer
%                         (read_arscl_layer_1min.m) minus the Pier ceilometer
%                         cloud base. Minutes where the radar top is not above
%                         the ceilometer base get no depth. The base is then
%                         lowered by S.depthOffset_m (0 = no change): the
%                         launches put this depth about 110 m too thin, mostly
%                         because the ceilometer base sits above the saturated
%                         base (aci_cloud_depth_adiabaticity.m, 13 Dec 2026).
%     "sonde_rh"          the lowest layer with RH >= S.sondeRh_pct in the
%                         interpolated soundings (read_interpsonde_rh_layer_1min.m).
%                         Only days with an interpolated-sonde file have it.
%                         Between launches this layer is too thin: halfway
%                         between two launches it has about 0.8 of the depth
%                         the two launches have on average (my check, 14 Dec
%                         2026), because it exists only where the blend of two
%                         humidity profiles still exceeds the threshold.
%     "sonde_launch"      the same layer in the nearest ACTUAL launch, if a
%                         sonde crossed the cloud within S.sondeMaxGap_min of
%                         the scene (launch_depth_on_windows.m). One value per
%                         scene, not per minute. This is the sonde depth of
%                         aci_cloud_depth_adiabaticity.m, Figure 2.
%
%   ADIABATICITY (Wood 2005, Sec. 3b; scene_adiabaticity.m)
%       f_ad = LWP / LWP_ad,   LWP_ad = (1/2) c_w H^2
%   with the radiometer LWP of the scene and c_w (= Gamma_ad) at the mean
%   in-cloud temperature and pressure of the interpolated soundings, sampled
%   at the fractions S.zstar of the cloud depth (read_interpsonde_cloud_levels_1min.m).
%   With "sonde_launch", c_w is that of the launch itself.
%
%   DRIZZLE. W.drizzle_dz_m is the base of the lowest radar layer minus the
%   ceilometer cloud base. Kim et al. (2008, Sec. 3.1) leave out clouds whose
%   radar base lies below the ceilometer base, as a sign of drizzle below the
%   cloud, before they use the adiabaticity.
%
%   WHAT THE FITS USE. ver2's optional adiabaticity term needs only the product
%       f_ad c_w = 2 LWP / H^2
%   (Stephens et al. 2019, Eq. 3, solved for f_ad c_w; the rearrangement is
%   mine), which does not need c_w. It is computed in ln_tau_star_response.m
%   from W.depth_m and W.lwp_gm2, so scenes without a sounding keep the term.
%   f_ad and c_w are added here for the record.
%
%   SCENE MEANS. Every new column is averaged over the passing minutes of each
%   window by add_window_means.m (the averaging rule of ver2). Base, top and
%   depth are set to NaN together, so the mean top minus the mean base equals
%   the mean depth.
%
% INPUTS:
%   D          - the 1-min timetable of load_epcape_aci_inputs.m (needs pier_cbh_m)
%   W          - the scene table of build_scene_windows.m (needs lwp_gm2)
%   pass       - logical column, the cloud-scene minutes of W (find_cloud_scenes.m)
%   S          - settings struct: depthSource, sondeRh_pct, sondeMaxGap_min,
%                sondeCrossDelay_min, depthOffset_m, zstar, rebuildDepthCache,
%                averageWindow_min, minCoverage
%   paths      - struct with paths.files.arscl, paths.interpSonde and paths.sondeLaunch
%   outFolder  - folder of the caches
%
% OUTPUTS:
%   D - with the new 1-min columns depth_rc_m, depth_sonde_m (both sources),
%       cloud_base_m, cloud_top_m, depth_m (the chosen source; m above ground / m;
%       NaN for "sonde_launch", which has no 1-min values), drizzle_dz_m (m)
%   W - with the scene means of those columns and t_cloud_C (deg C), cw_gm4
%       (g m-4) and f_ad (dimensionless), from the chosen source; and for every
%       choice depth_launch_m (m), the depth of the nearest launch at any gap,
%       and launch_gap_min (min), the time to that launch
%   SND - the table of launches (read_sonde_cloud_boundaries.m), for
%       add_depth_to_windows.m
%
% DEPENDENCIES: launch_depth_on_windows.m, read_sonde_cloud_boundaries.m,
%               read_arscl_layer_1min.m, read_interpsonde_rh_layer_1min.m,
%               read_interpsonde_cloud_levels_1min.m, add_window_means.m,
%               scene_adiabaticity.m (and through it compute_adiabaticity_Wood2005.m,
%               Hyperspectral_Cloud_Retrievals/VOCALS_REx)
%
% By Andrew John Buggee, with help from Claude
%%

function [D, W, SND] = add_cloud_depth_adiabaticity(D, W, pass, S, paths, outFolder)


needed_fields = ["depthSource" "sondeRh_pct" "sondeMaxGap_min" "sondeCrossDelay_min" "depthOffset_m" ...
                 "zstar" "fadRange" "rebuildDepthCache"];
missing = needed_fields(~isfield(S, cellstr(needed_fields)));
if ~isempty(missing)
    error([newline, 'add_cloud_depth_adiabaticity: S is missing the field(s): %s', newline, ...
           'Reload ver2 from disk: its Part 2 sets them.', newline], strjoin(missing, ', '));
end


% ----- source 1: radar cloud top minus ceilometer cloud base -----
L1 = read_arscl_layer_1min(paths.files.arscl, D.time, fullfile(outFolder, 'arscl_layer1_1min.mat'), ...
                           S.rebuildDepthCache);
rcTop_m  = L1.top1_m;                                 % top of the lowest radar layer (m above ground)
rcBase_m = D.pier_cbh_m;                              % ceilometer cloud base (m above ground)
noDepth  = ~(rcTop_m > rcBase_m);                     % no radar top above the ceilometer base (or a value missing)
rcTop_m(noDepth)  = NaN;
rcBase_m(noDepth) = NaN;
rcBase_m = rcBase_m - S.depthOffset_m;                % optional correction of the depth (see the description)
D.depth_rc_m = rcTop_m - rcBase_m;

% drizzle proxy: how far the lowest radar layer starts below (< 0) the ceilometer cloud base
D.drizzle_dz_m = L1.base1_m - D.pier_cbh_m;


% ----- source 2: the lowest saturated layer of the interpolated soundings -----
sondeCache = fullfile(outFolder, sprintf('interpsonde_rh%g_layer_1min.mat', S.sondeRh_pct));
R = read_interpsonde_rh_layer_1min(paths.interpSonde, D.time, S.sondeRh_pct, sondeCache, S.rebuildDepthCache);
D.depth_sonde_m = R.top_m - R.base_m;


% ----- source 3: the saturated layer of the nearest actual launch, per scene -----
launchCache = fullfile(outFolder, sprintf('sonde_launch_rh%g_boundaries.mat', S.sondeRh_pct));
SND = read_sonde_cloud_boundaries(paths.sondeLaunch, S.sondeRh_pct, launchCache, S.rebuildDepthCache);
Lnch = launch_depth_on_windows(W.time, S.averageWindow_min, SND, S.sondeRh_pct, S.sondeMaxGap_min, S.sondeCrossDelay_min);
W.depth_launch_m = Lnch.depth_any_m;                  % whatever the gap, for the comparisons
W.launch_gap_min = Lnch.gap_min;


% ----- the source used for the adiabaticity -----
switch S.depthSource
    case "radar_ceilometer"
        D.cloud_base_m = rcBase_m;
        D.cloud_top_m  = rcTop_m;
    case "sonde_rh"
        D.cloud_base_m = R.base_m;
        D.cloud_top_m  = R.top_m;
    case "sonde_launch"
        D.cloud_base_m = nan(height(D), 1);           % one value per scene, not per minute: filled in W below
        D.cloud_top_m  = nan(height(D), 1);
    otherwise
        error([newline, 'S.depthSource must be "radar_ceilometer", "sonde_rh" or "sonde_launch"', newline]);
end
D.depth_m = D.cloud_top_m - D.cloud_base_m;

% scene means of the 1-min columns (the averaging rule of ver2)
W = add_window_means(W, D, pass, ["depth_rc_m" "depth_sonde_m" "drizzle_dz_m" "cloud_base_m" "cloud_top_m" "depth_m"], S);


% ----- the launches bring their own c_w, so nothing more has to be read for them -----
if S.depthSource == "sonde_launch"
    W.cloud_base_m = Lnch.base_m;
    W.cloud_top_m  = Lnch.top_m;
    W.depth_m      = Lnch.depth_m;
    W.t_cloud_C    = Lnch.t_cloud_C;                                % mean in-cloud temperature (deg C)
    W.cw_gm4       = Lnch.cw_gm4;                                   % g m-4
    W.f_ad         = W.lwp_gm2 ./ (0.5 * W.cw_gm4 .* W.depth_m .^ 2);   % Wood (2005), Sec. 3b
    return
end


% ----- temperature and pressure inside the cloud of every minute that has a depth -----
% (all such minutes, not only the passing ones, so that the cache does not depend on the filters)
levelCache = fullfile(outFolder, "interpsonde_levels_1min_" + S.depthSource + ".mat");
C = read_interpsonde_cloud_levels_1min(paths.interpSonde, D.time, D.cloud_base_m, D.cloud_top_m, S.zstar, ...
                                       levelCache, S.rebuildDepthCache);

% the levels go into a temporary timetable with the times of D, so that D does not grow by 2 x n_lev columns
tempNames = "sonde_t" + (1:numel(S.zstar)) + "_C";      % temperature at the levels (deg C)
presNames = "sonde_p" + (1:numel(S.zstar)) + "_hPa";    % pressure at the levels (hPa)
Dlev = D(:, {});
for jj = 1:numel(S.zstar)
    Dlev.(tempNames(jj)) = C.temp_C(:, jj);
    Dlev.(presNames(jj)) = C.pres_hPa(:, jj);
end


% ----- scene means of the levels -----
Wlev = add_window_means(W(:, "n_pass"), Dlev, pass, [tempNames presNames], S);   % needs W.n_pass


% ----- adiabaticity of every scene (Wood 2005; scene_adiabaticity.m) -----
A = scene_adiabaticity(W.cloud_base_m, W.cloud_top_m, Wlev{:, tempNames}, Wlev{:, presNames}, W.lwp_gm2, S.zstar);
W.t_cloud_C = A.t_cloud_C;                             % mean in-cloud temperature (deg C)
W.cw_gm4    = A.cw_gm4;                                % adiabatic rate of increase of LWC with height (g m-4)
W.f_ad      = A.f_ad;                                  % LWP / LWP_ad

end
