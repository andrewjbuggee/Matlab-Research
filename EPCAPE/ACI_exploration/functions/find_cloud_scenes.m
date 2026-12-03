%% Find the minutes of single-layer, non-precipitating, overcast liquid cloud over the Scripps Pier
%
% DESCRIPTION:
%   Applies every cloud-scene filter, minute by minute, to the 1-min grid of
%   EPCAPE measurements, and reports how much data each filter removes.
%   A "cloud scene" minute is one that passes every filter that is switched
%   on. The filters, in the order they are applied:
%
%   The six filters of analysis_filters_1min.m (EPCAPE/SW_trans_vs_CCN,
%   where each is described in full):
%     [daytime]      solar zenith angle < szaMax_deg
%     [lwp]          lwpMin_gm2 < liquid water path < lwpMax_gm2
%     [noPrecip]     no rain at the chosen disdrometers within +/- rainWindow_min
%     [singleLayer]  at most one KAZR-ARSCL cloud layer and no second
%                    ceilometer cloud base
%     [liquid]       proxy for liquid phase: cloud top and base below 3 km
%     [persistence]  the ceilometer sees cloud overhead for most of the
%                    surrounding +/- persistHalfWindow_min minutes
%
%   Three more, added here:
%     [validSW]      the shortwave irradiance passed QC and the clear-sky
%                    estimate is positive (the transmittance needs both).
%                    Always applied.
%     [overcast]     the WHOLE SKY is cloudy: MFRSR sky cover >= minSkyCover
%                    (read_mfrsr_cldod_1min.m). The ceilometer only sees
%                    the zenith, but the pyranometer collects light from
%                    the whole sky dome, so gaps away from the zenith raise
%                    the transmittance without changing the zenith LWP.
%                    One-dimensional reasoning about transmittance needs
%                    overcast sky (Gristey et al. 2020 show how large
%                    three-dimensional effects are under broken cloud).
%                    A minute with no sky-cover value fails.
%     [coupled]      the cloud is coupled to the surface air: the cloud
%                    base is less than maxCbhAboveLcl_m above the lifting
%                    condensation level (LCL) of the surface air (the
%                    criterion of Jones et al. 2011, used by Dedrick et al.
%                    2026 for their low-cloud periods with 150 m). The
%                    1-min difference (ceilometer cloud base - LCL) is
%                    first smoothed with a centered moving median of
%                    coupledSmooth_min minutes, so that a single noisy
%                    cloud-base reading does not flip the answer. Using a
%                    moving median for this is my choice. A minute with no
%                    cloud base or no LCL fails.
%
%   The coupled / decoupled classification is returned even when the
%   coupled filter is switched off, because the analysis also uses it to
%   split the scenes into two groups.
%
% INPUTS:
%   D - 1-min timetable: the output of build_epcape_1min_inputs.m with the
%       added columns sky_cover (0-1) and lcl_m (m)
%   F - struct of settings. All fields of analysis_filters_1min.m, plus:
%       applyOvercast, minSkyCover
%       applyCoupled, maxCbhAboveLcl_m, coupledSmooth_min
%
% OUTPUTS:
%   pass    - logical column, true for every cloud-scene minute
%   M       - struct of logical columns, one per filter (all true if the
%             filter is switched off), plus:
%               M.all              = pass
%               M.is_coupled       the coupled classification, always computed
%               M.cbh_minus_lcl_m  the smoothed (cloud base - LCL), m
%               M.description      what each filter tested, in words
%   cascade - table with one row per applied filter, in order:
%               filter, description,
%               minutes_alone   minutes that pass this filter on its own
%               minutes_left    minutes left after this and all earlier filters
%               hours_left      the same in hours
%               removed_pct     percent of the previous row's minutes removed
%
% DEPENDENCIES: EPCAPE/SW_trans_vs_CCN/functions (analysis_filters_1min.m)
%
% REFERENCES:
%   Jones, C. R., C. S. Bretherton, and D. Leon, 2011: Coupled vs. decoupled
%     boundary layers in VOCALS-REx. Atmos. Chem. Phys., 11, 7143-7153,
%     doi:10.5194/acp-11-7143-2011.
%   Dedrick, J. L., and coauthors, 2026: J. Atmos. Sci., 83, 1061-1082,
%     doi:10.1175/JAS-D-26-0004.1.
%   Gristey, J. J., G. Feingold, I. B. Glenn, K. S. Schmidt, and H. Chen,
%     2020: Surface solar irradiance in continental shallow cumulus fields:
%     Observations and large-eddy simulation. J. Atmos. Sci., 77, 1065-1080,
%     doi:10.1175/JAS-D-19-0261.1.
%
% By Andrew John Buggee, with help from Claude
%%

function [pass, M, cascade] = find_cloud_scenes(D, F)


% -------------------------------------------------------------------
% ------------------------- Check the inputs ------------------------
% -------------------------------------------------------------------

needed_columns = ["sky_cover" "lcl_m" "pier_cbh_m" "sw_Wm2" "sw_clear_Wm2"];
missing = setdiff(needed_columns, string(D.Properties.VariableNames));
if ~isempty(missing)
    error([newline, 'find_cloud_scenes: D is missing the column(s): %s', newline], strjoin(missing, ', '));
end

needed_fields = ["applyOvercast" "minSkyCover" "applyCoupled" "maxCbhAboveLcl_m" "coupledSmooth_min"];
missing = needed_fields(~isfield(F, cellstr(needed_fields)));
if ~isempty(missing)
    error([newline, 'find_cloud_scenes: F is missing the field(s): %s', newline], strjoin(missing, ', '));
end

n_min = height(D);



% -------------------------------------------------------------------
% -------- The six filters shared with the SW_trans_vs_CCN scripts --
% -------------------------------------------------------------------

M = analysis_filters_1min(D, F);



% -------------------------------------------------------------------
% -------------------- Valid shortwave measurement ------------------
% -------------------------------------------------------------------

M.validSW = isfinite(D.sw_Wm2) & isfinite(D.sw_clear_Wm2) & D.sw_clear_Wm2 > 0;
M.description.validSW = 'SW irradiance passed QC and clear-sky estimate > 0';



% -------------------------------------------------------------------
% ------------------------ Overcast (whole sky) ---------------------
% -------------------------------------------------------------------

M.overcast = true(n_min, 1);
if F.applyOvercast
    M.overcast = D.sky_cover >= F.minSkyCover;          % NaN (no value) fails
end
M.description.overcast = sprintf('MFRSR sky cover >= %g', F.minSkyCover);



% -------------------------------------------------------------------
% -------------------- Coupled to the surface air -------------------
% -------------------------------------------------------------------

% height of the cloud base above the LCL of the surface air, smoothed
cbh_minus_lcl_m = D.pier_cbh_m - D.lcl_m;
half_window = floor(F.coupledSmooth_min / 2);
M.cbh_minus_lcl_m = movmedian(cbh_minus_lcl_m, [half_window half_window], 'omitnan');

% movmedian returns a value wherever the window holds ANY data. Keep the
% classification only where the minute itself has a cloud base and an LCL.
M.cbh_minus_lcl_m(~isfinite(cbh_minus_lcl_m)) = NaN;

M.is_coupled = M.cbh_minus_lcl_m < F.maxCbhAboveLcl_m;  % NaN (unknown) -> false

M.coupled = true(n_min, 1);
if F.applyCoupled
    M.coupled = M.is_coupled;
end
M.description.coupled = sprintf('cloud base < %g m above the surface LCL (%g-min median)', ...
    F.maxCbhAboveLcl_m, F.coupledSmooth_min);



% -------------------------------------------------------------------
% ------------------ All filters, and what each removes -------------
% -------------------------------------------------------------------

% the order in which the filters are applied and reported
filter_order = ["daytime" "validSW" "lwp" "noPrecip" "singleLayer" "liquid" "persistence" "overcast" "coupled"];
switched_on  = [F.applyDaytime, true, F.applyLwp, F.applyNoPrecip, F.applySingleLayer, F.applyLiquid, ...
                F.applyPersistence, F.applyOvercast, F.applyCoupled];
applied = filter_order(switched_on);
M.applied = applied;

n_filters = numel(applied);
minutes_alone = zeros(n_filters, 1);
minutes_left  = zeros(n_filters, 1);
removed_pct   = zeros(n_filters, 1);
description   = strings(n_filters, 1);

pass = true(n_min, 1);
n_before = n_min;

for ff = 1:n_filters

    name = applied(ff);

    pass = pass & M.(name);

    minutes_alone(ff) = nnz(M.(name));
    minutes_left(ff)  = nnz(pass);
    removed_pct(ff)   = 100 * (n_before - minutes_left(ff)) / max(n_before, 1);
    description(ff)   = string(M.description.(name));

    n_before = minutes_left(ff);

end

M.all = pass;

cascade = table(applied(:), description, minutes_alone, minutes_left, minutes_left / 60, removed_pct, ...
    'VariableNames', {'filter', 'description', 'minutes_alone', 'minutes_left', 'hours_left', 'removed_pct'});


end
