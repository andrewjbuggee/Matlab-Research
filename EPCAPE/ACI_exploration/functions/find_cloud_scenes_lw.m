%% Find the minutes of single-layer, non-precipitating, unbroken low cloud over the Scripps Pier, day and night
%
% DESCRIPTION:
%   The longwave version of find_cloud_scenes.m. The scenes are found with
%   the same filters, minute by minute, with three differences that follow
%   from using the longwave:
%
%     * Night is kept. The daytime filter is off unless F.applyDaytime is set.
%     * [validLW] replaces [validSW]: the longwave irradiance passed QC, its
%       clear-sky estimate exists, and so do the temperature and humidity of
%       the surface air.
%     * The MFRSR sky cover cannot be used at night, so the whole-sky test
%       [overcast] is gone. Its place is taken by a stricter [persistence]
%       filter: set F.persistMinFraction = 1, so that the ceilometer saw
%       cloud overhead in EVERY minute with data within +/-
%       persistHalfWindow_min. Part 4 of the script checks this stand-in
%       against the MFRSR in the daytime.
%
%   The filters [daytime], [lwp], [noPrecip], [singleLayer], [liquid] and
%   [persistence] are those of analysis_filters_1min.m (EPCAPE/
%   SW_trans_vs_CCN), described in full there. [coupled] is the filter of
%   find_cloud_scenes.m, with the criterion of Jones et al. (2011).
%
%   The lower limit of the liquid water path is best left at -Inf here and
%   applied to the scene MEANS instead (build_scene_windows_lw.m). Thin
%   cloud is where the longwave responds, the retrieval noise is several
%   g m-2, and dropping only the negative minutes would bias the mean of a
%   thin scene high (my choice).
%
% INPUTS:
%   D - 1-min timetable from load_epcape_aci_inputs.m and add_longwave_columns.m
%   F - struct of settings: all fields of analysis_filters_1min.m, plus
%       applyCoupled, maxCbhAboveLcl_m, coupledSmooth_min
%
% OUTPUTS:
%   pass    - logical column, true for every cloud-scene minute
%   M       - struct of logical columns, one per filter, plus
%               M.all              = pass
%               M.is_coupled       the coupled classification, always computed
%               M.cbh_minus_lcl_m  the smoothed (cloud base - LCL), m
%               M.description      what each filter tested, in words
%   cascade - table with one row per applied filter, in order: filter,
%             description, minutes_alone, minutes_left, hours_left, removed_pct
%             (the same columns as find_cloud_scenes.m)
%
% DEPENDENCIES: EPCAPE/SW_trans_vs_CCN/functions (analysis_filters_1min.m)
%
% REFERENCES:
%   Jones, C. R., C. S. Bretherton, and D. Leon, 2011: Coupled vs. decoupled
%     boundary layers in VOCALS-REx. Atmos. Chem. Phys., 11, 7143-7153,
%     doi:10.5194/acp-11-7143-2011.
%
% By Andrew John Buggee, with help from Claude
%%

function [pass, M, cascade] = find_cloud_scenes_lw(D, F)


% -------------------------------------------------------------------
% ------------------------- Check the inputs ------------------------
% -------------------------------------------------------------------

needed_columns = ["lw_Wm2" "lw_clear_Wm2" "temp_K" "vapor_pressure_hPa" "lcl_m" "pier_cbh_m"];
missing = setdiff(needed_columns, string(D.Properties.VariableNames));
if ~isempty(missing)
    error([newline, 'find_cloud_scenes_lw: D is missing the column(s): %s', newline], strjoin(missing, ', '));
end

needed_fields = ["applyCoupled" "maxCbhAboveLcl_m" "coupledSmooth_min"];
missing = needed_fields(~isfield(F, cellstr(needed_fields)));
if ~isempty(missing)
    error([newline, 'find_cloud_scenes_lw: F is missing the field(s): %s', newline], strjoin(missing, ', '));
end

n_min = height(D);



% -------------------------------------------------------------------
% -------- The six filters shared with the shortwave analysis -------
% -------------------------------------------------------------------

M = analysis_filters_1min(D, F);

% the shared function writes "-Inf < LWP" when there is no lower limit; say it in words
if isinf(F.lwpMin_gm2)
    M.description.lwp = sprintf('LWP measured under cloud, and < %g g m-2 (MWRRET v2, QC)', F.lwpMax_gm2);
end



% -------------------------------------------------------------------
% -------------------- Valid longwave measurement -------------------
% -------------------------------------------------------------------

M.validLW = isfinite(D.lw_Wm2) & isfinite(D.lw_clear_Wm2) & ...
            isfinite(D.temp_K) & isfinite(D.vapor_pressure_hPa);
M.description.validLW = 'LW passed QC; clear-sky estimate and surface air exist';



% -------------------------------------------------------------------
% -------------------- Coupled to the surface air -------------------
% -------------------------------------------------------------------

% height of the cloud base above the LCL of the surface air, smoothed
% exactly as in find_cloud_scenes.m
cbh_minus_lcl_m = D.pier_cbh_m - D.lcl_m;
half_window = floor(F.coupledSmooth_min / 2);
M.cbh_minus_lcl_m = movmedian(cbh_minus_lcl_m, [half_window half_window], 'omitnan');
M.cbh_minus_lcl_m(~isfinite(cbh_minus_lcl_m)) = NaN;

M.is_coupled = M.cbh_minus_lcl_m < F.maxCbhAboveLcl_m;          % NaN (unknown) -> false

M.coupled = true(n_min, 1);
if F.applyCoupled
    M.coupled = M.is_coupled;
end
M.description.coupled = sprintf('cloud base < %g m above the surface LCL (%g-min median)', ...
    F.maxCbhAboveLcl_m, F.coupledSmooth_min);



% -------------------------------------------------------------------
% ------------------ All filters, and what each removes -------------
% -------------------------------------------------------------------

filter_order = ["daytime" "validLW" "lwp" "noPrecip" "singleLayer" "liquid" "persistence" "coupled"];
switched_on  = [F.applyDaytime, true, F.applyLwp, F.applyNoPrecip, F.applySingleLayer, F.applyLiquid, ...
                F.applyPersistence, F.applyCoupled];
applied = filter_order(switched_on);
M.applied = applied;

n_filters     = numel(applied);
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
