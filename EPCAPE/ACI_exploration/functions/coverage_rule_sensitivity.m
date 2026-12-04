%% Refit the droplet number against the aerosol with different rules for what counts as a cloud scene
%
% DESCRIPTION:
%   build_scene_windows.m averages the cloud-scene minutes over fixed
%   windows and keeps a window only when
%     (1) enough of its minutes pass every filter (S.minPassFraction of
%         the window length), and
%     (2) the NDROP droplet number exists in enough of those passing
%         minutes (S.minCoverage of them) for the window to get an NDROP
%         value.
%   Both thresholds are analysis choices, not physics. This function
%   rebuilds the scene table once for every rule in RULES, with every
%   filter left unchanged (the same minutes pass), and refits
%       ln(NDROP N_d) = a + ACI_N ln(aerosol)
%   for each aerosol measure (CCN at the chosen setpoint, and the
%   accumulation-mode number N_acc).
%
%   For every rule and aerosol it reports four fits:
%     all          every window with an NDROP value and an aerosol value
%     no_low       the same without the windows whose NDROP N_d is below
%                  opt.lowNd_cm3. Admitting short windows admits a tail of
%                  very low NDROP values, and this fit shows how much of
%                  the slope rests on that tail.
%     between      the day means of ln N_d against the day means of
%                  ln aerosol (one point per day)
%     within       the departures from the day means, on days with at
%                  least opt.minScenesPerDay windows (split_within_between.m)
%   The between / within split shows whether a slope comes from clean and
%   polluted DAYS, which also differ in air mass and weather, or from
%   changes of the aerosol WITHIN a day.
%   CAUTION (checked 4 Dec 2026): on the EPCAPE scene tables this split is
%   not robust. The within-day CCN slope changes with opt.minScenesPerDay
%   and is dominated by one day, 3 Jul 2023 (for the ver2 rule it falls
%   from 0.98 to 0.51 without that day), so read it only together with
%   such a check.
%
%   Why this test exists: Pelayo et al. (draft manuscript
%   Paper2_260803_Clean.docx, Fig. 6e,f and Table S7) find ACI_N = 0.57
%   (CCN at 0.1 %) and 0.58 (N_acc) from the same NDROP product, with 2-h
%   windows and no stated minimum number of minutes per window. The scene
%   table of the ACI exploration gives about 0 and 0.26. Changing only the
%   rule above recovers their size of slope (checked 3 Dec 2026, scratch
%   analysis; the C_Pelayo_2026_study folder holds the full comparison).
%
%   IMPLEMENTATION NOTE
%   build_scene_windows.m converts the fraction back to minutes with
%   ceil(S.minPassFraction * window). To get exactly min_pass_min minutes
%   without floating-point surprises (1/30 * 30 can land just above 1 and
%   round up to 2), the fraction is set half a minute below the target:
%   (min_pass_min - 0.5) / window_min. A min_nd_fraction of 0 means "an
%   NDROP value in at least one passing minute": window_mean.m already
%   returns NaN for a window without any value.
%
% INPUTS:
%   D, pass, M, H, A - as for build_scene_windows.m (the 1-min grid, the
%                      cloud-scene minutes, the filter masks, the hourly
%                      CCN and size-distribution tables)
%   S     - the settings struct of the calling script: every field that
%           build_scene_windows.m needs. Its averageWindow_min,
%           minPassFraction and minCoverage are replaced rule by rule.
%   rules - table, one row per rule, with the columns
%             label            short description (string)
%             window_min       window length (minutes)
%             min_pass_min     fewest minutes of the window that pass every filter
%             min_nd_fraction  fewest passing minutes with an NDROP value,
%                              as a fraction of the passing minutes (0 = any)
%   opt   - struct with the fields
%             ccnColumn        column of H.ccn_cm3 (and W.ccn_cm3) to use
%             ccnName          name of the CCN measure for the output, e.g. "CCN 0.1 %"
%             lowNd_cm3        NDROP N_d below which a window is "low" (cm-3)
%             minScenesPerDay  fewest windows a day needs for the within-day fit
%             bootOptions      cell of name-value pairs for fit_linear_model_block_bootstrap.m
%
% OUTPUTS:
%   result - table, one row per rule and aerosol measure:
%       rule, aerosol, window_min, min_pass_min, min_nd_fraction
%       n_windows, n_days        windows and local days in the fit "all"
%       median_pass_min          median number of passing minutes per window
%       nd_p5_cm3, nd_median_cm3 5th percentile and median NDROP N_d (cm-3)
%       n_low                    windows with N_d < opt.lowNd_cm3
%       R                        Pearson correlation of ln N_d and ln aerosol
%       slope, ci_low, ci_high   ACI_N of the fit "all" and its bootstrap interval
%       slope_no_low, ci_low_no_low, ci_high_no_low     the fit "no_low"
%       slope_between, ci_low_between, ci_high_between, n_days_between
%       slope_within,  ci_low_within,  ci_high_within,  n_days_within
%   Ws     - cell array (one per rule) of the rebuilt scene tables
%
% DEPENDENCIES: build_scene_windows.m, fit_linear_model_block_bootstrap.m,
%   fit_coefficient.m, split_within_between.m, safe_log.m
%
% By Andrew John Buggee, with help from Claude
%%

function [result, Ws] = coverage_rule_sensitivity(D, pass, M, H, A, S, rules, opt)


n_rules = height(rules);
result  = table();
Ws      = cell(n_rules, 1);

for rr = 1:n_rules

    % ---------------------------------------------------------------
    % ------------- rebuild the scene table with this rule ----------
    % ---------------------------------------------------------------

    S_rule = S;
    S_rule.averageWindow_min = rules.window_min(rr);
    S_rule.minPassFraction   = (rules.min_pass_min(rr) - 0.5) / rules.window_min(rr);   % see the note above
    S_rule.minCoverage       = rules.min_nd_fraction(rr);

    W = build_scene_windows(D, pass, M, H, A, S_rule);
    Ws{rr} = W;

    aerosol_values = {W.ccn_cm3(:, opt.ccnColumn), W.nacc_cm3};
    aerosol_names  = [string(opt.ccnName), "N_acc"];

    for aa = 1:2

        % -----------------------------------------------------------
        % --------------------- the four fits -----------------------
        % -----------------------------------------------------------

        y = safe_log(W.nd_cm3);                         % ln(NDROP N_d), N_d in cm-3
        x = safe_log(aerosol_values{aa});               % ln(aerosol), aerosol in cm-3
        used = isfinite(x) & isfinite(y);               % windows with both values
        not_low = used & W.nd_cm3 >= opt.lowNd_cm3;

        fit_all   = fit_linear_model_block_bootstrap(y, x, W.local_day, 'Names', "ln aerosol", 'Rows', used,    opt.bootOptions{:});
        fit_nolow = fit_linear_model_block_bootstrap(y, x, W.local_day, 'Names', "ln aerosol", 'Rows', not_low, opt.bootOptions{:});

        % day means (one point per day) and departures from them
        [Z_within, Z_day, day_list] = split_within_between([y, x], W.local_day, used, opt.minScenesPerDay);
        fit_between = fit_linear_model_block_bootstrap(Z_day(:, 1), Z_day(:, 2), day_list, 'Names', "ln aerosol", opt.bootOptions{:});
        fit_within  = fit_linear_model_block_bootstrap(Z_within(:, 1), Z_within(:, 2), W.local_day, 'Names', "ln aerosol", opt.bootOptions{:});

        [b_all, ci_all] = fit_coefficient(fit_all,     "ln aerosol");
        [b_nl,  ci_nl]  = fit_coefficient(fit_nolow,   "ln aerosol");
        [b_bt,  ci_bt]  = fit_coefficient(fit_between, "ln aerosol");
        [b_wi,  ci_wi]  = fit_coefficient(fit_within,  "ln aerosol");

        R = corr(x(used), y(used));                     % Pearson correlation of the logarithms

        result = [result; table(string(rules.label(rr)), aerosol_names(aa), rules.window_min(rr), rules.min_pass_min(rr), ...
            rules.min_nd_fraction(rr), nnz(used), numel(unique(W.local_day(used))), median(W.n_pass(used)), ...
            prctile(W.nd_cm3(used), 5), median(W.nd_cm3(used)), nnz(used & ~not_low), R, ...
            b_all, ci_all(1), ci_all(2), b_nl, ci_nl(1), ci_nl(2), ...
            b_bt, ci_bt(1), ci_bt(2), fit_between.n, b_wi, ci_wi(1), ci_wi(2), fit_within.n_blocks, ...
            'VariableNames', {'rule', 'aerosol', 'window_min', 'min_pass_min', 'min_nd_fraction', ...
            'n_windows', 'n_days', 'median_pass_min', 'nd_p5_cm3', 'nd_median_cm3', 'n_low', 'R', ...
            'slope', 'ci_low', 'ci_high', 'slope_no_low', 'ci_low_no_low', 'ci_high_no_low', ...
            'slope_between', 'ci_low_between', 'ci_high_between', 'n_days_between', ...
            'slope_within', 'ci_low_within', 'ci_high_within', 'n_days_within'})]; %#ok<AGROW>

    end

end

end
