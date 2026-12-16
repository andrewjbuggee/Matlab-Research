%% High-aerosol minus low-aerosol mean of a variable, in bins of liquid water path
%
% DESCRIPTION:
%   The test of Lubin and Vogelmann (2006, their Fig. 3): sort the cloud
%   scenes into narrow bins of liquid water path, and in each bin compare
%   the mean longwave of the scenes with much aerosol and with little. At a
%   nearly fixed liquid water path, what is left of the difference is not
%   caused by the amount of water.
%
%   For every bin the function returns the difference of the two means
%   with two measures of its uncertainty:
%     * a confidence interval from the day-block bootstrap
%       (fit_linear_model_block_bootstrap.m, with the group as the only
%       predictor, 0 = low and 1 = high, so the slope is the difference of
%       the means);
%     * the P value of a two-sample t test with unequal variances (Welch),
%       which treats every scene as independent. Lubin and Vogelmann used t
%       tests. Scenes of one day are not independent, so this P value is too
%       small; it is here for comparison with their paper.
%
% INPUTS:
%   y       - the variable to compare (column), e.g. LW down (W m-2)
%   is_low  - logical column, scenes of the low-aerosol group
%   is_high - logical column, scenes of the high-aerosol group
%   lwp_gm2 - liquid water path (g m-2)
%   edges_gm2 - edges of the bins (g m-2)
%   block   - bootstrap block of every scene
%   bootOptions - cell array of name-value pairs for the bootstrap
%
% OUTPUTS:
%   T - table with one row per bin:
%       lwp_low_gm2, lwp_high_gm2, lwp_median_gm2
%       n_low, n_high, days_low, days_high
%       difference, ci_low, ci_high    high minus low, with its interval
%       p_ttest                        Welch's t test, scenes as independent
%
% REFERENCES:
%   Lubin, D., and A. M. Vogelmann, 2006: A climatologically significant
%     aerosol longwave indirect effect in the Arctic. Nature, 439, 453-456,
%     doi:10.1038/nature04449.
%
% By Andrew John Buggee, with help from Claude
%%

function T = lwp_binned_contrast(y, is_low, is_high, lwp_gm2, edges_gm2, block, bootOptions)

n_bins = numel(edges_gm2) - 1;
T = table();

for bb = 1:n_bins

    in_bin = lwp_gm2 > edges_gm2(bb) & lwp_gm2 <= edges_gm2(bb + 1) & isfinite(y);
    low    = in_bin & is_low;
    high   = in_bin & is_high;

    fit = fit_linear_model_block_bootstrap(y, double(is_high), block, 'Names', "high", ...
        'Rows', low | high, bootOptions{:});
    [difference, ci] = fit_coefficient(fit, "high");

    p_ttest = NaN;
    if nnz(low) > 2 && nnz(high) > 2
        [~, p_ttest] = ttest2(y(high), y(low), 'Vartype', 'unequal');
    end

    T = [T; table(edges_gm2(bb), edges_gm2(bb + 1), median(lwp_gm2(low | high)), ...
        nnz(low), nnz(high), numel(unique(block(low))), numel(unique(block(high))), ...
        difference, ci(1), ci(2), p_ttest, 'VariableNames', ...
        {'lwp_low_gm2', 'lwp_high_gm2', 'lwp_median_gm2', 'n_low', 'n_high', 'days_low', 'days_high', ...
         'difference', 'ci_low', 'ci_high', 'p_ttest'})];             %#ok<AGROW>  (a handful of bins)

end

end
