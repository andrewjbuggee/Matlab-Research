%% Mean of a variable in each group, with block-bootstrap confidence intervals
%
% DESCRIPTION:
%   For each group (for example the lower, middle and upper third of the
%   CCN concentration), the mean of x with a confidence interval from a
%   day-block bootstrap (mean_block_bootstrap.m), the number of samples and
%   the number of days they come from.
%
% INPUTS:
%   x        - numeric vector (NaN = missing)
%   group    - group number of every sample, 1 ... n_groups (NaN = no group)
%   block    - block label of every sample (the local day)
%   n_groups - number of groups
%   Optional name-value pairs are passed on to the bootstrap:
%   'NBootstrap', 'Seed', 'Confidence_pct'.
%
% OUTPUTS:
%   stats - table with one row per group:
%       group, n, n_days, mean, ci_low, ci_high
%
% By Andrew John Buggee, with help from Claude
%%

function stats = summarize_groups(x, group, block, n_groups, varargin)

x = x(:);
group = group(:);

n       = zeros(n_groups, 1);
n_days  = zeros(n_groups, 1);
mean_x  = nan(n_groups, 1);
ci_low  = nan(n_groups, 1);
ci_high = nan(n_groups, 1);

for gg = 1:n_groups

    in_group = group == gg & isfinite(x);

    [mean_x(gg), ci, n(gg)] = mean_block_bootstrap(x, block, 'Rows', in_group, varargin{:});
    ci_low(gg)  = ci(1);
    ci_high(gg) = ci(2);
    n_days(gg)  = numel(unique(block(in_group)));

    % mean_block_bootstrap returns n = 0 when there are too few samples or days
    if n(gg) == 0
        n(gg) = nnz(in_group);
    end

end

stats = table((1:n_groups)', n, n_days, mean_x, ci_low, ci_high, ...
    'VariableNames', {'group', 'n', 'n_days', 'mean', 'ci_low', 'ci_high'});

end
