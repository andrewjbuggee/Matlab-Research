%% Split a variable into groups that hold equal numbers of samples (terciles, quartiles, ...)
%
% DESCRIPTION:
%   Assigns every finite value of x to one of n_groups groups, bounded by
%   the quantiles of x, so that each group holds about the same number of
%   samples (n_groups = 3 gives the lower, middle and upper third).
%   Equal-count groups are used rather than equal-width bins because
%   aerosol and droplet concentrations are strongly skewed: equal-width
%   bins would put most samples in the first bin and a handful in the last.
%
% INPUTS:
%   x        - numeric vector (NaN = missing)
%   n_groups - number of groups (e.g. 3)
%   rows     - (optional) logical vector: compute the quantiles from, and
%              assign groups to, these rows only (default: all rows)
%
% OUTPUTS:
%   group - group number of every sample, 1 (lowest) ... n_groups (highest);
%           NaN where x is missing or the row is not used
%   edges - the n_groups + 1 group boundaries, in the units of x
%           (edges(1) = smallest value used, edges(end) = largest)
%
% By Andrew John Buggee, with help from Claude
%%

function [group, edges] = quantile_groups(x, n_groups, rows)

x = x(:);
if nargin < 3 || isempty(rows)
    rows = true(size(x));
end

use = rows(:) & isfinite(x);

group = nan(size(x));
edges = nan(1, n_groups + 1);
if nnz(use) < n_groups
    return                                        % not enough samples to form the groups
end

% boundaries at the 0, 100/n, 200/n, ... 100 th percentiles
edges = prctile(x(use), linspace(0, 100, n_groups + 1));

% discretize() needs strictly increasing edges. With many repeated values
% two quantiles can coincide; the groups are then not defined.
if any(diff(edges) <= 0)
    error([newline, 'quantile_groups: quantile boundaries coincide (too many repeated values for %d groups)', newline], n_groups);
end

% the outer edges are opened so that the smallest and largest values fall inside
open_edges = edges;
open_edges(1)   = -Inf;
open_edges(end) =  Inf;

group(use) = discretize(x(use), open_edges);

end
