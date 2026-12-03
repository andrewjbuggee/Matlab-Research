%% Split a set of variables into day means and departures from the day mean
%
% DESCRIPTION:
%   A relationship between aerosol and cloud can come from two places:
%   differences BETWEEN days (a polluted day against a clean day, which
%   also differ in air mass and weather), and changes WITHIN a day (the
%   aerosol rising or falling under the same weather regime). This function
%   separates the two, so that a model can be fitted to each:
%
%     block_mean  the mean of every variable over each block (day)
%     within      every sample minus the mean of its own block
%
%   A fit to the departures removes everything that stays constant during
%   a day, whatever it is, measured or not (the "fixed effects" or
%   "within" estimator of panel-data statistics; I have not attached a
%   reference). It cannot remove things that change together during the
%   day, such as a shared daily cycle.
%
% INPUTS:
%   X         - (n x p) the variables (response and predictors together)
%   block     - (n x 1) block label of every row (the local day)
%   rows      - (n x 1) logical: the rows to use (for example the rows where
%               every variable is finite)
%   min_count - fewest used rows a block needs for its departures to be
%               returned (a day with one scene has no within-day change)
%
% OUTPUTS:
%   within     - (n x p) departures from the block mean; NaN for rows that
%                are not used or belong to a block with < min_count used rows
%   block_mean - (n_blocks x p) mean of the used rows of every block
%   block_list - (n_blocks x 1) the block labels, in the order of block_mean
%   n_in_block - (n_blocks x 1) number of used rows in each block
%
% By Andrew John Buggee, with help from Claude
%%

function [within, block_mean, block_list, n_in_block] = split_within_between(X, block, rows, min_count)

[n, n_vars] = size(X);
block = block(:);
rows  = rows(:);

if numel(block) ~= n || numel(rows) ~= n
    error([newline, 'split_within_between: X, block and rows must have the same number of rows', newline]);
end

% number the blocks that have at least one used row
block_id = nan(n, 1);
[block_id(rows), block_list] = findgroups(block(rows));
n_blocks = numel(block_list);

n_in_block = accumarray(block_id(rows), 1, [n_blocks 1]);

% mean of every variable in every block
block_mean = nan(n_blocks, n_vars);
for vv = 1:n_vars
    block_mean(:, vv) = accumarray(block_id(rows), X(rows, vv), [n_blocks 1]) ./ n_in_block;
end

% departures, for the blocks with enough rows
within = nan(n, n_vars);
enough = rows;
enough(rows) = n_in_block(block_id(rows)) >= min_count;

within(enough, :) = X(enough, :) - block_mean(block_id(enough), :);

end
