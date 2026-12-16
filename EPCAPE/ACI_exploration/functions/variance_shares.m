%% How much of the variance of a response each group of predictors explains
%
% DESCRIPTION:
%   In a regression with correlated predictors there is no single answer to
%   "how much does this one explain". This function gives three numbers for
%   every group of predictors, which bracket the answer:
%
%     alone    R2 of a fit with this group only. It includes everything the
%              group shares with the others.
%     unique   how much R2 falls when the group is removed from the full
%              model. It includes nothing that is shared.
%     average  the increase of R2 when the group enters the model, averaged
%              over all orders in which the groups can enter. These averages
%              add up to the R2 of the full model, so they can be read as
%              shares. This is the measure of Lindeman, Merenda and Gold
%              (1980), described by Gromping (2006) as "LMG".
%
%   None of the three says anything about cause. A predictor that only
%   travels with the real cause can have a large share "alone".
%
% INPUTS:
%   y      - response (column)
%   groups - struct array, one element per group, with the fields
%              name   label
%              X      its predictors (n x number of columns)
%   rows   - logical column, the rows to use. Rows with a missing value in y
%            or in any predictor are left out, so every fit has the same rows.
%
% OUTPUTS:
%   T  - table with one row per group: group, alone, unique, average
%   r2 - R2 of the model with all groups
%   n  - number of rows used
%
% REFERENCES (publication details from memory; papers not opened):
%   Gromping, U., 2006: Relative importance for linear regression in R: the
%     package relaimpo. J. Stat. Softw., 17(1), doi:10.18637/jss.v017.i01.
%   Lindeman, R. H., P. F. Merenda, and R. Z. Gold, 1980: Introduction to
%     Bivariate and Multivariate Analysis. Scott, Foresman.
%
% By Andrew John Buggee, with help from Claude
%%

function [T, r2, n] = variance_shares(y, groups, rows)

n_groups = numel(groups);

% ----- the same complete rows for every fit -----
used = rows(:) & isfinite(y(:));
for gg = 1:n_groups
    used = used & all(isfinite(groups(gg).X), 2);
end
n = nnz(used);

yd = y(used) - mean(y(used));
total = sum(yd .^ 2);


% ----- R2 of every subset of groups -----
% subset number k (0 ... 2^n_groups - 1): bit gg of k says whether group gg is in
n_subsets = 2 ^ n_groups;
r2_subset = zeros(n_subsets, 1);
for kk = 1:(n_subsets - 1)
    X = [];
    for gg = 1:n_groups
        if bitget(kk, gg)
            X = [X, groups(gg).X(used, :)];            %#ok<AGROW>  (a few columns)
        end
    end
    X = X - mean(X, 1);
    X = X ./ std(X, 0, 1);                             % same scale for every column: a stable solution
    residual = yd - X * (X \ yd);
    r2_subset(kk + 1) = 1 - sum(residual .^ 2) / total;
end
r2 = r2_subset(end);


% ----- the three measures -----
alone   = zeros(n_groups, 1);
unique_ = zeros(n_groups, 1);
average = zeros(n_groups, 1);

for gg = 1:n_groups

    bit = 2 ^ (gg - 1);
    alone(gg)   = r2_subset(bit + 1);
    unique_(gg) = r2 - r2_subset(n_subsets - 1 - bit + 1);

    % average over all orders: a subset of size m without the group stands
    % for m! (n - m - 1)! of the n! orders
    for kk = 0:(n_subsets - 1)
        if bitget(kk, gg)
            continue                                   % the group is already in this subset
        end
        m = sum(bitget(kk, 1:n_groups));
        weight = factorial(m) * factorial(n_groups - m - 1) / factorial(n_groups);
        average(gg) = average(gg) + weight * (r2_subset(kk + bit + 1) - r2_subset(kk + 1));
    end

end

T = table(string({groups.name})', alone, unique_, average, 'VariableNames', {'group', 'alone', 'unique', 'average'});

end
