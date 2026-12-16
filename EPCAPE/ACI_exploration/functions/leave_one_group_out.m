%% Refit a regression with one group of rows left out at a time
%
% DESCRIPTION:
%   Shows whether one period carries a result. The rows are split by a label
%   (for example the calendar month), the model is refitted once without
%   each label, and the coefficient of one predictor is recorded. If all the
%   refits agree with the fit to all rows, no single period dominates; if one
%   of them moves the coefficient by as much as its confidence interval, the
%   result rests on that period.
%
% INPUTS:
%   y, X   - response (column) and predictors (one column each) of the model
%   column - the column of X whose coefficient is wanted
%   rows   - logical column, the rows of the full fit
%   label  - label of every row (datetime, string or number)
%
% OUTPUTS:
%   T - table with one row per label: label, n_left_out, estimate
%   estimate_all - the coefficient with all rows
%
% By Andrew John Buggee, with help from Claude
%%

function [T, estimate_all] = leave_one_group_out(y, X, column, rows, label)

used = rows(:) & isfinite(y(:)) & all(isfinite(X), 2);
estimate_all = coefficient(y(used), X(used, :), column);

labels = unique(label(used));
n_labels = numel(labels);
n_left_out = zeros(n_labels, 1);
estimate   = nan(n_labels, 1);

for kk = 1:n_labels
    out = used & label(:) == labels(kk);
    keep = used & ~out;
    n_left_out(kk) = nnz(out);
    estimate(kk)   = coefficient(y(keep), X(keep, :), column);
end

T = table(labels(:), n_left_out, estimate, 'VariableNames', {'label', 'n_left_out', 'estimate'});

end


%% ----- least-squares coefficient of one column of X -----
function b = coefficient(y, X, column)

beta = [ones(size(X, 1), 1), X] \ y;
b = beta(column + 1);

end
