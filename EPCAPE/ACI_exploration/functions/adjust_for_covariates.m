%% Remove the fitted effect of the other predictors, to show the response to one predictor alone
%
% DESCRIPTION:
%   The transmittance of a cloud depends far more on its liquid water path
%   and on the height of the sun than on the aerosol, so a plain scatter
%   plot of transmittance against aerosol shows mostly the scatter caused
%   by those other variables. This function uses the fitted regression
%
%       y = b0 + b1 x1 + ... + bp xp + residual
%
%   to move every sample to the SAME reference value of all predictors
%   except the ones to keep, leaving the residual untouched:
%
%       y_adjusted = y - sum over the removed j of  b_j (x_j - x_j,reference)
%
%   y_adjusted is the response each scene would have had at the reference
%   liquid water path and sun angle, if the fitted dependence on those is
%   right. Plotted against a kept predictor it shows the fitted slope AND
%   the real scatter about it. (This is the "partial residual" or
%   "component plus residual" plot of regression diagnostics. I have not
%   attached a reference; the construction follows directly from the model
%   equation.)
%
%   The reference values are the medians of the predictors over the rows
%   used in the fit, unless the caller gives them (x_ref_given), which makes
%   the adjusted values of different fits comparable.
%
% INPUTS:
%   fit  - output of fit_linear_model_block_bootstrap.m
%   y    - response (n x 1), as given to the fit
%   X    - predictors (n x p), as given to the fit (no column of ones)
%   keep - which column(s) of X are kept (the predictor(s) of interest)
%   x_ref_given - (optional, 1 x p) reference value of every predictor, in
%          the units of X. NaN entries (and the whole input, if omitted)
%          are replaced by the median over the rows of the fit.
%
% OUTPUTS:
%   y_adjusted - (n x 1) adjusted response (NaN for rows not used in the fit)
%   line       - the fitted line in the adjusted plot, when ONE predictor is
%                kept (an empty struct otherwise):
%                y = line.intercept + line.slope * x_keep
%                line.slope      = the coefficient of the kept predictor
%                line.intercept  = the fitted response at x_keep = 0 with
%                                  all other predictors at their reference values
%                line.x_center, line.y_center   the median of x_keep and the
%                                  fitted line there (a point to draw
%                                  reference slopes through)
%   x_ref      - (1 x p) the reference values of all predictors
%
% By Andrew John Buggee, with help from Claude
%%

function [y_adjusted, line, x_ref] = adjust_for_covariates(fit, y, X, keep, x_ref_given)

n_pred = size(X, 2);
if isempty(keep) || any(keep < 1) || any(keep > n_pred)
    error([newline, 'adjust_for_covariates: keep must hold column numbers of X (1 to %d)', newline], n_pred);
end

used = fit.used;

% reference value of every predictor: its median over the rows of the fit,
% unless the caller gave one
x_ref = median(X(used, :), 1);
if nargin >= 5 && ~isempty(x_ref_given)
    if numel(x_ref_given) ~= n_pred
        error([newline, 'adjust_for_covariates: x_ref_given must have one value per column of X', newline]);
    end
    given = isfinite(x_ref_given(:)');
    x_ref(given) = x_ref_given(given);
end

% slopes of the predictors (fit.beta(1) is the intercept)
slopes = fit.beta(2:end)';

% the fitted contribution of the REMOVED predictors, relative to the reference
removed = setdiff(1:n_pred, keep);
shift = (X(:, removed) - x_ref(removed)) * slopes(removed)';       % zeros if nothing is removed

y_adjusted = y(:) - shift;
y_adjusted(~used) = NaN;

line = struct();
if isscalar(keep)
    line.slope     = slopes(keep);
    line.intercept = fit.beta(1) + x_ref(removed) * slopes(removed)';
    line.x_center  = x_ref(keep);
    line.y_center  = line.intercept + line.slope * line.x_center;
end

end
