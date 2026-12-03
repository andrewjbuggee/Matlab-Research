%% Ordinary least squares with confidence intervals from a block (cluster) bootstrap
%
% DESCRIPTION:
%   Fits the linear model
%
%       y = b0 + b1 x1 + b2 x2 + ... + error
%
%   by ordinary least squares, and estimates the uncertainty of every
%   coefficient with a block bootstrap: whole BLOCKS of rows (here, all the
%   cloud scenes of one day) are drawn at random with replacement, the
%   model is refit to each resampled data set, and the confidence interval
%   is the central range of the refitted coefficients (percentile method;
%   Efron and Tibshirani 1993).
%
%   WHY BLOCKS
%   The textbook standard error of a regression assumes that the errors of
%   different rows are independent. Cloud scenes from the same day are not:
%   they share the same air mass, boundary layer and aerosol, and the
%   hourly CCN value is even repeated across the windows of one hour. With
%   n correlated rows there are fewer than n independent pieces of
%   information, and the textbook interval is too narrow. Resampling whole
%   days keeps the within-day dependence intact in every bootstrap sample,
%   so the spread of the refitted coefficients reflects the number of
%   independent DAYS, not the number of rows (cluster bootstrap, e.g.
%   Cameron et al. 2008; the same idea as the moving-blocks bootstrap for
%   serially correlated series described by Wilks 2011). It still assumes
%   that different days are independent of each other, which multi-day
%   weather regimes violate to some degree, so the intervals remain
%   somewhat optimistic.
%
%   HOW IT IS COMPUTED (implementation detail; my own arrangement)
%   The least-squares coefficients solve (X'X) b = X'y. A bootstrap sample
%   that holds block k a total of m_k times has
%       X'X = sum_k m_k X_k'X_k     and     X'y = sum_k m_k X_k'y_k ,
%   so X_k'X_k and X_k'y_k are computed once per block, and each bootstrap
%   refit is a weighted sum of those and one small linear solve.
%
%   Rows with a NaN or Inf in y or in any column of X are left out.
%
% INPUTS:
%   y     - response (n x 1)
%   X     - predictors (n x p), WITHOUT a column of ones (the intercept is added here)
%   block - block label of every row (n x 1; datetime, numeric, string or categorical)
%
%   Optional name-value pairs:
%   'Names'           string array with the p predictor names (default "x1", "x2", ...)
%   'NBootstrap'      number of bootstrap samples (default 2000)
%   'Seed'            seed of the random number generator (default 1). The
%                     generator is local to this call, so a fit gives the
%                     same answer every time and does not disturb the
%                     global random stream.
%   'Confidence_pct'  confidence level of the interval, percent (default 95)
%   'Rows'            logical (n x 1): only use these rows (default all)
%
% OUTPUTS:
%   fit - struct with the fields
%       names         ["intercept", Names]                      (1 x (p+1))
%       beta          least-squares coefficients                ((p+1) x 1)
%       ci            bootstrap confidence interval [low high]  ((p+1) x 2)
%       se_boot       standard deviation of the bootstrap coefficients
%       beta_boot     the bootstrap coefficients                (NBootstrap x (p+1))
%       r2            coefficient of determination of the fit
%       rmse          root-mean-square residual
%       n             number of rows used
%       n_blocks      number of blocks (days) among them
%       used          logical (n x 1): the rows used
%       residual      y - fitted (n x 1; NaN for unused rows)
%       fitted        fitted values (n x 1; NaN for unused rows)
%       seed, n_bootstrap, confidence_pct   as used
%       ok            false if there were too few rows or blocks to fit
%                     (all numbers are then NaN)
%
% REFERENCES (publication details quoted from memory: check before citing):
%   Efron, B., and R. J. Tibshirani, 1993: An Introduction to the Bootstrap.
%     Chapman and Hall (percentile intervals).
%   Cameron, A. C., J. B. Gelbach, and D. L. Miller, 2008: Bootstrap-based
%     improvements for inference with clustered errors. Rev. Econ. Stat.,
%     90, 414-427, doi:10.1162/rest.90.3.414.
%   Wilks, D. S., 2011: Statistical Methods in the Atmospheric Sciences,
%     3rd ed. Academic Press (bootstrap for serially correlated data).
%
% By Andrew John Buggee, with help from Claude
%%

function fit = fit_linear_model_block_bootstrap(y, X, block, varargin)


% -------------------------------------------------------------------
% ------------------------- Parse the inputs ------------------------
% -------------------------------------------------------------------

y = y(:);
n_all = numel(y);
n_pred = size(X, 2);

p = inputParser;
p.FunctionName = 'fit_linear_model_block_bootstrap';
addParameter(p, 'Names', "x" + (1:n_pred), @(x) isstring(x) || iscellstr(x));
addParameter(p, 'NBootstrap', 2000, @(x) isnumeric(x) && isscalar(x) && x >= 1);
addParameter(p, 'Seed', 1, @(x) isnumeric(x) && isscalar(x) && x >= 0);
addParameter(p, 'Confidence_pct', 95, @(x) isnumeric(x) && isscalar(x) && x > 0 && x < 100);
addParameter(p, 'Rows', true(n_all, 1), @(x) islogical(x));
parse(p, varargin{:});
opt = p.Results;

if size(X, 1) ~= n_all || numel(block) ~= n_all || numel(opt.Rows) ~= n_all
    error([newline, 'fit_linear_model_block_bootstrap: y, X, block and Rows must have the same number of rows', newline]);
end
if numel(opt.Names) ~= n_pred
    error([newline, 'fit_linear_model_block_bootstrap: Names must have one entry per column of X', newline]);
end

n_coef = n_pred + 1;                                   % predictors + intercept
min_blocks = 3;                                        % fewest blocks for a bootstrap to mean anything



% -------------------------------------------------------------------
% ------------------ The output, filled with NaN --------------------
% -------------------------------------------------------------------

fit.names          = ["intercept", reshape(string(opt.Names), 1, [])];
fit.beta           = nan(n_coef, 1);
fit.ci             = nan(n_coef, 2);
fit.se_boot        = nan(n_coef, 1);
fit.beta_boot      = nan(opt.NBootstrap, n_coef);
fit.r2             = NaN;
fit.rmse           = NaN;
fit.n              = 0;
fit.n_blocks       = 0;
fit.used           = false(n_all, 1);
fit.residual       = nan(n_all, 1);
fit.fitted         = nan(n_all, 1);
fit.seed           = opt.Seed;
fit.n_bootstrap    = opt.NBootstrap;
fit.confidence_pct = opt.Confidence_pct;
fit.ok             = false;



% -------------------------------------------------------------------
% ----------------------- The rows that are used --------------------
% -------------------------------------------------------------------

used = opt.Rows(:) & isfinite(y) & all(isfinite(X), 2) & ~ismissing(block(:));

n = nnz(used);
if n < n_coef + 2
    return                                             % too few rows: fit.ok stays false
end

yd = y(used);
Xd = [ones(n, 1), X(used, :)];                         % design matrix (n x n_coef)

block_id = findgroups(block(used));                    % 1 ... n_blocks
n_blocks = max(block_id);
if n_blocks < min_blocks
    return
end



% -------------------------------------------------------------------
% ----------------------- Least-squares fit -------------------------
% -------------------------------------------------------------------

if rank(Xd) < n_coef
    return                                             % predictors are collinear in this subset
end

beta = Xd \ yd;

fitted   = Xd * beta;
residual = yd - fitted;

fit.beta     = beta;
fit.r2       = 1 - sum(residual .^ 2) / sum((yd - mean(yd)) .^ 2);
fit.rmse     = sqrt(mean(residual .^ 2));
fit.n        = n;
fit.n_blocks = n_blocks;
fit.used     = used;
fit.residual(used) = residual;
fit.fitted(used)   = fitted;



% -------------------------------------------------------------------
% ---------- Per-block sums of X'X and X'y (computed once) ----------
% -------------------------------------------------------------------

% XtX_block(:, k) holds the n_coef x n_coef matrix X_k'X_k of block k as a column
XtX_block = zeros(n_coef * n_coef, n_blocks);
Xty_block = zeros(n_coef, n_blocks);

for ii = 1:n_coef

    Xty_block(ii, :) = accumarray(block_id, Xd(:, ii) .* yd, [n_blocks 1])';

    for jj = 1:n_coef
        row = (jj - 1) * n_coef + ii;                  % column-major position of element (ii, jj)
        XtX_block(row, :) = accumarray(block_id, Xd(:, ii) .* Xd(:, jj), [n_blocks 1])';
    end

end



% -------------------------------------------------------------------
% --------------------------- Bootstrap -----------------------------
% -------------------------------------------------------------------

% a generator of its own, so the result is reproducible and the global
% random stream is left alone
stream = RandStream('mt19937ar', 'Seed', opt.Seed);

beta_boot = nan(opt.NBootstrap, n_coef);
min_rcond = 1e-12;                                     % refits with a singular X'X are skipped

for bb = 1:opt.NBootstrap

    % draw n_blocks blocks with replacement; multiplicity(k) = times block k was drawn
    drawn = randi(stream, n_blocks, n_blocks, 1);
    multiplicity = accumarray(drawn, 1, [n_blocks 1]);

    XtX = reshape(XtX_block * multiplicity, n_coef, n_coef);
    Xty = Xty_block * multiplicity;

    if rcond(XtX) > min_rcond
        beta_boot(bb, :) = (XtX \ Xty)';
    end

end

tail_pct = (100 - opt.Confidence_pct) / 2;

fit.beta_boot = beta_boot;
fit.ci        = prctile(beta_boot, [tail_pct, 100 - tail_pct], 1)';     % NaN refits are ignored
fit.se_boot   = std(beta_boot, 0, 1, 'omitnan')';
fit.ok        = true;


end
