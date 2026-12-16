%% Partial correlation and two P values for one coefficient of a linear model
%
% DESCRIPTION:
%   For one predictor of a fit from fit_linear_model_block_bootstrap.m (here
%   the aerosol), this function returns
%
%   (1) THE PARTIAL CORRELATION r_p
%       The correlation between the response and the predictor after the
%       fitted effect of all the OTHER predictors (here ln LWP and mu0) has
%       been taken out of both:
%
%           e_y = residual of y         regressed on the other predictors
%           e_x = residual of predictor regressed on the other predictors
%           r_p = corr(e_y, e_x)
%
%       Its square is the share of the variance left over by the other
%       predictors that this predictor explains,
%
%           r_p^2 = (R2_full - R2_others) / (1 - R2_others)
%
%       With no other predictors r_p is the ordinary correlation r. It is NOT
%       the square root of the R2 of the whole model: that is the correlation
%       between the observed and the fitted y, which counts every predictor.
%
%   (2) P IF EVERY ROW (SCENE) WERE INDEPENDENT
%       The textbook two-tailed t test of "the coefficient is zero", with
%       n - k degrees of freedom (k = number of coefficients, intercept
%       included). Testing r_p gives the same t:
%
%           t = b / SE_ols = r_p * sqrt( (n - k) / (1 - r_p^2) )
%
%   (3) P GROUPED BY BLOCK (DAY)
%       The same coefficient and the same two-tailed test, but with a standard
%       error that lets the errors of one block be related to each other in any
%       way ("cluster-robust"), and with G - 1 degrees of freedom (G = number
%       of blocks). Only different blocks are assumed independent:
%
%           V = c (X'X)^-1 [ sum over blocks g of (X_g' e_g)(X_g' e_g)' ] (X'X)^-1
%           c = G/(G-1) * (n-1)/(n-k)
%
%       Cloud scenes of one day share the same air mass, so this is the P value
%       to use. It agrees in spirit with the day-block bootstrap interval, but
%       it is a separate calculation.
%
%   A small P value says that the coefficient is unlikely to be zero by chance.
%   It does not say that the aerosol causes the change: a third variable that
%   goes with the aerosol (weather, decoupling) gives a small P value too.
%
%   SOURCES: (1) and (2) are standard textbook results for linear regression;
%   I have not attached a page reference. (3) is the usual cluster-robust
%   estimator with its usual small-sample factor, as reviewed by Cameron and
%   Miller (2015) (from memory: check before citing).
%
%   CHECK (15 Dec 2026): for the 30-min scenes this function gives the same r_p,
%   t and P values as Python statsmodels (OLS, and OLS with
%   cov_type='cluster', use_t=True).
%
% INPUTS:
%   fit   - output of fit_linear_model_block_bootstrap.m
%   y     - response (n_all x 1), as given to that fit
%   X     - predictors (n_all x p), as given to that fit (no column of ones)
%   block - block label of every row (n_all x 1), as given to that fit
%   name  - name of the predictor to test (as given in 'Names')
%
% OUTPUTS:
%   s - struct with the fields (all NaN if the fit failed)
%       estimate     the coefficient (same as in fit.beta)
%       partial_r    partial correlation r_p
%       se_rows      standard error if every row is independent
%       t_rows       t value,  p_rows   two-tailed P value,  df_rows   n - k
%       se_blocks    standard error grouped by block
%       t_blocks     t value,  p_blocks two-tailed P value,  df_blocks G - 1
%       n, n_blocks  number of rows and of blocks used
%
% DEPENDENCIES: tcdf (Statistics and Machine Learning Toolbox)
%
% REFERENCES (publication details quoted from memory: check before citing):
%   Cameron, A. C., and D. L. Miller, 2015: A practitioner's guide to
%     cluster-robust inference. J. Human Resources, 50, 317-372.
%
% By Andrew John Buggee, with help from Claude
%%

function s = slope_significance(fit, y, X, block, name)


% -------------------------------------------------------------------
% ------------------------- Check the inputs ------------------------
% -------------------------------------------------------------------

column = find(fit.names == string(name));              % position in [intercept, predictors]
if ~isscalar(column) || column == 1
    error([newline, 'slope_significance: the fit has no single predictor named "%s". Names: %s', newline], ...
        string(name), strjoin(fit.names, ', '));
end
if size(X, 1) ~= numel(y) || numel(block) ~= numel(y) || numel(fit.used) ~= numel(y)
    error([newline, 'slope_significance: y, X and block must have the same rows as the fit', newline]);
end

s = struct('estimate', NaN, 'partial_r', NaN, ...
           'se_rows',   NaN, 't_rows',   NaN, 'p_rows',   NaN, 'df_rows',   NaN, ...
           'se_blocks', NaN, 't_blocks', NaN, 'p_blocks', NaN, 'df_blocks', NaN, ...
           'n', fit.n, 'n_blocks', fit.n_blocks);

if ~fit.ok
    return                                             % too few rows to fit: everything stays NaN
end



% -------------------------------------------------------------------
% ---------------------- The rows that were fitted ------------------
% -------------------------------------------------------------------

y  = y(:);
yd = y(fit.used);                                      % (n x 1)
Xd = [ones(fit.n, 1), X(fit.used, :)];                 % design matrix (n x k), same columns as fit.names
[n, k] = size(Xd);

% the fit must belong to this y and X, otherwise the test would be of something else
residual = yd - Xd * fit.beta;
if max(abs(residual - fit.residual(fit.used))) > 1e-8 * max(1, max(abs(yd)))
    error([newline, 'slope_significance: y and X are not the ones this fit was made with', newline]);
end

s.estimate = fit.beta(column);



% -------------------------------------------------------------------
% ------------------------ Partial correlation ----------------------
% -------------------------------------------------------------------

others = Xd(:, setdiff(1:k, column));                  % the intercept and the other predictors
x      = Xd(:, column);

e_y = yd - others * (others \ yd);                     % what the others leave of the response
e_x = x  - others * (others \ x);                      % what the others leave of this predictor

% both residuals have zero mean (the intercept is among the others), so this is their correlation
s.partial_r = (e_x' * e_y) / sqrt((e_x' * e_x) * (e_y' * e_y));



% -------------------------------------------------------------------
% --------------- Two-tailed t test, every row independent ----------
% -------------------------------------------------------------------

XtX_inv = inv(Xd' * Xd);                               % (k x k); needed itself, for the standard errors

s.df_rows = n - k;
s.se_rows = sqrt((residual' * residual) / s.df_rows * XtX_inv(column, column));
s.t_rows  = s.estimate / s.se_rows;
s.p_rows  = 2 * tcdf(-abs(s.t_rows), s.df_rows);       % lower tail: exact for very small P



% -------------------------------------------------------------------
% ------------- Two-tailed t test, only blocks independent ----------
% -------------------------------------------------------------------

block_id = findgroups(block(fit.used));                % 1 ... G
G = max(block_id);

% X_g' e_g of every block: one row per block, one column per coefficient
score = zeros(G, k);
for jj = 1:k
    score(:, jj) = accumarray(block_id, Xd(:, jj) .* residual, [G 1]);
end

small_sample = G / (G - 1) * (n - 1) / (n - k);
V = small_sample * XtX_inv * (score' * score) * XtX_inv;      % covariance of the coefficients

s.df_blocks = G - 1;
s.se_blocks = sqrt(V(column, column));
s.t_blocks  = s.estimate / s.se_blocks;
s.p_blocks  = 2 * tcdf(-abs(s.t_blocks), s.df_blocks);


end
