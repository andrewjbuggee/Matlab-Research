%% Mean of a sample with a confidence interval from a block (cluster) bootstrap
%
% DESCRIPTION:
%   The mean of x, with a confidence interval that allows for the samples
%   of one block (one day) not being independent. It is the intercept-only
%   case of fit_linear_model_block_bootstrap.m (a regression with no
%   predictors fits the mean), so the resampling is described there.
%
% INPUTS:
%   x     - numeric vector (NaN = missing)
%   block - block label of every sample (e.g. the local day)
%   Optional name-value pairs are passed on: 'NBootstrap', 'Seed',
%   'Confidence_pct', 'Rows'.
%
% OUTPUTS:
%   m  - the mean of the finite samples (NaN if too few samples or blocks)
%   ci - [low high] bootstrap confidence interval
%   n  - number of samples used
%
% By Andrew John Buggee, with help from Claude
%%

function [m, ci, n] = mean_block_bootstrap(x, block, varargin)

x = x(:);

no_predictors = zeros(numel(x), 0);               % a model with only an intercept
fit = fit_linear_model_block_bootstrap(x, no_predictors, block, varargin{:});

m  = fit.beta(1);
ci = fit.ci(1, :);
n  = fit.n;

end
