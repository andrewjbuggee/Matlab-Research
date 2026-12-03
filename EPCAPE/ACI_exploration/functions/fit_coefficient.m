%% Look up one coefficient of a fitted model by the name of its predictor
%
% DESCRIPTION:
%   Returns the estimate and the confidence interval of the coefficient
%   called name in a fit from fit_linear_model_block_bootstrap.m. Looking a
%   coefficient up by name, instead of by its position in the list, keeps
%   the calling code readable and safe against a reordering of predictors.
%
% INPUTS:
%   fit  - output of fit_linear_model_block_bootstrap.m
%   name - name of the predictor (as given in 'Names'), or "intercept"
%
% OUTPUTS:
%   estimate - the fitted coefficient (NaN if the fit failed)
%   ci       - [low high] bootstrap confidence interval
%   se       - bootstrap standard error
%
% By Andrew John Buggee, with help from Claude
%%

function [estimate, ci, se] = fit_coefficient(fit, name)

index = find(fit.names == string(name));

if numel(index) ~= 1
    error([newline, 'fit_coefficient: the fit has no single coefficient named "%s". Names: %s', newline], ...
        string(name), strjoin(fit.names, ', '));
end

estimate = fit.beta(index);
ci       = fit.ci(index, :);
se       = fit.se_boot(index);

end
