%% Put the slopes of several bootstrap fits into one table, next to the value each is expected to have
%
% DESCRIPTION:
%   Each fit from fit_linear_model_block_bootstrap.m holds coefficients,
%   their bootstrap confidence intervals, the number of samples and days,
%   and R^2. This function lists the coefficients of several fits (the
%   intercepts left out) in one table, one row per coefficient, with a
%   column for the value expected from theory (as text, because some
%   expectations are ranges or signs).
%
% INPUTS:
%   fits     - cell array of fit structs (fields names, beta, ci, n, n_blocks, r2)
%   models   - string array, one name per fit (e.g. "ln r_e MICROBASE")
%   expected - cell array, one per fit: string array with one entry per
%              coefficient of that fit, intercept excluded ("" = no expectation)
%
% OUTPUTS:
%   T - table with the columns model, term, slope, ci_low, ci_high,
%       expected, ci_excludes_0, n, days, r2
%
% By Andrew John Buggee, with help from Claude
%%

function T = fits_to_table(fits, models, expected)

T = table();

for ff = 1:numel(fits)

    fit = fits{ff};
    terms = string(fit.names(:));
    keep = terms ~= "intercept";                 % the intercept carries no physics here
    terms = terms(keep);
    beta = fit.beta(:);
    beta = beta(keep);
    ci = fit.ci(keep, :);

    exp_text = string(expected{ff}(:));
    if numel(exp_text) ~= numel(terms)
        error([newline, 'fits_to_table: fit %d has %d coefficients but %d expectations', newline], ...
              ff, numel(terms), numel(exp_text));
    end

    n_terms = numel(terms);
    rows = table();
    rows.model         = repmat(models(ff), n_terms, 1);
    rows.term          = terms;
    rows.slope         = round(beta, 3);
    rows.ci_low        = round(ci(:, 1), 3);
    rows.ci_high       = round(ci(:, 2), 3);
    rows.expected      = exp_text;
    rows.ci_excludes_0 = ci(:, 1) > 0 | ci(:, 2) < 0;
    rows.n             = repmat(fit.n, n_terms, 1);
    rows.days          = repmat(fit.n_blocks, n_terms, 1);
    rows.r2            = repmat(round(fit.r2, 3), n_terms, 1);

    T = [T; rows]; %#ok<AGROW>

end

end
