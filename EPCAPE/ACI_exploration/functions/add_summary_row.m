%% Add one fitted coefficient to the table behind the summary (forest) plot
%
% DESCRIPTION:
%   Appends one row to the table that plot_response_summary.m draws: the
%   coefficient called name of the fitted model fit, its confidence
%   interval, and the number of scenes and days behind the fit.
%
% INPUTS:
%   rows    - the table so far (use table() to start)
%   section - heading the row belongs under (string)
%   label   - row label (string)
%   fit     - output of fit_linear_model_block_bootstrap.m
%   name    - name of the predictor whose coefficient is reported
%
% OUTPUTS:
%   rows - the table with the new row:
%          section, label, estimate, ci_low, ci_high, n, n_days
%
% By Andrew John Buggee, with help from Claude
%%

function rows = add_summary_row(rows, section, label, fit, name)

[estimate, ci] = fit_coefficient(fit, name);

new_row = table(string(section), string(label), estimate, ci(1), ci(2), fit.n, fit.n_blocks, ...
    'VariableNames', {'section', 'label', 'estimate', 'ci_low', 'ci_high', 'n', 'n_days'});

rows = [rows; new_row];

end
