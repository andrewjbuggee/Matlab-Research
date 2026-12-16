%% An estimate and its confidence interval as text, for tables
%
% DESCRIPTION:
%   Writes "+0.13 [-1.52, +1.75]". One text column instead of three number
%   columns keeps the tables of a live script narrower than the page.
%
% INPUTS:
%   estimate - the estimates (any size)
%   ci_low   - lower limits of the intervals (same size)
%   ci_high  - upper limits of the intervals (same size)
%   decimals - digits after the decimal point
%
% OUTPUTS:
%   txt - string array, same size as estimate
%
% EXAMPLE:
%   estimate_text(0.134, -1.52, 1.753, 2)      % "+0.13 [-1.52, +1.75]"
%
% By Andrew John Buggee, with help from Claude
%%

function txt = estimate_text(estimate, ci_low, ci_high, decimals)

pattern = sprintf('%%+.%df [%%+.%df, %%+.%df]', decimals, decimals, decimals);

txt = strings(size(estimate));
for ii = 1:numel(estimate)
    txt(ii) = sprintf(pattern, estimate(ii), ci_low(ii), ci_high(ii));
end

end
