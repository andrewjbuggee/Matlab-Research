%% Natural logarithm that returns NaN, not a complex number or -Inf, where the input is not positive
%
% DESCRIPTION:
%   MATLAB's log() returns a complex number for a negative input and -Inf
%   for zero, and both pass silently into later arithmetic. Every logarithm
%   in this analysis is of a physical quantity that must be positive (a
%   concentration, a liquid water path, an optical depth, etc), so a
%   non-positive value means "no usable measurement" and becomes NaN.
%
% INPUTS:
%   x - numeric array
%
% OUTPUTS:
%   y - log(x) where x > 0 and finite, NaN elsewhere (same size as x)
%
% By Andrew John Buggee, with help from Claude
%%

function y = safe_log(x)

y = nan(size(x));
positive = isfinite(x) & x > 0;
y(positive) = log(x(positive));

end
