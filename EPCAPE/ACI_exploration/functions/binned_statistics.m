%% Median and interquartile range of y in bins of x
%
% DESCRIPTION:
%   For each bin of x, returns the median of y and its 25th and 75th
%   percentiles, the median of x (where to plot the bin) and the number of
%   samples. Medians are used rather than means so that a few extreme
%   scenes do not set the value of a bin. A bin with fewer than min_count
%   samples returns NaN.
%
% INPUTS:
%   x, y      - numeric vectors of the same length (NaN = missing)
%   edges     - bin boundaries in the units of x (increasing; bin k is
%               edges(k) <= x < edges(k + 1), the last bin includes its
%               right edge)
%   min_count - (optional) fewest samples for a bin to be reported (default 5)
%
% OUTPUTS:
%   B - table with one row per bin:
%       x_median, y_median, y_p25, y_p75, n
%
% By Andrew John Buggee, with help from Claude
%%

function B = binned_statistics(x, y, edges, min_count)

if nargin < 4 || isempty(min_count)
    min_count = 5;
end

x = x(:);
y = y(:);
n_bins = numel(edges) - 1;

x_median = nan(n_bins, 1);
y_median = nan(n_bins, 1);
y_p25    = nan(n_bins, 1);
y_p75    = nan(n_bins, 1);
n        = zeros(n_bins, 1);

bin = discretize(x, edges);                       % NaN outside the edges or where x is NaN
ok  = isfinite(bin) & isfinite(y);

for kk = 1:n_bins

    in_bin = ok & bin == kk;
    n(kk) = nnz(in_bin);

    if n(kk) >= min_count
        x_median(kk) = median(x(in_bin));
        y_median(kk) = median(y(in_bin));
        y_p25(kk)    = prctile(y(in_bin), 25);
        y_p75(kk)    = prctile(y(in_bin), 75);
    end

end

B = table(x_median, y_median, y_p25, y_p75, n);

end
