%% Aerosol slope with the liquid water path held fixed by binning (McComiskey et al. 2009), with a day-block bootstrap
%
% DESCRIPTION:
%   McComiskey et al. (2009, Sec. 4.1.1) hold the liquid water path fixed
%   by sorting the samples into LWP bins whose bounds grow by 10 %,
%
%       LWP_{i+1} = 1.10 LWP_i ,
%
%   computing ACI_tau = d ln tau / d ln a (their Eq. 1a) as the regression
%   slope within each bin, and averaging the slopes over the bins ("the
%   average values over all LWP bins", their Table 2). This function does
%   the same for any response y and aerosol measure:
%
%     1. bins of LWP with edges lwpMin * BinRatio.^(0:K);
%     2. in every bin with at least MinPerBin samples, an ordinary
%        least-squares fit of y on [1, ln(aerosol), covariates];
%     3. the estimate is the unweighted mean of the bin slopes.
%
%   COVARIATES. McComiskey et al. regress ln tau on ln a alone, because
%   their optical depth is retrieved and already accounts for the sun
%   angle. The transmittance optical depth ln tau* = ln(1/T - 1) of this
%   analysis depends strongly on the sun angle, so mu0 (and, in the
%   depth model, ln H) is passed as a covariate and fitted within each
%   bin (my choice; without it the bin slopes would also carry any
%   aerosol-sun angle correlation).
%
%   UNCERTAINTY. Whole days are resampled with replacement (day-block
%   bootstrap, as in fit_linear_model_block_bootstrap.m). In each
%   bootstrap sample every bin is refitted with the samples weighted by
%   how often their day was drawn, bins that end up with fewer than
%   MinPerBin samples are dropped, and the bin slopes are averaged again.
%   The interval is the percentile interval of those averages. The random
%   generator is seeded with Seed.
%
% INPUTS:
%   y           - response (n x 1), e.g. ln tau*
%   x_aerosol   - ln(aerosol) (n x 1)
%   covariates  - other predictors fitted within each bin (n x p, may be empty)
%   lwp_gm2     - liquid water path (n x 1, g m-2), the binning variable
%   block       - block label of every sample (local day)
%
%   Optional name-value pairs:
%     'BinRatio'        ratio of successive bin edges (default 1.10, McComiskey et al. 2009)
%     'LwpRange'        [low high] range of the bins (g m-2; default: range of the data)
%     'MinPerBin'       fewest samples for a bin slope (default 15; my choice)
%     'NBootstrap'      bootstrap samples (default 2000)
%     'Seed'            seed of the random generator (default 1)
%     'Confidence_pct'  confidence level (default 95)
%
% OUTPUTS:
%   B - struct with fields
%       slope        mean of the bin slopes
%       ci           [low high] bootstrap percentile interval
%       se           bootstrap standard error
%       n            samples in the bins that were used
%       n_blocks     days among them
%       n_bins       bins used
%       bins         table: lwp_low_gm2, lwp_high_gm2, n, slope (all bins)
%       seed         the seed used
%
% By Andrew John Buggee, with help from Claude
%%

function B = fit_lwp_binned_slope(y, x_aerosol, covariates, lwp_gm2, block, varargin)

p = inputParser;
addParameter(p, 'BinRatio', 1.10);
addParameter(p, 'LwpRange', []);
addParameter(p, 'MinPerBin', 15);
addParameter(p, 'NBootstrap', 2000);
addParameter(p, 'Seed', 1);
addParameter(p, 'Confidence_pct', 95);
parse(p, varargin{:});
opt = p.Results;

y = y(:);  x_aerosol = x_aerosol(:);  lwp_gm2 = lwp_gm2(:);  block = block(:);
if isempty(covariates)
    covariates = zeros(numel(y), 0);
end

% rows with every value
ok = isfinite(y) & isfinite(x_aerosol) & all(isfinite(covariates), 2) & isfinite(lwp_gm2) & lwp_gm2 > 0;
y = y(ok);  x_aerosol = x_aerosol(ok);  covariates = covariates(ok, :);  lwp_gm2 = lwp_gm2(ok);  block = block(ok);

% ----- the LWP bins: edges grow by BinRatio -----
if isempty(opt.LwpRange)
    opt.LwpRange = [min(lwp_gm2), max(lwp_gm2)];
end
n_edges = ceil(log(opt.LwpRange(2) / opt.LwpRange(1)) / log(opt.BinRatio)) + 1;
edges = opt.LwpRange(1) * opt.BinRatio .^ (0:n_edges - 1);
edges(end) = max(edges(end), opt.LwpRange(2) * (1 + eps));
bin = discretize(lwp_gm2, edges);                    % NaN outside the range
n_bins_all = numel(edges) - 1;

X = [ones(numel(y), 1), x_aerosol, covariates];      % the aerosol slope is column 2


% ----- the estimate: unweighted mean of the bin slopes -----
weights = ones(numel(y), 1);
[slopes, counts] = bin_slopes(X, y, bin, weights, n_bins_all, opt.MinPerBin);
used = isfinite(slopes);

B = struct();
B.slope    = mean(slopes(used));
B.n_bins   = nnz(used);
in_used    = ismember(bin, find(used));
B.n        = nnz(in_used);
B.n_blocks = numel(unique(block(in_used)));
B.bins     = table(edges(1:end - 1)', edges(2:end)', counts, slopes, ...
                   'VariableNames', {'lwp_low_gm2', 'lwp_high_gm2', 'n', 'slope'});
B.seed     = opt.Seed;


% ----- day-block bootstrap -----
[blocks, ~, block_id] = unique(block);
n_blocks = numel(blocks);
rng(opt.Seed, 'twister');
boot = nan(opt.NBootstrap, 1);
for bb = 1:opt.NBootstrap
    draw = randi(n_blocks, n_blocks, 1);                         % days drawn with replacement
    times_drawn = accumarray(draw, 1, [n_blocks 1]);            % how often each day was drawn
    w = times_drawn(block_id);                                   % weight of every sample
    s = bin_slopes(X, y, bin, w, n_bins_all, opt.MinPerBin);
    boot(bb) = mean(s(isfinite(s)));
end
alpha = (100 - opt.Confidence_pct) / 2;
B.ci = prctile(boot, [alpha, 100 - alpha]);
B.se = std(boot, 'omitnan');

end



% ===================================================================
% ========================= Local functions =========================
% ===================================================================

function [slopes, counts] = bin_slopes(X, y, bin, w, n_bins, min_per_bin)
% weighted least squares in every bin; NaN where the bin has too few samples
% (counting a sample as often as its day was drawn) or the fit is singular

slopes = nan(n_bins, 1);
counts = zeros(n_bins, 1);
for kk = 1:n_bins
    rows = bin == kk & w > 0;
    counts(kk) = sum(w(rows));
    if counts(kk) < min_per_bin
        continue
    end
    sw = sqrt(w(rows));
    Xk = X(rows, :) .* sw;
    if rank(Xk) < size(Xk, 2)
        continue
    end
    b = Xk \ (y(rows) .* sw);
    slopes(kk) = b(2);
end

end
