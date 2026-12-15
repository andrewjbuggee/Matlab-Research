%% How much of the variance of ln(tau*) does the adiabaticity explain?
%
% DESCRIPTION:
%   Fits three models to EXACTLY THE SAME scenes and compares the fraction of
%   the variance of the observed ln(tau*) that each one explains:
%
%     without   ln tau* = b0 + b_LWP ln LWP + b_a ln(aerosol) + b_mu mu0
%     fixed     the same, plus the term -(1/6) ln f_ad with its THEORETICAL
%               coefficient (no extra parameter)
%     free      the same, plus b_f ln f_ad with a FITTED coefficient
%
%   The coefficient -1/6 is Eq. 14 of Kim et al. (2008), written at a fixed LWP
%   (the change of variables is mine; see ln_tau_star_response.m). f_ad is
%   2 LWP / (c_w H^2) with one c_w for all scenes, so ln f_ad differs from
%   ln(f_ad c_w) only by a constant that the intercept takes up.
%
%   WHY ALL R^2 HAVE THE SAME DENOMINATOR. Moving the fixed term to the left
%   side changes the response, and with it the total variance, so the R^2 that
%   the fit itself reports cannot be compared with the R^2 without the term.
%   Here every R^2 is 1 - SSE / SST with the SST of the OBSERVED ln tau*.
%
%   WHY A CROSS-VALIDATED R^2. A free coefficient can only raise the ordinary
%   R^2, useful or not. The cross-validated R^2 predicts each day from a fit to
%   all the other days, so it rises only if the term helps on days the fit has
%   not seen. Whole days are left out because scenes of one day are not
%   independent.
%
%   THE GAIN TO EXPECT. If the theory held exactly and H had no error, adding
%   the term would raise R^2 by the part of its variance that ln LWP,
%   ln(aerosol) and mu0 do not already explain:
%       gain_theory = sum( (M t)^2 ) / SST ,   t = -(1/6) ln f_ad ,
%   where M t is the residual of t after regression on the other predictors
%   (my derivation; it assumes that t is uncorrelated with the remaining
%   error). An error in H inflates it, so it is closer to an upper limit.
%
%   The intervals are percentile intervals of a bootstrap that resamples whole
%   days, as in fit_linear_model_block_bootstrap.m.
%
% INPUTS:
%   ln_tau_star - observed response, ln(1/T_SW - 1)            (n x 1)
%   lwp_gm2     - liquid water path (g m-2)                    (n x 1)
%   aerosol_cm3 - aerosol number or CCN (cm-3)                 (n x 1)
%   mu0         - cosine of the solar zenith angle             (n x 1)
%   depth_m     - cloud depth H (m)                            (n x 1)
%   cw_gm4      - adiabatic condensation rate, one value (g m-4)
%   day         - day of every scene (the bootstrap block)     (n x 1)
%   rows        - logical, the scenes to consider              (n x 1)
%   S           - settings: fadRange, nBootstrap, rngSeed, confidence_pct
%
% OUTPUTS:
%   V - struct with n, n_days, median_fad, sd_ln_fad; r2_without, r2_fixed,
%       r2_free; cv_without, cv_fixed, cv_free; gain_fixed and its interval
%       gain_fixed_ci; gain_theory; b_f (the fitted coefficient on ln f_ad) and
%       b_f_ci; b_a (1 x 3, the aerosol coefficient of the three models).
%       All NaN if fewer than 20 scenes or 10 days are left (my choice).
%
% By Andrew John Buggee, with help from Claude
%%

function V = adiabaticity_variance_test(ln_tau_star, lwp_gm2, aerosol_cm3, mu0, depth_m, cw_gm4, day, rows, S)

min_scenes = 20;
min_days   = 10;

f_ad = 2 * lwp_gm2 ./ (cw_gm4 * depth_m .^ 2);                       % Wood (2005), Sec. 3b
use = rows & isfinite(ln_tau_star) & lwp_gm2 > 0 & aerosol_cm3 > 0 & isfinite(mu0) & ...
      f_ad >= S.fadRange(1) & f_ad <= S.fadRange(2);

V = struct('n', nnz(use), 'n_days', numel(unique(day(use))), 'median_fad', median(f_ad(use)), ...
           'sd_ln_fad', std(log(f_ad(use))), 'r2_without', NaN, 'r2_fixed', NaN, 'r2_free', NaN, ...
           'cv_without', NaN, 'cv_fixed', NaN, 'cv_free', NaN, 'gain_fixed', NaN, 'gain_fixed_ci', [NaN NaN], ...
           'gain_theory', NaN, 'b_f', NaN, 'b_f_ci', [NaN NaN], 'b_a', nan(1, 3));
if V.n < min_scenes || V.n_days < min_days
    return
end

y  = ln_tau_star(use);                                               % (n x 1)
X  = [ones(V.n, 1), log(lwp_gm2(use)), log(aerosol_cm3(use)), mu0(use)];   % (n x 4), without the term
lf = log(f_ad(use));
t  = -(1/6) * lf;                                                    % the theoretical term
Xf = [X, lf];                                                        % (n x 5), with the free term
k  = findgroups(day(use));                                           % 1 ... n_days

residual = @(yy, XX) yy - XX * (XX \ yy);
sst = sum((y - mean(y)) .^ 2);


% ----- the three fits to the same scenes -----
V.r2_without  = 1 - sum(residual(y, X) .^ 2) / sst;
V.r2_fixed    = 1 - sum(residual(y - t, X) .^ 2) / sst;              % the error of predicting y is the same as of y - t
V.r2_free     = 1 - sum(residual(y, Xf) .^ 2) / sst;
V.gain_fixed  = V.r2_fixed - V.r2_without;
V.gain_theory = sum(residual(t, X) .^ 2) / sst;

b_without = X \ y;   b_fixed = X \ (y - t);   b_free = Xf \ y;
V.b_a = [b_without(3), b_fixed(3), b_free(3)];
V.b_f = b_free(5);


% ----- every day predicted from all the other days -----
sse = zeros(1, 3);
for dd = 1:V.n_days
    out = k == dd;
    sse(1) = sse(1) + sum((y(out) - X(out, :)  * (X(~out, :)  \ y(~out))) .^ 2);
    sse(2) = sse(2) + sum((y(out) - t(out) - X(out, :) * (X(~out, :) \ (y(~out) - t(~out)))) .^ 2);
    sse(3) = sse(3) + sum((y(out) - Xf(out, :) * (Xf(~out, :) \ y(~out))) .^ 2);
end
V.cv_without = 1 - sse(1) / sst;
V.cv_fixed   = 1 - sse(2) / sst;
V.cv_free    = 1 - sse(3) / sst;


% ----- day-block bootstrap of the gain and of the fitted coefficient -----
stream = RandStream('mt19937ar', 'Seed', S.rngSeed);                 % local stream, the seed of ver2
rows_of_day = arrayfun(@(dd) find(k == dd), 1:V.n_days, 'UniformOutput', false);
boot = nan(S.nBootstrap, 2);                                         % [gain of the fixed term, b_f]
for bb = 1:S.nBootstrap
    r = vertcat(rows_of_day{randi(stream, V.n_days, V.n_days, 1)});
    sst_b = sum((y(r) - mean(y(r))) .^ 2);
    boot(bb, 1) = (sum(residual(y(r), X(r, :)) .^ 2) - sum(residual(y(r) - t(r), X(r, :)) .^ 2)) / sst_b;
    b = Xf(r, :) \ y(r);
    boot(bb, 2) = b(5);
end
tail_pct = (100 - S.confidence_pct) / 2;
V.gain_fixed_ci = prctile(boot(:, 1), [tail_pct, 100 - tail_pct]);
V.b_f_ci        = prctile(boot(:, 2), [tail_pct, 100 - tail_pct]);

end
