%% The droplet-number signal that an error of the liquid water path creates on its own
%
% DESCRIPTION:
%   NDROP computes the droplet number from the cloud optical depth tau and
%   the microwave liquid water path, N_d ~ tau^3 LWP^(-5/2), and the MFRSR
%   effective radius is proportional to LWP / tau (Part 1 of
%   aci_exploration_sw_transmittance_ver2). If the measured liquid water path
%   is too large by chance, then N_d comes out too small and r_e too large.
%   In thin cloud the longwave follows the TRUE liquid water path. So at a
%   fixed MEASURED liquid water path, scenes with a large derived N_d are
%   scenes with more true water, and they send down more longwave. That
%   looks like an effect of droplet number and is none.
%
%   This function measures the size of the artifact with synthetic scenes
%   (a Monte Carlo experiment of my own):
%     1. draw a true liquid water path and a droplet number, independent of
%        each other and both log-normal;
%     2. let the longwave depend on the true liquid water path ONLY,
%        F = black_effect x (1 - exp(-a0 LWP));
%     3. add a normal error to the liquid water path, and compute N_d and
%        r_e from it as the retrievals do;
%     4. fit F on ln LWP, (ln LWP)^2 and ln N_d (or ln r_e) for the scenes
%        whose measured liquid water path lies in lwp_range.
%   Because F does not depend on the droplets, any slope is an artifact.
%
% INPUTS:
%   lwp_error_gm2    - standard deviations of the LWP error to try (g m-2), vector
%   lwp_range_gm2    - [low high] measured LWP of the scenes in the fit (g m-2)
%   black_effect_Wm2 - longwave effect of a black cloud (W m-2)
%   a0_m2g           - flux absorption coefficient of the emissivity curve (m2 g-1)
%   seed             - seed of the random number generator
%
% OUTPUTS:
%   T - table: lwp_error_gm2, slope_lnNd_Wm2, slope_lnRe_Wm2 (W m-2 per unit
%       ln N_d and per unit ln r_e)
%
% By Andrew John Buggee, with help from Claude
%%

function T = shared_lwp_error_slopes(lwp_error_gm2, lwp_range_gm2, black_effect_Wm2, a0_m2g, seed)

n = 200000;                                            % synthetic scenes
median_lwp_gm2 = 60;   sd_ln_lwp = 1.0;                % spread of the true LWP, close to that of the scenes
median_nd_cm3  = 200;  sd_ln_nd  = 0.6;                % spread of the droplet number, close to that of the FM-120

stream = RandStream('mt19937ar', 'Seed', seed);
lwp_true_gm2 = exp(log(median_lwp_gm2) + sd_ln_lwp * randn(stream, n, 1));
ln_nd_true   = log(median_nd_cm3) + sd_ln_nd * randn(stream, n, 1);
noise        = randn(stream, n, 1);                    % the same draws for every error size

lw_Wm2 = black_effect_Wm2 * (1 - exp(-a0_m2g * lwp_true_gm2));       % depends on the true LWP only

lwp_error_gm2 = lwp_error_gm2(:);
slope_lnNd_Wm2 = nan(numel(lwp_error_gm2), 1);
slope_lnRe_Wm2 = nan(numel(lwp_error_gm2), 1);

for ee = 1:numel(lwp_error_gm2)

    lwp_measured_gm2 = lwp_true_gm2 + lwp_error_gm2(ee) * noise;
    used = lwp_measured_gm2 > lwp_range_gm2(1) & lwp_measured_gm2 <= lwp_range_gm2(2);

    ln_lwp = log(lwp_measured_gm2(used));

    % the optical depth follows the TRUE cloud, the retrievals use the MEASURED liquid water path
    ln_tau = ln_nd_true(used) / 3 + 5/6 * log(lwp_true_gm2(used));   % tau ~ N_d^(1/3) LWP^(5/6)
    ln_nd  = 3 * ln_tau - 5/2 * ln_lwp;                              % N_d ~ tau^3 LWP^(-5/2)
    ln_re  = ln_lwp - ln_tau;                                        % r_e ~ LWP / tau

    covariates = [ones(nnz(used), 1), ln_lwp, ln_lwp .^ 2];
    beta_nd = [covariates, ln_nd] \ lw_Wm2(used);
    beta_re = [covariates, ln_re] \ lw_Wm2(used);
    slope_lnNd_Wm2(ee) = beta_nd(end);
    slope_lnRe_Wm2(ee) = beta_re(end);

end

T = table(lwp_error_gm2, slope_lnNd_Wm2, slope_lnRe_Wm2);

end
