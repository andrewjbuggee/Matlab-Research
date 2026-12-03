%% The droplet number that the radiative transfer model needs to reproduce a measured SW transmittance
%
% DESCRIPTION:
%   For one cloud scene the SW transmittance, the liquid water path and the
%   sun angle are measured. In the radiative transfer model, at that liquid
%   water path and sun angle, the transmittance falls steadily as the
%   droplet number rises. So there is exactly one droplet number at which
%   the model returns the measured transmittance. I call it the RADIATIVE
%   DROPLET NUMBER (my name). It is the droplet number of an adiabatic,
%   horizontally uniform cloud that would transmit what was measured.
%
%   WHAT IT IS AND IS NOT
%   * It is NOT an independent measurement of the droplets: it is the
%     transmittance and the liquid water path, re-expressed. Any error in
%     either, and any way in which the real cloud differs from the model
%     cloud (patchy, less adiabatic, drizzle, aerosol absorption), ends up
%     in it. Because tau* goes roughly as N_d^0.4 LWP^0.8, a 10 % error in
%     LWP shifts it by about 20 %.
%   * The idea is the same as ARM's NDROP product, which derives a droplet
%     number from the MFRSR optical depth and the liquid water path with an
%     adiabatic model. Here the optical information is the broadband
%     pyranometer instead of the MFRSR.
%
%   HOW IT IS COMPUTED (my arrangement)
%   For each scene the model's ln(tau*) is evaluated on a fine grid of
%   ln(N_d) at the scene's LWP and mu0, and the measured ln(tau*) is located
%   on that curve by linear interpolation. Beyond the ends of the calculated
%   droplet numbers the curve is continued as a straight line in ln(tau*)
%   against ln(N_d) with the slope of its last segment, for at most
%   maxExtrapolation (a factor in N_d); those scenes are flagged. Scenes
%   that fall further out, or outside the grid in LWP or mu0, get NaN.
%
% INPUTS:
%   rt               - struct from transmittance_grid_interpolant.m
%   T_sw             - measured SW transmittance (n x 1)
%   lwp_gm2          - measured liquid water path (n x 1), g m-2
%   mu0              - cosine of the solar zenith angle (n x 1)
%   maxExtrapolation - largest factor beyond the calculated range of N_d (e.g. 4)
%
% OUTPUTS:
%   nd_cm3       - radiative droplet number (n x 1), cm-3; NaN where not defined
%   extrapolated - logical (n x 1): the value lies beyond the calculated range of N_d
%
% By Andrew John Buggee, with help from Claude
%%

function [nd_cm3, extrapolated] = radiative_droplet_number(rt, T_sw, lwp_gm2, mu0, maxExtrapolation)

n_scenes = numel(T_sw);
n_fine   = 300;

ln_nd_low  = log(rt.nd_cm3(1));
ln_nd_high = log(rt.nd_cm3(end));
ln_nd_fine = linspace(ln_nd_low, ln_nd_high, n_fine);                  % 1 x n_fine

% the model's ln(tau*) for every scene (rows) at every fine droplet number (columns)
model = rt.F(repmat(log(lwp_gm2(:)), 1, n_fine), repmat(ln_nd_fine, n_scenes, 1), repmat(mu0(:), 1, n_fine));

y_measured = log(1 ./ T_sw(:) - 1);

ln_nd        = NaN(n_scenes, 1);
extrapolated = false(n_scenes, 1);
step         = ln_nd_fine(2) - ln_nd_fine(1);

for ii = 1:n_scenes

    curve = model(ii, :);
    if ~all(isfinite(curve)) || ~isfinite(y_measured(ii))
        continue                                    % outside the grid in LWP or mu0, or no measurement
    end

    if y_measured(ii) < curve(1)
        % fewer droplets than the smallest calculated number: continue the first segment
        slope = (curve(2) - curve(1)) / step;
        ln_nd(ii) = ln_nd_low + (y_measured(ii) - curve(1)) / slope;
        extrapolated(ii) = true;
    elseif y_measured(ii) > curve(end)
        % more droplets than the largest calculated number: continue the last segment
        slope = (curve(end) - curve(end - 1)) / step;
        ln_nd(ii) = ln_nd_high + (y_measured(ii) - curve(end)) / slope;
        extrapolated(ii) = true;
    else
        ln_nd(ii) = interp1(curve, ln_nd_fine, y_measured(ii), 'linear');
    end

end

% drop the values that lie too far beyond the calculated range
tooFar = ln_nd < ln_nd_low - log(maxExtrapolation) | ln_nd > ln_nd_high + log(maxExtrapolation);
ln_nd(tooFar)        = NaN;
extrapolated(tooFar) = false;

nd_cm3 = exp(ln_nd);

end
