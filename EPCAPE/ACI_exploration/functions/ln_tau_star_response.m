%% The response of every fit: ln(tau*), optionally without each scene's own adiabaticity term
%
% DESCRIPTION:
%   The transmittance optical depth of a scene is tau* = 1/T_SW - 1 (ver2,
%   Part 1; T_SW is capped at S.maxTswForLog in build_scene_windows.m). For an
%   adiabatic-type cloud (ver2, Part 1; my derivation from Grosvenor et al.
%   2018, Eq. 10, and Stephens et al. 2019, Eq. 3)
%
%       ln tau* = const + (5/6) ln LWP + (1/3) ln N_d - (1/6) ln(f_ad c_w) + ...
%
%   The last term is usually unknown and left in the residual. With a measured
%   cloud depth H it is known, because the same profile gives
%       f_ad c_w = 2 LWP / H^2
%   (Stephens et al. 2019, Eq. 3, solved for f_ad c_w; the rearrangement is
%   mine). So the term
%
%       a = -(1/6) ln(2 LWP / H^2)          (f_ad c_w in g m-4)
%
%   can be computed for every scene. When S.useSceneAdiabaticity is true this
%   function returns
%
%       y = ln tau* - (a - a_ref)
%
%   i.e. it removes the term with its theoretical coefficient instead of
%   fitting one (my choice), and moves every scene to the reference value
%   a_ref (by default the median of the scenes). Subtracting a constant a_ref
%   changes only the intercept of a fit, but it keeps y on the scale of
%   ln tau*, so that 1/(1 + exp(y)) is still a transmittance: that of the
%   scene at the reference adiabaticity. Scenes without a depth get y = NaN and
%   drop out of the fits. When S.useSceneAdiabaticity is false, y = ln tau*.
%
%   THE SAME TERM IN KIM ET AL. (2008). Their Eq. 14 is, with the adiabaticity
%   alpha (= f_ad) and the cloud thickness Dz (= H), for homogeneous mixing,
%       d tau/tau = (1/3) dN/N + (2/3) d alpha/alpha + (5/3) d Dz/Dz
%   (leaving out their dispersion term). With LWP = alpha c_w Dz^2 / 2, so that
%   d ln Dz = (1/2)(d ln LWP - d ln alpha) at a fixed c_w, this becomes
%       d ln tau = (1/3) d ln N + (5/6) d ln LWP - (1/6) d ln alpha
%   (the change of variables is mine). At a fixed thickness a more adiabatic
%   cloud is optically thicker (+2/3), because it holds more water; at a fixed
%   LWP it is slightly thinner (-1/6).
%
%   PHYSICAL RANGE. A depth that is badly wrong gives an impossible f_ad, and
%   because ln H enters the term, a few such scenes can dominate it. Scenes whose
%   f_ad = (2 LWP / H^2) / c_w lies outside S.fadRange get no term. The classes
%   of Kim et al. (2008, Table 5) run from 0.1 to 2.0. One c_w is used for all
%   scenes, the median of W.cw_gm4, as Kim et al. (2008, Sec. 4.2) used one
%   average condensation rate: H^2 varies far more than c_w.
%
% INPUTS:
%   W         - scene table with tau_star, lwp_gm2 (g m-2), depth_m (m) and, if
%               ref is not given, cw_gm4 (g m-4)
%   S         - settings struct with useSceneAdiabaticity and fadRange ([low high])
%   ref       - (optional) struct with the reference values term and cw_gm4 of
%               another scene table (the third output of an earlier call);
%               default: the medians of W
%
% OUTPUTS:
%   y         - the response (n x 1)
%   term      - the adiabaticity term a of every scene (n x 1; NaN without a
%               depth or with f_ad outside S.fadRange)
%   ref       - the reference values used: ref.term (a_ref) and ref.cw_gm4
%
% By Andrew John Buggee, with help from Claude
%%

function [y, term, ref] = ln_tau_star_response(W, S, ref)

if nargin < 3 || isempty(ref)
    ref = struct('term', NaN, 'cw_gm4', median(W.cw_gm4, 'omitnan'));      % ref.term is filled below
end

% the adiabaticity term -(1/6) ln(f_ad c_w), with f_ad c_w = 2 LWP / H^2 (g m-4)
fad_cw_gm4 = 2 * W.lwp_gm2 ./ W.depth_m .^ 2;
term = -(1/6) * safe_log(fad_cw_gm4);

% no term where the depth gives an impossible adiabaticity (NaN compares false, so it is also left out)
f_ad = fad_cw_gm4 / ref.cw_gm4;
term(~(f_ad >= S.fadRange(1) & f_ad <= S.fadRange(2))) = NaN;

if isnan(ref.term)
    ref.term = median(term, 'omitnan');
end

y = safe_log(W.tau_star);                         % ln(1/T_SW - 1)
if S.useSceneAdiabaticity
    y = y - (term - ref.term);                    % NaN where there is no usable depth
end

end
