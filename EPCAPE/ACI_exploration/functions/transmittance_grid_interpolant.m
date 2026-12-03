%% Interpolate the libRadtran SW transmittance between the points of the calculated grid
%
% DESCRIPTION:
%   The radiative transfer calculation is done on a grid of liquid water
%   path, droplet number and sun angle. The cloud scenes fall between the
%   grid points, so the grid has to be interpolated. This function builds
%   the interpolant once and returns handles to evaluate it.
%
%   WHAT IS INTERPOLATED, AND IN WHICH COORDINATES (my choice)
%   The quantity interpolated is ln(tau*), with tau* = 1/T_SW - 1 the
%   "transmittance optical depth" of the main script, and the coordinates
%   are ln(LWP), ln(N_d) and mu0 = cos(solar zenith angle). In these
%   coordinates the surface is close to a plane (the two-stream relations
%   make it exactly a plane in the first two), so interpolating between
%   grid points adds little error. The live script measures that error
%   with calculations at points off the grid.
%
%   Outside the grid the interpolant returns NaN: nothing is extrapolated.
%
% INPUTS:
%   G      - table of grid results from libradtran_sw_transmittance.m, with
%            the columns lwp_gm2, nd_cm3, sza_deg and T_sw. It must hold
%            every combination of its LWP, N_d and sun-angle values.
%   method - interpolation method of griddedInterpolant: "linear",
%            "makima" (smooth, without overshoot) or "spline"
%
% OUTPUTS:
%   rt - struct with the fields
%       lwp_gm2, nd_cm3, mu0   the grid values (ascending)
%       ln_tau_star            the gridded values (n_lwp x n_nd x n_mu0)
%       F                      the griddedInterpolant in (ln LWP, ln N_d, mu0)
%       ln_tau_star_at         handle: ln(tau*) at (lwp_gm2, nd_cm3, mu0), arrays of equal size
%       T_at                   handle: T_SW at the same arguments
%       method                 as given
%
% By Andrew John Buggee, with help from Claude
%%

function rt = transmittance_grid_interpolant(G, method)

lwp_gm2 = unique(G.lwp_gm2);                 % ascending
nd_cm3  = unique(G.nd_cm3);
sza_deg = unique(G.sza_deg);                 % ascending angle = descending mu0
sza_deg = flipud(sza_deg);                   % so that mu0 is ascending
mu0     = cosd(sza_deg);

assert(height(G) == numel(lwp_gm2) * numel(nd_cm3) * numel(mu0), ...
    'The table does not hold one row for every combination of its LWP, N_d and sun-angle values.');

% place every row in the 3-D array
[~, iL] = ismember(G.lwp_gm2, lwp_gm2);
[~, iN] = ismember(G.nd_cm3, nd_cm3);
[~, iM] = ismember(G.sza_deg, sza_deg);

Y = NaN(numel(lwp_gm2), numel(nd_cm3), numel(mu0));
Y(sub2ind(size(Y), iL, iN, iM)) = log(1 ./ G.T_sw - 1);
assert(all(isfinite(Y(:))), 'The grid has missing or non-physical transmittances.');

rt.lwp_gm2     = lwp_gm2;
rt.nd_cm3      = nd_cm3;
rt.mu0         = mu0;
rt.ln_tau_star = Y;
rt.method      = string(method);
rt.F           = griddedInterpolant({log(lwp_gm2), log(nd_cm3), mu0}, Y, char(method), 'none');

rt.ln_tau_star_at = @(lwp, nd, m) rt.F(log(lwp), log(nd), m);
rt.T_at           = @(lwp, nd, m) 1 ./ (1 + exp(rt.F(log(lwp), log(nd), m)));

end
