%% Layers of a (sub)adiabatic liquid cloud with a given liquid water path and droplet number
%
% DESCRIPTION:
%   Builds the vertical profile of liquid water content and droplet
%   effective radius that the radiative transfer model needs, from the two
%   quantities the EPCAPE analysis works with: the liquid water path (LWP)
%   and the droplet number concentration N_d.
%
%   THE CLOUD MODEL (Grosvenor et al. 2018, Sec. 2.2)
%   * The liquid water content rises linearly with height z above cloud
%     base, at a constant fraction f_ad of the adiabatic rate c_w
%     (their Eq. 9):                       L(z) = f_ad c_w z
%   * The droplet number N_d is the same at every height.
%   * The volume-mean radius r_v and the effective radius r_e are linked
%     by k = (r_v / r_e)^3 (their Eq. 7), and (their Eq. 8)
%                                           r_v^3 = 3 L / (4 pi rho_w N_d) = k r_e^3
%     so the effective radius grows as the cube root of height.
%
%   FROM THE LIQUID WATER PATH TO THE CLOUD THICKNESS (my own step)
%   Integrating Eq. 9 from the base to the top gives LWP = f_ad c_w H^2 / 2,
%   so the thickness of the cloud is
%                                           H = sqrt(2 LWP / (f_ad c_w))
%   Grosvenor et al. (2018) do not write this line; they go from Eq. 9 to
%   the optical depth (Eq. 10). The integral is elementary, but it is my
%   rearrangement, not a quoted equation.
%
%   ANALYTIC OPTICAL DEPTH, FOR CHECKING THE MODEL INPUT
%   Grosvenor et al. (2018, Eq. 10), with Q_ext the extinction efficiency:
%       tau = (3 Q_ext / 5) (3 f_ad c_w / (4 rho_w))^(2/3) (N_d pi k)^(1/3) H^(5/3)
%   It is returned as cloud.tau_analytic for Q_ext = 2. Inserting H from
%   above gives (my rearrangement)
%       tau proportional to N_d^(1/3) LWP^(5/6) (f_ad c_w)^(-1/6) k^(1/3)
%   which is Eq. 7.20 of the ACI review with the constants kept. Note the
%   sign of the exponent of f_ad: at a fixed LWP and N_d a less adiabatic
%   cloud is geometrically thicker, has smaller droplets, and is optically
%   slightly THICKER.
%
%   THE LAYERS
%   The cloud is cut into n_layers layers of equal thickness. Each layer
%   gets the mean liquid water content of the linear profile over the
%   layer (the value at mid-layer) and the effective radius that goes with
%   that water content. The sum of the layers reproduces the LWP exactly.
%   The effective radius is limited to re_limits_um, the range of the Mie
%   table of the radiative transfer model; the number of layers where the
%   limit acted is returned so that the caller can report it.
%
%   CHECK (run 2 Dec 2026): LWP = 70 g m-2, N_d = 200 cm-3, f_ad c_w =
%   0.8 x 2.4e-3 g m-4, k = 0.8, 20 layers gives H = 270.0 m, r_e at cloud
%   top 9.18 um and tau_analytic = 13.73. libRadtran, given these layers,
%   reports a liquid water column of 0.0700 kg m-2 and an optical depth of
%   14.54 at 550 nm; the ratio 1.06 is the Mie extinction efficiency
%   (about 2.1) over the value of 2 assumed in tau_analytic.
%
% INPUTS:
%   lwp_gm2      - liquid water path (g m-2), scalar
%   nd_cm3       - droplet number concentration (cm-3), scalar
%   base_km      - cloud-base height above the surface (km)
%   lwcSlope_gm4 - f_ad * c_w, the rate at which the liquid water content
%                  rises with height (g m-4); see adiabatic_lwc_lapse_rate.m
%   k            - (r_v / r_e)^3, dimensionless. 0.80 for marine clouds,
%                  0.67 for continental clouds (Martin et al. 1994, as
%                  quoted by Grosvenor et al. 2018, Sec. 2.3.2)
%   n_layers     - number of layers
%   re_limits_um - [smallest largest] effective radius allowed (um)
%
% OUTPUTS:
%   cloud - struct with the fields
%       z_km           level heights, base to top ((n_layers + 1) x 1), km above the surface
%       lwc_gm3        liquid water content of each layer, base to top (n_layers x 1), g m-3
%       re_um          effective radius of each layer (n_layers x 1), um
%       thickness_m    cloud thickness H (m)
%       re_top_um      effective radius at the very top of the cloud, from the continuous profile (um)
%       tau_analytic   optical depth from Grosvenor et al. (2018, Eq. 10) with Q_ext = 2
%       lwp_gm2        liquid water path of the layers (g m-2); equals the input
%       n_clipped      number of layers whose effective radius was limited
%
% REFERENCES:
%   Grosvenor, D. P., and Coauthors, 2018: Remote sensing of droplet number
%     concentration in warm clouds: A review of the current state of
%     knowledge and perspectives. Rev. Geophys., 56, 409-453,
%     doi:10.1029/2017RG000593.
%
% By Andrew John Buggee, with help from Claude
%%

function cloud = adiabatic_cloud_profile(lwp_gm2, nd_cm3, base_km, lwcSlope_gm4, k, n_layers, re_limits_um)

rho_w_gm3 = 1e6;                                    % density of liquid water (g m-3)
nd_m3     = nd_cm3 * 1e6;                           % droplet number (m-3)

% ----- cloud thickness from LWP = (f_ad c_w) H^2 / 2 (my rearrangement; see the header) -----
thickness_m = sqrt(2 * lwp_gm2 / lwcSlope_gm4);

% ----- layers of equal thickness -----
edges_m = linspace(0, thickness_m, n_layers + 1)';              % height above cloud base of each level (m)
z_mid_m = 0.5 * (edges_m(1:end - 1) + edges_m(2:end));          % mid-layer heights (m)

% mean liquid water content of each layer (g m-3): the linear profile at mid-layer
lwc_gm3 = lwcSlope_gm4 * z_mid_m;

% effective radius of each layer, Grosvenor et al. (2018, Eq. 8) solved for r_e (m -> um)
radius_um = @(lwc) 1e6 * (3 * lwc ./ (4 * pi * rho_w_gm3 * k * nd_m3)) .^ (1/3);
re_um     = radius_um(lwc_gm3);

% keep the effective radius inside the range of the Mie table
clipped = re_um < re_limits_um(1) | re_um > re_limits_um(2);
re_um   = min(max(re_um, re_limits_um(1)), re_limits_um(2));

% ----- analytic optical depth for Q_ext = 2, Grosvenor et al. (2018, Eq. 10), SI units -----
Qext        = 2;
slope_kgm4  = lwcSlope_gm4 / 1000;
rho_w_kgm3  = 1000;
tau_analytic = (3 * Qext / 5) * (3 * slope_kgm4 / (4 * rho_w_kgm3)) ^ (2/3) * (nd_m3 * pi * k) ^ (1/3) * thickness_m ^ (5/3);

% ----- output -----
cloud.z_km         = base_km + edges_m / 1000;
cloud.lwc_gm3      = lwc_gm3;
cloud.re_um        = re_um;
cloud.thickness_m  = thickness_m;
cloud.re_top_um    = radius_um(lwcSlope_gm4 * thickness_m);
cloud.tau_analytic = tau_analytic;
cloud.lwp_gm2      = sum(lwc_gm3 .* diff(edges_m));
cloud.n_clipped    = nnz(clipped);

end
