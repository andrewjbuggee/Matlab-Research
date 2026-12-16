%% Longwave absorption of cloud water per unit mass, against wavelength and droplet size
%
% DESCRIPTION:
%   The absorption optical depth of a cloud is its liquid water path times
%   the mass absorption coefficient k_abs (m2 of absorbing area per gram of
%   water). This function reads the Mie table that libRadtran uses for
%   thermal calculations and returns k_abs for every wavelength and
%   effective radius, so that the role of droplet size can be looked at
%   directly:
%
%       k_abs = extinction per unit mass x (1 - single-scattering albedo)
%
%   and, for the whole atmospheric window, the mean of k_abs weighted with
%   the Planck function at the temperature of the cloud.
%
%   THE SIZE SENSITIVITY. s = - d ln k / d ln r_e, from centered differences
%   of the table. The limits are known (Garrett et al. 2002): s = 0 for
%   droplets much smaller than the wavelength, which absorb in proportion to
%   their volume, and s = 1 for droplets much larger than it, which absorb
%   everything that hits their cross-section. The symbol s and its use
%   between the two limits are mine.
%
% INPUTS:
%   mie_file   - .../data/wc/mie/wc.trm.mie.cdf of libRadtran (effective
%                radius 1 to 25 um, gamma size distribution with alpha = 7)
%   window_um  - [shortest longest] wavelength of the window (um), e.g. [8 13]
%   temp_K     - temperature for the Planck weights (K)
%
% OUTPUTS:
%   K - struct
%       wavelength_um   (n_wl x 1)
%       re_um           (1 x n_re)
%       k_abs_m2g       (n_wl x n_re) mass absorption coefficient (m2 g-1)
%       k_window_m2g    (1 x n_re) Planck-weighted mean over the window (m2 g-1)
%       s_window        (1 x n_re) size sensitivity of k_window (-)
%
% REFERENCES:
%   Garrett, T. J., L. F. Radke, and P. V. Hobbs, 2002: Aerosol effects on
%     cloud emissivity and surface longwave heating in the Arctic. J. Atmos.
%     Sci., 59, 769-778. (the limits of small and large droplets)
%
% By Andrew John Buggee, with help from Claude
%%

function K = droplet_mass_absorption(mie_file, window_um, temp_K)

K.wavelength_um = double(ncread(mie_file, 'wavelen'));
K.wavelength_um = K.wavelength_um(:);
K.re_um         = double(ncread(mie_file, 'reff'));
K.re_um         = K.re_um(:)';

% ncread returns the dimensions in reverse order: (n_re x n_wl)
ext_km1_per_gm3 = double(ncread(mie_file, 'ext'))';    % km-1 per (g m-3), n_wl x n_re
ssa             = double(ncread(mie_file, 'ssa'))';

% 1 km-1 per (g m-3) = 1e-3 m-1 / (g m-3) = 1e-3 m2 g-1
K.k_abs_m2g = 1e-3 * ext_km1_per_gm3 .* (1 - ssa);


% ----- Planck-weighted mean over the window (trapezoidal rule on the table's wavelengths) -----
h_Js = 6.62607015e-34;  c_ms = 2.99792458e8;  kB_JK = 1.380649e-23;
wl_m = K.wavelength_um * 1e-6;
planck = wl_m .^ -5 ./ (exp(h_Js * c_ms ./ (wl_m * kB_JK * temp_K)) - 1);          % spectral radiance, any scale

in_window = K.wavelength_um >= window_um(1) & K.wavelength_um <= window_um(2);
K.k_window_m2g = trapz(K.wavelength_um(in_window), planck(in_window) .* K.k_abs_m2g(in_window, :)) ./ ...
                 trapz(K.wavelength_um(in_window), planck(in_window));


% ----- size sensitivity, s = - d ln k / d ln r_e -----
K.s_window = -gradient(log(K.k_window_m2g)) ./ gradient(log(K.re_um));

end
