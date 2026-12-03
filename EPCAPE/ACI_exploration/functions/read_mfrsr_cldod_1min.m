%% Read the ARM MFRSR cloud optical depth, effective radius and sky cover (MFRSRCLDOD) onto a 1-min grid
%
% DESCRIPTION:
%   The ARM value-added product MFRSRCLDOD1MIN (datastream
%   epcmfrsrcldod1minM1.c1, Scripps Pier) provides, every 20 s in daylight,
%
%     tau        the cloud optical depth, from the hemispheric transmittance
%                of the Multifilter Rotating Shadowband Radiometer (MFRSR)
%                at 415 nm, where liquid water does not absorb and the
%                ocean is dark (the file uses a surface albedo of 0.036)
%     r_e        the cloud droplet effective radius, from that tau and the
%                microwave-radiometer liquid water path (LWP)
%     sky cover  the fraction of the whole sky dome covered by cloud
%                (variable "cloudfraction", a 5-min value repeated at 20 s)
%
%   following Min and Harrison (1996). This function reads the campaign
%   file (the daily ARM files merged by the Python project's
%   combine_product.py) and returns the three quantities on the 1-min grid
%   t_min: the mean of the 20-s values in [t, t + 1 min) that pass QC.
%
%   !! WHAT THE EFFECTIVE RADIUS IS NOT !!
%   r_e is NOT an independent measurement of droplet size. It is computed
%   from tau and LWP: for a vertically uniform cloud
%   tau = 3 LWP / (2 rho_w r_e) (Stephens 1978), so r_e ~ LWP / tau. At a
%   fixed LWP a change in r_e IS a change in tau, and tau comes from the
%   transmitted sunlight. Any relationship between r_e, tau, the NDROP
%   droplet number and the shortwave transmittance at fixed LWP is
%   therefore partly built in. (That the product gets r_e from tau and LWP
%   is stated in the file: QC bit 7 of the effective radius reads "lwp not
%   available, default_re value used". The exact iteration is Min and
%   Harrison's; I have not re-derived it.)
%
%   CHECK ON THE FILE (mine, 1 Dec 2026): over the 171,607 20-s samples with
%   qc == 0 for both tau and r_e, a regression of ln(r_e) on ln(tau) and
%   ln(LWP of the file) gives slopes -1.01 and +0.94 with R^2 = 0.90, and
%   the ratio r_e * tau / LWP has a median of 1609 (5th-95th percentile
%   1363-2056; r_e in um, LWP in mm of liquid water = kg m-2, the units of
%   the file). The uniform-cloud relation above gives 3 / (2 rho_w) = 1500
%   in those units (my unit conversion). So r_e follows LWP / tau closely,
%   as stated.
%
%   QC (bit-packed; bit meanings read from the file's attributes):
%     "strict"  keep only qc == 0. For tau this also removes samples with
%               sky cover between 0.7 and 0.9 (bit 7, "Indeterminate"); for
%               r_e it also removes samples where the LWP was missing and
%               the default r_e = 8 um was used (bit 7).
%     "bad"     reject only the bits ARM assesses as Bad (tau: bits 1-6;
%               r_e: bits 1-5), and always the default-r_e samples (r_e bit
%               7), because a default value carries no information.
%   The sky cover has one QC bit ("not available"); it is kept when qc == 0.
%
% INPUTS:
%   file    - path to cod_mfrsr_M1_<start>_<end>.nc
%   t_min   - the 1-min grid (datetime column, minute starts, UTC)
%   qc_mode - "strict" (default) or "bad"
%
% OUTPUTS:
%   mfrsr - table with one row per grid minute:
%       tau        cloud optical depth (unitless; NaN where no QC-passing sample)
%       re_um      effective radius (micrometers; NaN where none)
%       sky_cover  fraction of the sky dome covered by cloud (0-1; NaN where none)
%       n_tau      number of 20-s optical-depth samples behind the minute (0-3)
%       n_re       number of 20-s effective-radius samples behind the minute (0-3)
%
% REFERENCES:
%   Min, Q., and L. C. Harrison, 1996: Cloud properties derived from surface
%     MFRSR measurements and comparison with GOES results at the ARM SGP
%     site. Geophys. Res. Lett., 23, 1641-1644, doi:10.1029/96GL01488.
%   Stephens, G. L., 1978: Radiation profiles in extended water clouds. II:
%     Parameterization schemes. J. Atmos. Sci., 35, 2123-2132 (the
%     tau = 3 LWP / (2 rho_w r_e) relation).
%   ARM data citation (from the file): Zhang, D., Cloud Optical Properties
%     from MFRSR Using Min Algorithm (MFRSRCLDOD1MIN), ARM Mobile Facility
%     (EPC) M1, doi:10.5439/1027296.
%
% By Andrew John Buggee, with help from Claude
%%

function mfrsr = read_mfrsr_cldod_1min(file, t_min, qc_mode)


% -------------------------------------------------------------------
% ------------------------- Check the inputs ------------------------
% -------------------------------------------------------------------

if nargin < 3 || isempty(qc_mode)
    qc_mode = "strict";
end

if ~isfile(file)
    error([newline, 'read_mfrsr_cldod_1min: file not found: %s', newline], file);
end

% QC bits that ARM assesses as "Bad" (read from the file attributes,
% 1 Dec 2026). Bit numbers start at 1, as in bitget.
bad_bits_tau   = 1:6;
bad_bits_re    = 1:5;
default_re_bit = 7;      % r_e only: "lwp not available, default_re value used"



% -------------------------------------------------------------------
% --------------------------- Read the file -------------------------
% -------------------------------------------------------------------

% time is "seconds since 1970-01-01" (UTC) in every merged file of the
% Python project; check, because a wrong epoch would shift everything
units = string(ncreadatt(file, 'time', 'units'));
if ~startsWith(units, "seconds since 1970-01-01")
    error([newline, 'read_mfrsr_cldod_1min: unexpected time units "%s"', newline], units);
end
t = datetime(double(ncread(file, 'time')), 'ConvertFrom', 'posixtime');     % UTC
t = t(:);

tau_20s = double(ncread(file, 'optical_depth_instantaneous'));             % unitless
qc_tau  = double(ncread(file, 'qc_optical_depth_instantaneous'));
re_20s  = double(ncread(file, 'effective_radius_instantaneous'));          % micrometers
qc_re   = double(ncread(file, 'qc_effective_radius_instantaneous'));
sky_20s = double(ncread(file, 'cloudfraction'));                           % 0-1
qc_sky  = double(ncread(file, 'qc_cloudfraction'));



% -------------------------------------------------------------------
% ---------------------------- Apply the QC -------------------------
% -------------------------------------------------------------------

switch qc_mode

    case "strict"

        ok_tau = qc_tau == 0;
        ok_re  = qc_re == 0;

    case "bad"

        ok_tau = ~any_bit_set(qc_tau, bad_bits_tau);
        ok_re  = ~any_bit_set(qc_re, [bad_bits_re, default_re_bit]);

    otherwise

        error([newline, 'read_mfrsr_cldod_1min: qc_mode must be "strict" or "bad"', newline]);

end

% a retrieval must also be a positive, finite number
ok_tau = ok_tau & isfinite(tau_20s) & tau_20s > 0;
ok_re  = ok_re  & isfinite(re_20s)  & re_20s > 0;
ok_sky = qc_sky == 0 & isfinite(sky_20s) & sky_20s >= 0 & sky_20s <= 1;



% -------------------------------------------------------------------
% ----------------- Average onto the 1-min grid ---------------------
% -------------------------------------------------------------------

% grid row of each 20-s sample: minute [t, t + 1 min) holds the sample.
% The 1e-9 guards against floating-point round-off at a minute boundary.
n_min = numel(t_min);
row = floor(seconds(t - t_min(1)) / 60 + 1e-9) + 1;
in_grid = row >= 1 & row <= n_min;

mfrsr = table();
[mfrsr.tau, mfrsr.n_tau]  = mean_per_row(row, tau_20s, ok_tau & in_grid, n_min);
[mfrsr.re_um, mfrsr.n_re] = mean_per_row(row, re_20s,  ok_re  & in_grid, n_min);
mfrsr.sky_cover           = mean_per_row(row, sky_20s, ok_sky & in_grid, n_min);

mfrsr = mfrsr(:, {'tau', 're_um', 'sky_cover', 'n_tau', 'n_re'});


end




% ===================================================================
% ========================= Local functions =========================
% ===================================================================

function tf = any_bit_set(qc, bits)
% true where any of the listed bits (1 = least significant) is set in qc
tf = false(size(qc));
for b = bits
    tf = tf | logical(bitget(qc, b));
end
end


function [x_mean, n] = mean_per_row(row, x, keep, n_rows)
% mean of the kept samples in each grid row; NaN where a row has none
n      = accumarray(row(keep), 1,       [n_rows 1]);
x_sum  = accumarray(row(keep), x(keep), [n_rows 1]);
x_mean = x_sum ./ n;                                  % 0/0 = NaN where n = 0
end
