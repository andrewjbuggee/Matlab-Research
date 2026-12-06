%% Read the liquid water path behind the MFRSR effective radius, on a 1-min grid
%
% DESCRIPTION:
%   The MFRSR cloud product (MFRSRCLDOD1MIN, datastream epcmfrsrcldod1minM1.c1;
%   Turner et al. 2021) computes the droplet effective radius from its
%   415-nm cloud optical depth tau and a microwave-radiometer liquid water
%   path (LWP). The file stores, for every 20-s sample, the LWP it used
%   ("lwp", in mm of liquid water = kg m-2) and where that LWP came from
%   ("source_lwp", an integer code; e.g. 4 = mwrret1liljclou.c2:phys_lwp,
%   5 = mwrret1liljclou.c2:stat2_lwp, 2 = no radiometer: LWP computed from
%   tau and the default r_e of 8 um).
%
%   This function returns, for each minute of the grid, from the 20-s
%   samples whose optical depth AND effective radius both pass QC:
%     re_um      mean effective radius (um)
%     tau        mean optical depth (unitless)
%     lwp_gm2    mean LWP that the product used (g m-2)
%     c_re       mean of r_e * tau / LWP (um per g m-2)
%     source     the most frequent source_lwp code among the samples
%     n          number of samples (0-3)
%
%   WHY c_re
%   For a vertically uniform cloud with extinction efficiency Q_ext = 2,
%   LWP = (2/3) rho_w tau r_e (Turner et al. 2021, Sec. 4.0), so
%   r_e = 1.5 LWP / tau in these units, i.e. c_re = 1.5 (my unit
%   conversion: rho_w = 10^6 g m-3, r_e in um, LWP in g m-2). The product's
%   retrieval uses Mie scattering properties at 415 nm (Min and Harrison
%   1996), so its c_re need not be exactly 1.5; returning it lets the
%   analysis split a difference in r_e into a difference in LWP, a
%   difference in tau and this factor. (On the campaign file the median of
%   r_e tau / LWP is 1.61 in these units; read_mfrsr_cldod_1min.m, check of
%   1 Dec 2026.)
%
%   QC: the same choices as read_mfrsr_cldod_1min.m, so that these values
%   describe the same samples as the ACI scripts' MFRSR r_e and tau:
%     "strict"  qc == 0 for both tau and r_e
%     "bad"     reject the bits ARM assesses as Bad (tau: 1-6; r_e: 1-5)
%               and always r_e bit 7 (default r_e used, no LWP)
%   A sample also needs a finite, positive tau, r_e and LWP.
%
% INPUTS:
%   file    - path to cod_mfrsr_M1_<start>_<end>.nc (the merged campaign file)
%   t_min   - the 1-min grid (datetime column, minute starts, UTC)
%   qc_mode - "strict" (default) or "bad"
%
% OUTPUTS:
%   E - table with one row per grid minute: re_um, tau, lwp_gm2, c_re,
%       source, n (NaN / 0 where no sample passes)
%
% REFERENCES:
%   Turner, D. D., Q. Min, C. Lo, D. Zhang, and K. Gaustad, 2021: Cloud
%     Optical Properties from the Multifilter Shadowband Radiometer
%     (MFRSRCLDOD): An ARM Value-Added Product. DOE/SC-ARM-TR-047.
%   Min, Q., and L. C. Harrison, 1996: Cloud properties derived from surface
%     MFRSR measurements and comparison with GOES results at the ARM SGP
%     site. Geophys. Res. Lett., 23, 1641-1644, doi:10.1029/96GL01488.
%
% By Andrew John Buggee, with help from Claude
%%

function E = read_mfrsr_lwp_1min(file, t_min, qc_mode)


% -------------------------------------------------------------------
% ------------------------- Check the inputs ------------------------
% -------------------------------------------------------------------

if nargin < 3 || isempty(qc_mode)
    qc_mode = "strict";
end

if ~isfile(file)
    error([newline, 'read_mfrsr_lwp_1min: file not found: %s', newline], file);
end

% QC bits ARM assesses as Bad (as in read_mfrsr_cldod_1min.m)
bad_bits_tau   = 1:6;
bad_bits_re    = 1:5;
default_re_bit = 7;



% -------------------------------------------------------------------
% --------------------------- Read the file -------------------------
% -------------------------------------------------------------------

units = string(ncreadatt(file, 'time', 'units'));
if ~startsWith(units, "seconds since 1970-01-01")
    error([newline, 'read_mfrsr_lwp_1min: unexpected time units "%s"', newline], units);
end
t = datetime(double(ncread(file, 'time')), 'ConvertFrom', 'posixtime');     % UTC
t = t(:);

tau    = double(ncread(file, 'optical_depth_instantaneous'));      % unitless
qc_tau = double(ncread(file, 'qc_optical_depth_instantaneous'));
re     = double(ncread(file, 'effective_radius_instantaneous'));   % um
qc_re  = double(ncread(file, 'qc_effective_radius_instantaneous'));
lwp    = double(ncread(file, 'lwp')) * 1000;                       % mm (kg m-2) -> g m-2
source = double(ncread(file, 'source_lwp'));



% -------------------------------------------------------------------
% ---------------------------- Apply the QC -------------------------
% -------------------------------------------------------------------

switch qc_mode
    case "strict"
        ok = qc_tau == 0 & qc_re == 0;
    case "bad"
        ok = ~any_bit_set(qc_tau, bad_bits_tau) & ~any_bit_set(qc_re, [bad_bits_re, default_re_bit]);
    otherwise
        error([newline, 'read_mfrsr_lwp_1min: qc_mode must be "strict" or "bad"', newline]);
end

ok = ok & isfinite(tau) & tau > 0 & isfinite(re) & re > 0 & isfinite(lwp) & lwp > 0;

c_re = re .* tau ./ lwp;                                           % um per g m-2



% -------------------------------------------------------------------
% ----------------- Average onto the 1-min grid ---------------------
% -------------------------------------------------------------------

n_min = numel(t_min);
row = floor(seconds(t - t_min(1)) / 60 + 1e-9) + 1;                % minute [t, t + 1 min)
keep = ok & row >= 1 & row <= n_min;

n = accumarray(row(keep), 1, [n_min 1]);

E = table();
E.re_um   = accumarray(row(keep), re(keep),   [n_min 1]) ./ n;     % 0/0 = NaN
E.tau     = accumarray(row(keep), tau(keep),  [n_min 1]) ./ n;
E.lwp_gm2 = accumarray(row(keep), lwp(keep),  [n_min 1]) ./ n;
E.c_re    = accumarray(row(keep), c_re(keep), [n_min 1]) ./ n;
E.source  = accumarray(row(keep), source(keep), [n_min 1], @mode, NaN);
E.n       = n;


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
