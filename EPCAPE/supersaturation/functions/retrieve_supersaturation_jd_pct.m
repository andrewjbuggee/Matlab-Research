function s_pct = retrieve_supersaturation_jd_pct(n_target_cm3, ccn6_cm3)
% RETRIEVE_SUPERSATURATION_JD_PCT  Supersaturation (%) where a CCN spectrum reaches a target number, as in Jeramy Dedrick's code.
%
%   s_pct = retrieve_supersaturation_jd_pct(n_target_cm3, ccn6_cm3)
%
%   SOURCE: Jeramy L. Dedrick's EPCAPE_Pier_supersaturation_v5b.m (shared by email on
%   30 Nov 2026; local copy EPCAPE_Pier_supersaturation_v5b_JD.m): the spectrum
%   extension at lines 1080-1103 and the lookup at lines 1110-1161 (N_d) and
%   1187-1238 (N above the Hoppel minimum), plus the "ok" flags of lines 3846-3855,
%   which keep only results between 0 and 1.2 %. This function re-implements them.
%
%   Steps (his code):
%     1. extend the spectrum: (0 %, 0 cm-3) below, and 1.1 % and 1.2 % above, the
%        upper two by linear extrapolation of the 0.8-1.0 % segment;
%     2. pick the branch from the FIRST and LAST setpoint values:
%          n < CCN(0.1 %)  -> interp1 on [0, spectrum] vs [0, setpoints]
%          n > CCN(1.0 %)  -> interp1 on [spectrum, 1.1, 1.2 points] (extrapolating)
%          otherwise       -> interp1 on the six setpoints
%        each with 'linear', 'extrap';
%     3. keep the result only if 0 <= s <= 1.2 %.
%   interp1 sorts its sample points, so for a spectrum that is not monotonic the
%   lookup uses the CCN values in increasing order (MATLAB's interp1 behaviour,
%   checked 1 Dec 2026). This differs from retrieve_supersaturation_pct, which walks
%   the segments from 0 % upward and takes the first crossing.
%   interp1 stops with an error on repeated sample values; his code would stop
%   there, while this function returns NaN (my choice).
%
%   Inputs
%     n_target_cm3  scalar target number, cm-3 (N_d, or N above the Hoppel minimum)
%     ccn6_cm3      spectrum after prepare_ccn_spectrum_jd, cm-3 (6 values)
%   Output
%     s_pct         supersaturation, % (NaN if not retrievable or outside 0-1.2 %)

s_pct = NaN;
s_set_pct = [0.1 0.2 0.4 0.6 0.8 1.0];
c = ccn6_cm3(:)';
if ~isfinite(n_target_cm3) || any(~isfinite(c))
    return
end

% 1. extended spectra
s_low = [0, s_set_pct];      c_low = [0, c];
s_hi  = [s_set_pct, 1.1, 1.2];
c_hi  = [c, interp1(s_set_pct, c, [1.1 1.2], 'linear', 'extrap')];

% 2. branch on the first and last setpoint, as in his code
if n_target_cm3 < c(1)
    x = c_low; y = s_low;
elseif n_target_cm3 > c(end)
    x = c_hi;  y = s_hi;
else
    x = c;     y = s_set_pct;
end
if numel(unique(x)) < numel(x)
    return                                   % interp1 would error on repeated values
end
s = interp1(x, y, n_target_cm3, 'linear', 'extrap');

% 3. his "ok" flags keep 0 <= s <= 1.2 %
if s >= 0 && s <= 1.2
    s_pct = s;
end

end
