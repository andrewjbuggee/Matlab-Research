function [t_hour, ccn_hour] = hourly_ccn_spectrum_jd(t30, ccn30_cm3)
% HOURLY_CCN_SPECTRUM_JD  Hourly CCN spectra the way Jeramy Dedrick's code builds them.
%
%   [t_hour, ccn_hour] = hourly_ccn_spectrum_jd(t30, ccn30_cm3)
%
%   SOURCE: Jeramy L. Dedrick's EPCAPE_Pier_supersaturation_v5b.m (shared by email on
%   30 Nov 2026; local copy EPCAPE_Pier_supersaturation_v5b_JD.m), lines 271-276:
%   the hourly spectrum is retime(..., 'mean') of the 30-min corrected CCN, which
%   averages the rows in [t, t + 1 h) and skips NaN (MATLAB's retime behaviour,
%   checked 1 Dec 2026). Missing setpoints are then filled within each spectrum by
%   prepare_ccn_spectrum_jd (lines 1046-1077). Unlike hourly_ccn_spectrum (version 1
%   of this script), nothing is interpolated across time.
%
%   Inputs
%     t30         30-min time stamps (datetime column)
%     ccn30_cm3   CCN, cm-3 (N x 6; columns = setpoints 0.1 ... 1.0 %)
%   Outputs
%     t_hour      start of each hour with a usable spectrum (at least 2 setpoints)
%     ccn_hour    the prepared hourly spectra, cm-3 (M x 6)

TH = retime(array2timetable(ccn30_cm3, 'RowTimes', t30), 'hourly', 'mean');   % NaN-skipping hourly mean
ccn = TH{:, :};
for i = 1:size(ccn, 1)
    ccn(i, :) = prepare_ccn_spectrum_jd(ccn(i, :));
end
ok = all(isfinite(ccn), 2);
t_hour = TH.Properties.RowTimes(ok);
ccn_hour = ccn(ok, :);

end
