function [t_hour, ccn_hour] = build_hourly_spectra(t30, ccn30_cm3, rule, max_fill_h)
% BUILD_HOURLY_SPECTRA  Hourly Pier CCN spectra, with a choice of rule.
%
%   [t_hour, ccn_hour] = build_hourly_spectra(t30, ccn30_cm3, rule, max_fill_h)
%
%   rule  "ver1": hourly_ccn_spectrum (version 1: hourly mean, missing setpoints
%                 interpolated in TIME across at most max_fill_h hours, complete
%                 spectra only; my reconstruction from the paper);
%         "jd":   hourly_ccn_spectrum_jd (Jeramy Dedrick's rule from his
%                 EPCAPE_Pier_supersaturation_v5b.m: hourly mean, missing setpoints
%                 interpolated across SUPERSATURATION within the hour, at least 2 of 6
%                 setpoints needed; max_fill_h is not used).
%
%   Inputs
%     t30         30-min time stamps (datetime column)
%     ccn30_cm3   CCN, cm-3 (N x 6)
%     rule        "ver1" or "jd"
%     max_fill_h  hours of each time gap that "ver1" may fill
%   Outputs
%     t_hour, ccn_hour  hours with a usable spectrum and the spectra (cm-3, M x 6)

switch rule
    case "ver1", [t_hour, ccn_hour] = hourly_ccn_spectrum(t30, ccn30_cm3, max_fill_h);
    case "jd",   [t_hour, ccn_hour] = hourly_ccn_spectrum_jd(t30, ccn30_cm3);
    otherwise,   error('rule must be "ver1" or "jd", not "%s"', rule);
end

end
