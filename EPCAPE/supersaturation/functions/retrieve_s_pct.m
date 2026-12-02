function s_pct = retrieve_s_pct(n_target_cm3, ccn6_cm3, rule)
% RETRIEVE_S_PCT  CCN-spectrum supersaturation lookup, with a choice of rule.
%
%   s_pct = retrieve_s_pct(n_target_cm3, ccn6_cm3, rule)
%
%   rule  "ver1": retrieve_supersaturation_pct (version 1 of the live script, my
%                 reconstruction from the paper: walk the extended spectrum from 0 %
%                 and take the first crossing);
%         "jd":   retrieve_supersaturation_jd_pct (Jeramy Dedrick's interp1 lookup from
%                 his EPCAPE_Pier_supersaturation_v5b.m, shared 30 Nov 2026).
%   Used by version 2 of the live script, so one setting (CCN_RULE) switches every
%   CCN-based retrieval between the two.
%
%   Inputs
%     n_target_cm3  target number, cm-3
%     ccn6_cm3      CCN at the six setpoints, cm-3
%     rule          "ver1" or "jd"
%   Output
%     s_pct         supersaturation, % (NaN if not retrievable)

switch rule
    case "ver1", s_pct = retrieve_supersaturation_pct(n_target_cm3, ccn6_cm3);
    case "jd",   s_pct = retrieve_supersaturation_jd_pct(n_target_cm3, ccn6_cm3);
    otherwise,   error('rule must be "ver1" or "jd", not "%s"', rule);
end

end
