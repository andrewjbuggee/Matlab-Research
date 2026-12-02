function ccn6_cm3 = prepare_ccn_spectrum_jd(ccn6_cm3)
% PREPARE_CCN_SPECTRUM_JD  Fill missing setpoints of one CCN spectrum the way Jeramy Dedrick's code does.
%
%   ccn6_cm3 = prepare_ccn_spectrum_jd(ccn6_cm3)
%
%   SOURCE: Jeramy L. Dedrick's EPCAPE_Pier_supersaturation_v5b.m (shared by email on
%   30 Nov 2026; local copy EPCAPE_Pier_supersaturation_v5b_JD.m), lines 1046-1077 (low
%   cloud) and 2540-2574 (Mt. Soledad). This function re-implements those lines.
%
%   Rule (his code):
%     * more than 4 of the 6 setpoints missing -> no spectrum (all NaN). His comment
%       says "80+% data is missing"; with 6 setpoints the test is NaN count > 4, i.e. at
%       least 2 setpoints are needed. (His email of 30 Nov 2026 describes the test as
%       "at least 80% of the CCN measurements were available"; the code is what is
%       reproduced here.)
%     * 1 to 4 setpoints missing -> each missing value is interpolated linearly ACROSS
%       SUPERSATURATION from the setpoints that exist (interp1 'linear', 'extrap'), not
%       across time;
%     * a negative interpolated value is replaced by rand(1,1) in his code, i.e. a
%       random number between 0 and 1 cm-3. Here it is replaced by 0.5 cm-3, the mean
%       of that random number, so the result is reproducible (my choice; the
%       difference is below 1 cm-3).
%
%   Input / output
%     ccn6_cm3  CCN at the six setpoints 0.1, 0.2, 0.4, 0.6, 0.8, 1.0 %, cm-3 (1 x 6 or 6 x 1)

s_set_pct = [0.1 0.2 0.4 0.6 0.8 1.0];
shape = size(ccn6_cm3);
c = ccn6_cm3(:)';
missing = isnan(c);

if nnz(missing) > 4
    c(:) = NaN;                                        % too few setpoints for a spectrum
elseif any(missing)
    c(missing) = interp1(s_set_pct(~missing), c(~missing), s_set_pct(missing), 'linear', 'extrap');
    c(missing & c < 0) = 0.5;                          % his rand(1,1), replaced by its mean
end
ccn6_cm3 = reshape(c, shape);

end
