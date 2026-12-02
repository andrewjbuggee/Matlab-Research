function F = mask_pier_fits_jd(PSD, pier_vars)
% MASK_PIER_FITS_JD  Keep only the 5-min Pier mode fits that Jeramy Dedrick's code uses (k-means clusters 2 and 3).
%
%   F = mask_pier_fits_jd(PSD, pier_vars)
%
%   SOURCE: Jeramy L. Dedrick's EPCAPE_Pier_supersaturation_v5b.m (shared by email on
%   30 Nov 2026; local copy EPCAPE_Pier_supersaturation_v5b_JD.m), lines 428-451
%   ("Filter by bimodality"): every 5-min mode fit and Hoppel-minimum diameter is set
%   to NaN unless the Pier size distribution is in k-means cluster 2 or 3. Every
%   later average (N above D_HM, D_HM for s_kappa, the modes for s_ARG00) uses
%   these masked fits. In the paper's Table 2 cluster 2 is "bimodal" and cluster 3
%   "broad Aitken" (Dedrick et al. 2026, p. 1067); that the cluster numbers in the
%   posted file (Pier_PSDkmeans) follow the same numbering is my assumption.
%
%   Inputs
%     PSD        timetable of the posted 5-min fits (read_posted_product of
%                bb2743661p_32_1_PSD_fits.txt), with Pier_PSDkmeans
%     pier_vars  names of the Pier fit variables to mask (N, diameters, gsd, DHM)
%   Output
%     F          timetable with pier_vars, NaN where the cluster is not 2 or 3

F = PSD(:, pier_vars);
keep = ismember(PSD.Pier_PSDkmeans, [2 3]);
F{~keep, :} = NaN;

end
