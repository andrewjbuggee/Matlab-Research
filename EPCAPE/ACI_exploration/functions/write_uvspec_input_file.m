%% Write one uvspec (libRadtran) input file for the broadband SW irradiance at the surface
%
% DESCRIPTION:
%   One call writes the input for one radiative transfer calculation: the
%   downwelling shortwave irradiance at the surface, integrated over the
%   solar spectrum, for a plane-parallel atmosphere with or without a
%   liquid cloud and an aerosol.
%
%   WHAT THE INPUT ASKS FOR, AND WHY
%   * Solver: DISORT, the discrete-ordinate method (Stamnes et al. 1988;
%     the C version of Buras et al. 2011 is uvspec's default), with the
%     pseudo-spherical correction for a low sun.
%   * "disort_intcor off" switches off the intensity correction. That
%     correction improves radiances; irradiances do not use it. Switching
%     it off (a) is required to combine the Mie cloud table with an
%     aerosol given by its moments, because the two need different
%     settings of this option, and (b) makes a run with the Mie table
%     about 5 times faster and 15 times lighter in memory.
%     CHECK (2 Dec 2026): the three irradiances of the reference cloud are
%     identical to 7 digits with the correction on and off (12 s and
%     8.7 GB against 2.5 s and 0.6 GB).
%   * Spectral integration, selected by run.method:
%       "reptran_mie"  REPTRAN band model at its coarse resolution
%                      (Gasteiger et al. 2014) with droplet optical
%                      properties from libRadtran's Mie table, which is
%                      interpolated to each band. The Mie table
%                      (data/wc/mie/wc.sol.mie.cdf) was computed for gamma
%                      size distributions with alpha = 7 (its file header),
%                      for effective radii of 1 to 25 um.
%       "reptran_hu"   the same bands with the droplet parameterization of
%                      Hu and Stamnes (1993), valid for 2.5 to 60 um.
%       "kato2_hu"     the 32-band correlated-k model of Kato et al.
%                      (1999) with Hu and Stamnes (1993). About 20 times
%                      faster; used as a cross-check.
%   * "output_process sum" adds up the bands, so the output is one line
%     with the integrated direct, diffuse downward and diffuse upward
%     irradiance at the surface.
%
% INPUTS:
%   inp_path - the input file to write
%   run      - struct with the fields
%       dataPath         libRadtran data folder
%       atmosphereFile   full path of the atmosphere profile (e.g. data/atmmod/afglms.dat)
%       method           "reptran_mie", "reptran_hu" or "kato2_hu"
%       wavelength_nm    [shortest longest] wavelength of the integration (nm)
%       pwv_mm           precipitable water vapor; the profile is scaled to it (mm = kg m-2)
%       sza_deg          solar zenith angle (degrees)
%       albedo           surface albedo, the same at all wavelengths
%       nStreams         number of streams of the solver
%       cloudFile        cloud file from write_uvspec_cloud_file.m, or "" for a clear sky
%       aerosolListFile  list file from write_uvspec_aerosol_files.m, or "" for no aerosol
%       wcModify         string array of "wc_modify" settings, e.g. "gg set 0.86"; "" for none
%
% OUTPUTS:
%   The text file.
%
% REFERENCES (publication details from memory unless a page is given: check before citing):
%   Buras, R., T. Dowling, and C. Emde, 2011: New secondary-scattering
%     correction in DISORT with increased efficiency for forward
%     scattering. J. Quant. Spectrosc. Radiat. Transfer, 112, 2028-2034.
%   Emde, C., and Coauthors, 2016: The libRadtran software package for
%     radiative transfer calculations (version 2.0.1). Geosci. Model
%     Dev., 9, 1647-1672.
%   Gasteiger, J., C. Emde, B. Mayer, R. Buras, S. A. Buehler, and O.
%     Lemke, 2014: Representative wavelengths absorption parameterization
%     applied to satellite channels and spectral bands. J. Quant.
%     Spectrosc. Radiat. Transfer, 148, 99-115.
%   Hu, Y. X., and K. Stamnes, 1993: An accurate parameterization of the
%     radiative properties of water clouds suitable for use in climate
%     models. J. Climate, 6, 728-742.
%   Kato, S., T. P. Ackerman, J. H. Mather, and E. E. Clothiaux, 1999: The
%     k-distribution method and correlated-k approximation for a shortwave
%     radiative transfer model. J. Quant. Spectrosc. Radiat. Transfer, 62,
%     109-121.
%   Stamnes, K., S.-C. Tsay, W. Wiscombe, and K. Jayaweera, 1988:
%     Numerically stable algorithm for discrete-ordinate-method radiative
%     transfer in multiple scattering and emitting layered media. Appl.
%     Opt., 27, 2502-2509.
%
% By Andrew John Buggee, with help from Claude
%%

function write_uvspec_input_file(inp_path, run)

% ----- band model and droplet optical properties -----
switch string(run.method)
    case "reptran_mie"
        bandModel = "reptran coarse";  dropletOptics = "mie interpolate";
    case "reptran_hu"
        bandModel = "reptran coarse";  dropletOptics = "hu";
    case "kato2_hu"
        bandModel = "kato2";           dropletOptics = "hu";
    otherwise
        error('write_uvspec_input_file:method', 'Unknown method "%s".', run.method);
end

lines = strings(0, 1);

% ----- where the data are, and the atmosphere -----
lines(end + 1) = "data_files_path " + run.dataPath;
lines(end + 1) = "atmosphere_file " + run.atmosphereFile;
lines(end + 1) = sprintf("mol_modify H2O %g MM", run.pwv_mm);          % scale the water vapor column

% ----- the sun and the spectral range -----
lines(end + 1) = "source solar";
lines(end + 1) = "mol_abs_param " + bandModel;
lines(end + 1) = sprintf("wavelength %g %g", run.wavelength_nm(1), run.wavelength_nm(2));
lines(end + 1) = sprintf("sza %.4f", run.sza_deg);

% ----- the solver -----
lines(end + 1) = "rte_solver disort";
lines(end + 1) = "disort_intcor off";                                  % see the header
lines(end + 1) = sprintf("number_of_streams %d", run.nStreams);
lines(end + 1) = "pseudospherical";

% ----- the surface -----
lines(end + 1) = sprintf("albedo %g", run.albedo);

% ----- aerosol -----
if strlength(run.aerosolListFile) > 0
    lines(end + 1) = "aerosol_default";                                % switches the aerosol on; the profile below replaces it
    lines(end + 1) = "aerosol_file explicit " + run.aerosolListFile;
end

% ----- cloud -----
if strlength(run.cloudFile) > 0
    lines(end + 1) = "wc_file 1D " + run.cloudFile;
    lines(end + 1) = "wc_properties " + dropletOptics;
    for mm = 1:numel(run.wcModify)
        if strlength(run.wcModify(mm)) > 0
            lines(end + 1) = "wc_modify " + run.wcModify(mm); %#ok<AGROW>
        end
    end
end

% ----- output: spectrally integrated irradiances at the surface -----
lines(end + 1) = "zout sur";
lines(end + 1) = "output_process sum";
lines(end + 1) = "output_user edir edn eup";
lines(end + 1) = "quiet";

fid = fopen(inp_path, 'w');
assert(fid > 0, 'Cannot open %s for writing.', inp_path);
fprintf(fid, '%s\n', lines);
fclose(fid);

end
