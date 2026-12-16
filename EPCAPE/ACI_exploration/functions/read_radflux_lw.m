%% Read the longwave fields of the ARM RADFLUX product (Scripps Pier, M1)
%
% DESCRIPTION:
%   The longwave companion of read_radflux_sw.m (EPCAPE/SW_transmittance).
%   It reads, from the same combined file,
%     downwelling_longwave           broadband LW down measured by the
%                                    pyrgeometer (W m-2), a 1-min mean
%     clearsky_downwelling_longwave  an ESTIMATE of what the pyrgeometer
%                                    would have measured without cloud (W m-2)
%     clearsky_status                0 = not clear, 1 = the shortwave method
%                                    found clear sky, 2 = the longwave method
%                                    found clear sky, 3 = the longwave limit
%                                    test found clear sky, 9 = the estimate
%                                    exceeded the measurement and was set
%                                    equal to it
%
%   HOW THE CLEAR-SKY LONGWAVE IS MADE (Riihimaki et al. 2019, Secs.
%   4.3-4.4, after Long and Turner 2008). It is a Brutsaert (1975) type
%   formula, emissivity(e, T) x sigma T^4 with the vapor pressure e and the
%   temperature T of the surface air. Its leading coefficient is fitted in
%   periods found to be clear and interpolated in time through the cloudy
%   ones. Under cloud it is therefore an estimate from surface air, not a
%   measurement: it cannot know about dry or moist air aloft. The report
%   quotes about 80 % of the estimates within 4 W m-2 of clear-sky
%   measurements, and within 8 W m-2 of radiative transfer under cloud.
%
%   QUALITY CONTROL. As in read_radflux_sw.m, a sample is kept only if its
%   qc_ value is exactly 0. Some of the longwave tests compare LW down with
%   the temperature of the air and with LW up. The clear-sky estimate has
%   no QC field.
%
%   TIME STAMPS. The file stamps the END of each 1-min mean. rad.time is
%   the START of the minute, as in read_radflux_sw.m.
%
% INPUTS:
%   radflux_file - path of the combined RADFLUX netCDF file, e.g.
%                  .../data/processed/radflux_M1_20230215_20240214.nc
%
% OUTPUTS:
%   rad - struct of column vectors (one element per 1-min sample)
%       time             start of each minute (datetime, UTC)
%       lw_Wm2           measured LW down, QC = 0 only (W m-2; NaN otherwise)
%       lw_clear_Wm2     clear-sky estimate of LW down (W m-2)
%       clearsky_status  the status flag described above
%       qc_info          struct: n samples, n finite, n kept after QC = 0
%
% REFERENCES:
%   Riihimaki, L. D., K. L. Gaustad, and C. N. Long, 2019: Radiative Flux
%     Analysis (RADFLUXANAL) Value-Added Product: Retrieval of Clear-Sky
%     Broadband Radiative Fluxes and Other Derived Values. DOE ARM,
%     DOE/SC-ARM-TR-228. (Secs. 4.3-4.4 read)
%   Long, C. N., and D. D. Turner, 2008: A method for continuous estimation
%     of clear-sky downwelling longwave radiative flux developed using ARM
%     surface measurements. J. Geophys. Res., 113, D18206,
%     doi:10.1029/2008JD009936. (known through the report above)
%   Brutsaert, W., 1975: On a derivable formula for long-wave radiation from
%     clear skies. Water Resour. Res., 11, 742-744. (known through the report
%     above; publication details from memory)
%   Data: epcradflux1longM1.c2, doi:10.5439/1395157 (the DOI in the file).
%
% By Andrew John Buggee, with help from Claude
%%

function rad = read_radflux_lw(radflux_file)


% -------------------------------------------------------------------
% ----------------------------- Time --------------------------------
% -------------------------------------------------------------------

units = string(ncreadatt(radflux_file, 'time', 'units'));
if ~startsWith(units, "seconds since 1970-01-01")
    error([newline, 'read_radflux_lw: unexpected time units "%s" in %s', newline], units, radflux_file);
end

time_end = datetime(double(ncread(radflux_file, 'time')), 'ConvertFrom', 'posixtime');
rad.time = time_end(:) - seconds(60);                  % start of each 1-min averaging interval



% -------------------------------------------------------------------
% ----------- Measured LW down, best-quality samples only -----------
% -------------------------------------------------------------------

lw = double(ncread(radflux_file, 'downwelling_longwave'));
qc = double(ncread(radflux_file, 'qc_downwelling_longwave'));
n_finite = nnz(isfinite(lw));

lw(qc ~= 0) = NaN;                                     % keep QC == 0 only (passed every test)
rad.lw_Wm2 = lw(:);

rad.qc_info = struct('variable', 'downwelling_longwave', 'n', numel(lw), ...
                     'n_finite', n_finite, 'n_kept', nnz(isfinite(lw)));



% -------------------------------------------------------------------
% ---------- Clear-sky estimate and the clear-sky status ------------
% -------------------------------------------------------------------

lw_clear = double(ncread(radflux_file, 'clearsky_downwelling_longwave'));
rad.lw_clear_Wm2 = lw_clear(:);

status = double(ncread(radflux_file, 'clearsky_status'));
rad.clearsky_status = status(:);


end
