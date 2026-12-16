%% Write a sounding as the atmosphere file of uvspec (libRadtran), with trace gases from a standard profile
%
% DESCRIPTION:
%   uvspec's atmosphere_file holds, from the top down, the height (km),
%   pressure (hPa), temperature (K) and the number densities (cm-3) of air,
%   O3, O2, H2O, CO2 and NO2. This function fills it as follows:
%
%     * Temperature, pressure and water vapor come from the sounding. Number
%       densities follow from the ideal gas law, n = p / (k_B T).
%     * Above the top of the sounding, every column is taken from the
%       standard profile template_file (one of libRadtran's AFGL files).
%     * O3, O2 and NO2 keep the mixing ratio of the standard profile at the
%       same height; CO2 is set to a constant mixing ratio.
%
%   The combination is mine; the file format is described in the libRadtran
%   user's guide (atmosphere_file).
%
% INPUTS:
%   snd           - struct with z_m, p_hPa, temp_K, e_hPa from the surface up
%                   (read_sonde_profile.m or low_cloud_sounding.m)
%   template_file - standard atmosphere, e.g. .../data/atmmod/afglms.dat
%                   (midlatitude summer, Anderson et al. 1986, AFGL-TR-86-0110)
%   co2_ppm       - CO2 volume mixing ratio (ppm)
%   out_file      - the file to write
%
% By Andrew John Buggee, with help from Claude
%%

function write_uvspec_atmosphere_file(snd, template_file, co2_ppm, out_file)

kB_JK = 1.380649e-23;                                  % Boltzmann constant (J K-1)

% ----- the standard profile, turned so that it starts at the surface -----
% columns: z(km) p(mb) T(K) air o3 o2 h2o co2 no2 (number densities in cm-3)
std_atm = flipud(readmatrix(template_file, 'FileType', 'text', 'CommentStyle', '#'));
std_atm = std_atm(:, 1:9);

% ----- the sounding on a thinned grid: 30 m steps up to 3 km, 250 m above that -----
% (an ascent has thousands of samples, far more than the calculation needs)
[z_unique, keep] = unique(snd.z_m);
top_m = z_unique(end);
if numel(z_unique) > 400
    z_m = unique([0:30:min(3000, top_m), 3250:250:top_m])';
else
    z_m = z_unique;
end
temp_K = interp1(z_unique, snd.temp_K(keep), z_m);
e_hPa  = interp1(z_unique, snd.e_hPa(keep), z_m);
p_hPa  = exp(interp1(z_unique, log(snd.p_hPa(keep)), z_m));        % pressure: linear in the logarithm

% ----- continue with the standard profile, starting 0.5 km above the sounding -----
above = std_atm(:, 1) * 1000 > z_m(end) + 500;
z_km    = [z_m / 1000; std_atm(above, 1)];
temp_K  = [temp_K;     std_atm(above, 3)];
p_hPa   = [p_hPa;      std_atm(above, 2)];
p_hPa   = cummin(p_hPa);                                           % never rising with height at the seam

% ----- number densities (cm-3) -----
number_density = @(pres_hPa, T_K) 100 * pres_hPa ./ (kB_JK * T_K) * 1e-6;
air = number_density(p_hPa, temp_K);
h2o = [number_density(e_hPa, temp_K(1:numel(z_m))); std_atm(above, 7)];

% mixing ratio of a trace gas of the standard profile, interpolated in the logarithm
mixing = @(column) exp(interp1(std_atm(:, 1), log(max(std_atm(:, column) ./ std_atm(:, 4), 1e-30)), z_km, 'linear', 'extrap'));
o3  = mixing(5) .* air;
o2  = mixing(6) .* air;
no2 = mixing(9) .* air;
co2 = co2_ppm * 1e-6 * air;

% ----- write, from the top down -----
table_out = flipud([z_km, p_hPa, temp_K, air, o3, o2, h2o, co2, no2]);

fid = fopen(out_file, 'w');
assert(fid > 0, 'Cannot open %s for writing.', out_file);
closeFile = onCleanup(@() fclose(fid));
fprintf(fid, '# z(km) p(mb) T(K) air(cm-3) o3(cm-3) o2(cm-3) h2o(cm-3) co2(cm-3) no2(cm-3)\n');
fprintf(fid, '%10.5f %12.5e %9.3f %12.5e %12.5e %12.5e %12.5e %12.5e %12.5e\n', table_out');

end
