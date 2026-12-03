%% Read the spectrally integrated surface irradiances of one uvspec run
%
% DESCRIPTION:
%   Reads the single line that uvspec writes for the input made by
%   write_uvspec_input_file.m ("output_user edir edn eup" with
%   "output_process sum"): the direct, the diffuse downward and the diffuse
%   upward irradiance at the surface, each integrated over the spectral
%   range of the run.
%
%   UNITS. With "source solar" and no solar file named, the REPTRAN band
%   model returns mW m-2 and the Kato et al. (1999) model W m-2. I
%   established this from the numbers, not from the documentation: for the
%   same clear sky (sun at 45 degrees) the two give 732068 and 737.8
%   (direct plus diffuse; 2 Dec 2026). The results of this project are
%   ratios of two irradiances from the same model, so they do not depend
%   on the unit; the conversion here only makes the printed irradiances
%   readable.
%
% INPUTS:
%   out_file - the .OUT file of the run
%   method   - "reptran_mie", "reptran_hu" or "kato2_hu" (see write_uvspec_input_file.m)
%
% OUTPUTS:
%   down_Wm2    - downwelling irradiance at the surface, direct + diffuse (W m-2)
%   direct_Wm2  - its direct part (W m-2)
%   up_Wm2      - upwelling (reflected) irradiance at the surface (W m-2)
%   All NaN if the file is missing or does not hold three numbers.
%
% By Andrew John Buggee, with help from Claude
%%

function [down_Wm2, direct_Wm2, up_Wm2] = read_uvspec_broadband(out_file, method)

down_Wm2 = NaN;  direct_Wm2 = NaN;  up_Wm2 = NaN;

if ~isfile(out_file), return, end

values = sscanf(fileread(out_file), '%f');
if numel(values) ~= 3, return, end

if startsWith(string(method), "reptran")
    to_Wm2 = 1e-3;        % mW m-2 -> W m-2
else
    to_Wm2 = 1;
end

direct_Wm2 = to_Wm2 * values(1);
down_Wm2   = to_Wm2 * (values(1) + values(2));
up_Wm2     = to_Wm2 * values(3);

end
