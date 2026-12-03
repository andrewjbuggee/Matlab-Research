%% Write the liquid-cloud profile file that uvspec (libRadtran) reads with "wc_file 1D"
%
% DESCRIPTION:
%   uvspec reads a water cloud from a text file with three columns: height
%   (km), liquid water content (g m-3) and effective radius (um), ordered
%   from the top down. The values on a line apply to the LAYER that starts
%   at that height and reaches up to the height on the line above, so the
%   first line gives only the cloud top and carries zeros (libRadtran
%   user's guide, section on water clouds, with the example file it prints
%   there).
%
%   CHECK (run 2 Dec 2026): for the 20-layer reference cloud (LWP 70 g m-2)
%   uvspec's verbose output reports "total column wc = 6.999961e-02 kg/m2",
%   which confirms that the lines are read as layers.
%
% INPUTS:
%   cloud     - struct from adiabatic_cloud_profile.m (fields z_km, lwc_gm3, re_um)
%   file_path - the file to write
%
% OUTPUTS:
%   The text file.
%
% REFERENCES:
%   Mayer, B., A. Kylling, C. Emde, R. Buras, U. Hamann, J. Gasteiger, and
%     B. Richter: libRadtran user's guide (the copy in doc/libRadtran.pdf
%     of libRadtran 2.0.6).
%
% By Andrew John Buggee, with help from Claude
%%

function write_uvspec_cloud_file(cloud, file_path)

fid = fopen(file_path, 'w');
assert(fid > 0, 'Cannot open %s for writing.', file_path);
closeFile = onCleanup(@() fclose(fid));

fprintf(fid, '# Liquid cloud for uvspec. Each line: the bottom of a layer and the values of that layer.\n');
fprintf(fid, '#     z (km)   LWC (g m-3)   r_eff (um)\n');

% the cloud top: nothing above it
fprintf(fid, '%12.6f %12.6f %10.4f\n', cloud.z_km(end), 0, 0);

% the layers, from the top one down to the bottom one
for ii = numel(cloud.lwc_gm3):-1:1
    fprintf(fid, '%12.6f %12.6f %10.4f\n', cloud.z_km(ii), cloud.lwc_gm3(ii), cloud.re_um(ii));
end

end
