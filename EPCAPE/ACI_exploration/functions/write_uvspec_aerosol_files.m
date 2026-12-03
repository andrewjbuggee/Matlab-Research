%% Write the aerosol layers that uvspec (libRadtran) reads with "aerosol_file explicit"
%
% DESCRIPTION:
%   The aerosol is described here as a sum of simple slabs. Each slab lies
%   between two heights and has
%     * an optical depth at 550 nm,
%     * an Angstrom exponent, which sets how the extinction changes with
%       wavelength:   extinction(lambda) proportional to (lambda / 550 nm)^(-angstrom),
%     * a single-scattering albedo and an asymmetry parameter, taken as the
%       same at every wavelength, with a Henyey-Greenstein phase function.
%   Inside a slab the extinction is uniform with height. Slabs may overlap
%   (for example a background aerosol from 0 to 2 km plus an extra layer
%   below cloud base).
%
%   uvspec wants one file per layer with the columns wavelength (nm),
%   extinction coefficient (km-1), single-scattering albedo and the
%   Legendre moments of the phase function, and a list file that names the
%   layer file for each height, from the top down (libRadtran user's guide,
%   option aerosol_file explicit). For a Henyey-Greenstein phase function
%   the moments are g^m, m = 0, 1, 2, ... (the convention of the example
%   file examples/AERO_085.LAYER).
%
%   HOW OVERLAPPING SLABS ARE MIXED (standard mixing rules, written here by me)
%   In a height interval covered by several slabs j,
%       extinction        = sum_j ext_j
%       single-scat. alb. = sum_j ext_j ssa_j / sum_j ext_j
%       moment m          = sum_j ext_j ssa_j g_j^m / sum_j ext_j ssa_j
%   that is, extinction adds, the albedo is weighted by extinction and the
%   phase function by scattering.
%
%   CHECK (run 2 Dec 2026): one slab of optical depth 0.10 between 0 and
%   2 km, sun at 45 degrees, 550 nm. The direct beam at the surface falls
%   from 1124.489 to 976.2468 (uvspec units), which is an optical depth of
%   -cos(45 deg) ln(976.2468 / 1124.489) = 0.0999.
%
% INPUTS:
%   slabs  - struct array with the fields
%              z_bottom_km, z_top_km   bottom and top of the slab (km above the surface)
%              aod550                  optical depth of the slab at 550 nm
%              angstrom                Angstrom exponent
%              ssa                     single-scattering albedo
%              g                       asymmetry parameter
%            Slabs with zero optical depth are ignored.
%   folder - where to write the files
%   tag    - start of the file names (no spaces)
%
% OUTPUTS:
%   list_file - full path of the list file to give to "aerosol_file explicit";
%               "" if no slab has any optical depth
%
% By Andrew John Buggee, with help from Claude
%%

function list_file = write_uvspec_aerosol_files(slabs, folder, tag)

% wavelengths at which the properties are tabulated (nm). uvspec
% interpolates between them; the power law in wavelength is smooth, so a
% coarse grid is enough.
wl_nm = [250 300 350 400 450 500 550 600 700 800 1000 1250 1600 2000 2500 3000 4000]';

% number of Legendre moments written (0 ... n_moments - 1). More than the
% number of streams of the solver, as the user's guide advises.
n_moments = 64;

% ----- keep the slabs that hold aerosol -----
slabs = slabs([slabs.aod550] > 0);
if isempty(slabs)
    list_file = "";
    return
end

% ----- the heights where anything changes -----
levels_km = unique([0, [slabs.z_bottom_km], [slabs.z_top_km]]);       % ascending
n_intervals = numel(levels_km) - 1;

% extinction of each slab at each wavelength (km-1): n_wavelengths x n_slabs
ext_slab = zeros(numel(wl_nm), numel(slabs));
for jj = 1:numel(slabs)
    ext550_km = slabs(jj).aod550 / (slabs(jj).z_top_km - slabs(jj).z_bottom_km);
    ext_slab(:, jj) = ext550_km * (wl_nm / 550) .^ (-slabs(jj).angstrom);
end

orders = 0:(n_moments - 1);
layer_files = strings(n_intervals, 1);

for ii = 1:n_intervals

    % slabs that cover this height interval
    covers = [slabs.z_bottom_km] <= levels_km(ii) + 1e-9 & [slabs.z_top_km] >= levels_km(ii + 1) - 1e-9;

    ext = sum(ext_slab(:, covers), 2);                                  % km-1
    sca = ext_slab(:, covers) * [slabs(covers).ssa]';                   % scattering coefficient, km-1

    ssa = ones(size(ext));
    ssa(ext > 0) = sca(ext > 0) ./ ext(ext > 0);

    % moments of the mixture: weighted by the scattering of each slab
    moments = zeros(numel(wl_nm), n_moments);
    moments(:, 1) = 1;
    if any(covers)
        g_powers = ([slabs(covers).g]') .^ orders;                      % n_covering x n_moments
        weights  = ext_slab(:, covers) .* [slabs(covers).ssa];          % n_wavelengths x n_covering
        moments  = (weights * g_powers) ./ sum(weights, 2);
    end

    layer_files(ii) = fullfile(folder, sprintf('%s_layer%02d.dat', tag, ii));
    fid = fopen(layer_files(ii), 'w');
    assert(fid > 0, 'Cannot open %s for writing.', layer_files(ii));
    fprintf(fid, '# Aerosol between %.4f and %.4f km. Columns: wavelength (nm), extinction (km-1), single-scattering albedo, Legendre moments 0, 1, 2, ...\n', ...
        levels_km(ii), levels_km(ii + 1));
    for ww = 1:numel(wl_nm)
        fprintf(fid, '%8.1f %.6e %.6f', wl_nm(ww), ext(ww), ssa(ww));
        fprintf(fid, ' %.6f', moments(ww, :));
        fprintf(fid, '\n');
    end
    fclose(fid);

end

% ----- the list file: from the top down; the top line only marks where the aerosol ends -----
list_file = string(fullfile(folder, sprintf('%s_list.dat', tag)));
fid = fopen(list_file, 'w');
assert(fid > 0, 'Cannot open %s for writing.', list_file);
fprintf(fid, '# z (km)   file with the optical properties of the layer that starts at z\n');
fprintf(fid, '%10.6f NULL\n', levels_km(end));
for ii = n_intervals:-1:1
    fprintf(fid, '%10.6f %s\n', levels_km(ii), layer_files(ii));
end
fclose(fid);

end
