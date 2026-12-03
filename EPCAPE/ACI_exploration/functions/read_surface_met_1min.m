%% Read the Scripps Pier surface meteorology (ARM MET) onto the 1-min grid and compute the LCL
%
% DESCRIPTION:
%   Reads the 1-min surface air temperature, relative humidity, pressure
%   and wind from the ARM surface meteorological station at the Scripps
%   Pier (datastream epcmetM1.b1, merged into one campaign file by the
%   Python project's combine_product.py, product "met_M1"), places them on
%   the 1-min analysis grid, and adds the height of the lifting
%   condensation level (lcl_height_m.m).
%
%   The LCL is what the coupled / decoupled test needs: Dedrick et al.
%   (2026) call a low cloud "coupled to the marine boundary layer" when its
%   base is within 150 m of the LCL, following Jones et al. (2011).
%
%   QC: a sample is kept when its ARM QC word is 0 (no test failed). The
%   QC variables qc_temp_mean, qc_rh_mean and qc_atmos_pressure are used if
%   they are in the file.
%
% INPUTS:
%   file  - path to met_M1_<start>_<end>.nc
%   t_min - the 1-min grid (datetime column, minute starts, UTC)
%
% OUTPUTS:
%   met - table with one row per grid minute:
%       temp_degC     surface air temperature (deg C)
%       rh_pct        relative humidity (%)
%       pres_kPa      surface pressure (kPa)
%       wspd_ms       vector-mean wind speed (m s-1; NaN if not in the file)
%       wdir_deg      vector-mean wind direction (degrees from north; NaN if not in the file)
%       lcl_m         lifting condensation level above the station (m)
%
% REFERENCES:
%   ARM surface meteorological instrumentation (MET), datastream
%     epcmetM1.b1, ARM Mobile Facility (EPC) M1, Scripps Pier. Cite with the
%     DOI on its ARM Data Discovery page (I have not looked it up).
%   Jones, C. R., C. S. Bretherton, and D. Leon, 2011: Atmos. Chem. Phys.,
%     11, 7143-7153, doi:10.5194/acp-11-7143-2011.
%   Dedrick, J. L., and coauthors, 2026: J. Atmos. Sci., 83, 1061-1082,
%     doi:10.1175/JAS-D-26-0004.1.
%
% By Andrew John Buggee, with help from Claude
%%

function met = read_surface_met_1min(file, t_min)


% -------------------------------------------------------------------
% ------------------------- Check the inputs ------------------------
% -------------------------------------------------------------------

if ~isfile(file)
    error([newline, 'read_surface_met_1min: file not found: %s', newline, ...
        'Download it with the Python project:', newline, ...
        '   python download_data/download_arm.py met_M1', newline, ...
        '   python download_data/combine_product.py met_M1', newline], file);
end

units = string(ncreadatt(file, 'time', 'units'));
if ~startsWith(units, "seconds since 1970-01-01")
    error([newline, 'read_surface_met_1min: unexpected time units "%s"', newline], units);
end



% -------------------------------------------------------------------
% --------------------------- Read the file -------------------------
% -------------------------------------------------------------------

t = datetime(double(ncread(file, 'time')), 'ConvertFrom', 'posixtime');     % UTC, minute starts
t = t(:);

% names in the file -> names used here (with units)
file_names = ["temp_mean" "rh_mean" "atmos_pressure" "wspd_vec_mean" "wdir_vec_mean"];
out_names  = ["temp_degC" "rh_pct"  "pres_kPa"       "wspd_ms"       "wdir_deg"];

info = ncinfo(file);
vars_in_file = string({info.Variables.Name});



% -------------------------------------------------------------------
% ------------------ Place each variable on the grid ----------------
% -------------------------------------------------------------------

% grid row of each sample (MET is already 1-min, so at most one per row)
n_min = numel(t_min);
row = floor(seconds(t - t_min(1)) / 60 + 1e-9) + 1;
in_grid = row >= 1 & row <= n_min;

met = table();

for vv = 1:numel(file_names)

    x_grid = nan(n_min, 1);

    if ismember(file_names(vv), vars_in_file)

        x = double(ncread(file, file_names(vv)));

        % keep QC = 0 samples only, if the file carries the QC variable
        ok = isfinite(x) & in_grid;
        qc_name = "qc_" + file_names(vv);
        if ismember(qc_name, vars_in_file)
            ok = ok & double(ncread(file, qc_name)) == 0;
        end

        x_grid(row(ok)) = x(ok);

    end

    met.(out_names(vv)) = x_grid;

end



% -------------------------------------------------------------------
% --------------------- Lifting condensation level ------------------
% -------------------------------------------------------------------

met.lcl_m = lcl_height_m(met.temp_degC, met.rh_pct);


end
