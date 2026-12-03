%% Hourly in-cloud droplet number, liquid water content and droplet size from the FM-120 at Mt. Soledad
%
% DESCRIPTION:
%   The FM-120 fog monitor at Mt. Soledad (250 m above sea level) counts
%   and sizes cloud droplets directly, whenever the summit is inside cloud.
%   It is the only cloud measurement in this analysis that does not come
%   from transmitted sunlight, so it tests the first link of the aerosol-
%   cloud chain (aerosol -> droplet number and size) independently of the
%   radiation, by day and by night.
%
%   This function averages the 5-min FM-120 record over each clock hour
%   [h, h + 1), using only the 5-min intervals that are in cloud (liquid
%   water content above a threshold), and flags the hours with rain.
%
% INPUTS:
%   fm     - FM-120 struct from read_fm120_daily_files.m: time (UTC, 5-min),
%            nd_cm3, lwc_gm3, ed_um (effective diameter, micrometers)
%   t_hour - hour starts (datetime column, UTC, consecutive hours)
%   D      - 1-min timetable with the column rain_soledad (1 = rain at the
%            Mt. Soledad disdrometer in that minute)
%
%   Optional name-value pairs:
%   'CloudLwc_gm3'   in-cloud threshold on liquid water content, g m-3
%                    (default 0.01, the threshold of Dedrick et al. 2026,
%                    supplement Text S7)
%   'MinIntervals'   fewest in-cloud 5-min intervals for an hour to count
%                    (default 6, i.e. half of the hour)
%
% OUTPUTS:
%   C - hourly timetable (row time = hour start, UTC):
%       nd_cm3       mean in-cloud droplet number concentration, cm-3
%       lwc_gm3      mean in-cloud liquid water content, g m-3
%       ed_um        mean in-cloud effective diameter, micrometers
%       n_intervals  number of in-cloud 5-min intervals behind the hour
%       rain         true if any minute of the hour had rain at Mt. Soledad
%     The three means are NaN where n_intervals < MinIntervals.
%
% REFERENCES:
%   Dedrick, J. L., and coauthors, 2026: J. Atmos. Sci., 83, 1061-1082,
%     doi:10.1175/JAS-D-26-0004.1 (supplement Text S7).
%
% By Andrew John Buggee, with help from Claude
%%

function C = hourly_fm120_in_cloud(fm, t_hour, D, varargin)


% -------------------------------------------------------------------
% ------------------------- Parse the inputs ------------------------
% -------------------------------------------------------------------

p = inputParser;
p.FunctionName = 'hourly_fm120_in_cloud';
addParameter(p, 'CloudLwc_gm3', 0.01, @(x) isnumeric(x) && isscalar(x) && x >= 0);
addParameter(p, 'MinIntervals', 6, @(x) isnumeric(x) && isscalar(x) && x >= 1);
parse(p, varargin{:});
opt = p.Results;

t_hour = t_hour(:);
n_hours = numel(t_hour);



% -------------------------------------------------------------------
% ----------------- In-cloud FM-120 means of each hour --------------
% -------------------------------------------------------------------

% the hour [h, h + 1) that holds each 5-min interval (hour 1 = t_hour(1))
hour_of_fm = floor(hours(fm.time - t_hour(1)) + 1e-9) + 1;

in_cloud = fm.lwc_gm3 > opt.CloudLwc_gm3 & isfinite(fm.nd_cm3) & isfinite(fm.ed_um) & ...
           hour_of_fm >= 1 & hour_of_fm <= n_hours;

n_intervals = accumarray(hour_of_fm(in_cloud), 1, [n_hours 1]);

nd_cm3  = accumarray(hour_of_fm(in_cloud), fm.nd_cm3(in_cloud),  [n_hours 1]) ./ n_intervals;
lwc_gm3 = accumarray(hour_of_fm(in_cloud), fm.lwc_gm3(in_cloud), [n_hours 1]) ./ n_intervals;
ed_um   = accumarray(hour_of_fm(in_cloud), fm.ed_um(in_cloud),   [n_hours 1]) ./ n_intervals;

% too few in-cloud intervals: the hour has no value
too_few = n_intervals < opt.MinIntervals;
nd_cm3(too_few)  = NaN;
lwc_gm3(too_few) = NaN;
ed_um(too_few)   = NaN;



% -------------------------------------------------------------------
% ------------------------ Rain in each hour ------------------------
% -------------------------------------------------------------------

hour_of_minute = floor(hours(D.time - t_hour(1)) + 1e-9) + 1;
in_grid = hour_of_minute >= 1 & hour_of_minute <= n_hours;

rainy_minute = D.rain_soledad == 1;                    % NaN (no data) counts as no rain
rain = accumarray(hour_of_minute(in_grid), double(rainy_minute(in_grid)), [n_hours 1], @max) > 0;



% -------------------------------------------------------------------
% ------------------------------ Output -----------------------------
% -------------------------------------------------------------------

C = timetable(t_hour, nd_cm3, lwc_gm3, ed_um, n_intervals, rain);
C.Properties.DimensionNames{1} = 'time';


end
