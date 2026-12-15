%% Hourly in-cloud width of the FM-120 droplet spectra, by the in-cloud rule of hourly_fm120_in_cloud.m
%
% DESCRIPTION:
%   Averages the 5-min spectrum widths of read_fm120_spectra.m over each
%   clock hour [h, h + 1), using only the 5-min intervals in cloud, with
%   exactly the rule of hourly_fm120_in_cloud.m (ver2, Part 7): liquid water
%   content above CloudLwc_gm3, at least MinIntervals in-cloud intervals for
%   the hour to count, and a rain flag for any minute of the hour with rain
%   at the Mt. Soledad disdrometer. The hourly values can then be paired
%   with the Pier aerosol of the same hour, as ver2 does for the droplet
%   number.
%
% INPUTS:
%   F      - struct from read_fm120_spectra.m
%   t_hour - hour starts (datetime column, UTC, consecutive hours)
%   D      - 1-min timetable with the column rain_soledad
%   Optional name-value pairs: 'CloudLwc_gm3' (default 0.01), 'MinIntervals' (default 6)
%
% OUTPUTS:
%   C - hourly timetable: nd_cm3, lwc_gm3, eps, beta, k, r_e_um, n_intervals, rain
%       (the means are NaN where n_intervals < MinIntervals)
%
% By Andrew John Buggee, with help from Claude
%%

function C = hourly_fm120_dispersion(F, t_hour, D, varargin)

p = inputParser;
addParameter(p, 'CloudLwc_gm3', 0.01);
addParameter(p, 'MinIntervals', 6);
parse(p, varargin{:});
opt = p.Results;

t_hour = t_hour(:);
n_hours = numel(t_hour);
t = F.time;
if ~isempty(t_hour.TimeZone) && isempty(t.TimeZone)
    t.TimeZone = 'UTC';  t.TimeZone = t_hour.TimeZone;
end

% the hour that holds each 5-min interval, and the in-cloud intervals
hour_of_fm = floor(hours(t - t_hour(1)) + 1e-9) + 1;
in_cloud = F.lwc_gm3 > opt.CloudLwc_gm3 & isfinite(F.nd_cm3) & isfinite(F.eps) & isfinite(F.beta) & ...
           hour_of_fm >= 1 & hour_of_fm <= n_hours;
n_intervals = accumarray(hour_of_fm(in_cloud), 1, [n_hours 1]);
too_few = n_intervals < opt.MinIntervals;

hourly_mean = @(x) local_mean(x, hour_of_fm, in_cloud, n_intervals, too_few, n_hours);
nd_cm3  = hourly_mean(F.nd_cm3);
lwc_gm3 = hourly_mean(F.lwc_gm3);
eps_    = hourly_mean(F.eps);
beta    = hourly_mean(F.beta);
k       = hourly_mean(F.k);
r_e_um  = hourly_mean(F.r_e_um);

% rain at Mt. Soledad in any minute of the hour (NaN counts as no rain), as in hourly_fm120_in_cloud.m
hour_of_minute = floor(hours(D.time - t_hour(1)) + 1e-9) + 1;
in_grid = hour_of_minute >= 1 & hour_of_minute <= n_hours;
rain = accumarray(hour_of_minute(in_grid), double(D.rain_soledad(in_grid) == 1), [n_hours 1], @max) > 0;

C = timetable(t_hour, nd_cm3, lwc_gm3, eps_, beta, k, r_e_um, n_intervals, rain, ...
              'VariableNames', {'nd_cm3', 'lwc_gm3', 'eps', 'beta', 'k', 'r_e_um', 'n_intervals', 'rain'});
C.Properties.DimensionNames{1} = 'time';

end


function m = local_mean(x, hour_of_fm, in_cloud, n_intervals, too_few, n_hours)
% mean of x over the in-cloud intervals of each hour; NaN where too few
m = accumarray(hour_of_fm(in_cloud), x(in_cloud), [n_hours 1]) ./ n_intervals;
m(too_few) = NaN;
end
