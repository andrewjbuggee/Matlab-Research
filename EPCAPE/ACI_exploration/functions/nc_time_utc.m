%% Read a CF-style time variable of a netCDF file as datetime (UTC), matched to the time zone of a grid
%
% DESCRIPTION:
%   ARM files store time as a number of seconds (or minutes, hours, days)
%   "since" an epoch written in the units attribute, for example
%   'seconds since 1970-01-01 00:00:00 0:00' or 'seconds since 2023-06-22'.
%   This function parses that attribute, adds the stored numbers to the
%   epoch, and returns datetimes whose clock reads UTC. If a reference grid
%   with a time zone is given, the result is converted to that zone so the
%   two can be compared directly.
%
% INPUTS:
%   file     - netCDF file (string)
%   var      - name of the time variable (usually 'time')
%   t_ref    - (optional) datetime whose TimeZone the result should carry
%
% OUTPUTS:
%   t - datetime column
%
% By Andrew John Buggee, with help from Claude
%%

function t = nc_time_utc(file, var, t_ref)

units = ncreadatt(file, var, 'units');
tok = regexp(units, '^\s*(seconds|minutes|hours|days) since (\d{4}-\d{2}-\d{2})(?:[ T](\d{1,2}:\d{2}:\d{2}))?', ...
             'tokens', 'once');
if isempty(tok)
    error([newline, 'nc_time_utc: cannot parse the units "%s" of %s in %s', newline], units, var, file);
end

epoch = datetime(tok{2}, 'InputFormat', 'yyyy-MM-dd');
if numel(tok) >= 3 && ~isempty(tok{3})
    epoch = epoch + duration(tok{3}, 'InputFormat', 'hh:mm:ss');
end

v = double(ncread(file, var));
v = v(:);
switch tok{1}
    case 'seconds', t = epoch + seconds(v);
    case 'minutes', t = epoch + minutes(v);
    case 'hours',   t = epoch + hours(v);
    case 'days',    t = epoch + days(v);
end

% the clock reads UTC; give it the time zone of the reference grid if it has one
if nargin >= 3 && ~isempty(t_ref.TimeZone)
    t.TimeZone = 'UTC';
    t.TimeZone = t_ref.TimeZone;
end

end
