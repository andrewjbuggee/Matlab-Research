%% Error of the liquid water path, read off where it must be zero: half-hours without cloud
%
% DESCRIPTION:
%   With no cloud overhead the true liquid water path is zero, so the values
%   that the MWRRET v2 retrieval still reports are its error. This function
%   averages them over windows as long as the cloud scenes, so that the
%   result is the error of a SCENE MEAN, not of a single sample. (My function
%   mwr_clear_sky_lwp.m summarizes the single samples.)
%
%   A minute is used when
%     * the retrieval passes its quality control (qc_phys_lwp = 0 and
%       phys_qc_flag = 0) and its own clearsky_flag says clear;
%     * the Pier ceilometer saw no cloud within +/- 30 minutes;
%     * the value is smaller than 100 g m-2 in size (a larger one means that
%       a cloud was there after all).
%
%   What this can and cannot tell: it is the error of the retrieval in clear
%   air. Under cloud the error may be larger, because the absorption of
%   supercooled or warm water is itself uncertain. So it is a lower limit for
%   the error of a cloud scene (my inference).
%
% INPUTS:
%   mwrret_file  - processed MWRRET v2 netCDF file (variables phys_lwp,
%                  qc_phys_lwp, phys_qc_flag, clearsky_flag)
%   D            - 1-min timetable with pier_cloud_frac
%   window_min   - length of the windows (min), e.g. 30
%   min_minutes  - fewest clear minutes for a window to count, e.g. 25
%   utc_offset_h - local standard time - UTC (h), for the split into days
%
% OUTPUTS:
%   E - struct: n_windows, mean_gm2, median_gm2, sd_gm2 of the window means,
%       sd_between_days_gm2 (of the daily means) and sd_within_days_gm2
%       (about the daily mean)
%
% DEPENDENCIES: nc_time_utc.m, EPCAPE/SW_transmittance (window_mean.m)
%
% By Andrew John Buggee, with help from Claude
%%

function E = lwp_error_clear_sky(mwrret_file, D, window_min, min_minutes, utc_offset_h)

% ----- the samples that pass the quality control, as 1-min means on the grid of D -----
lwp_gm2 = double(ncread(mwrret_file, 'phys_lwp'));
passed  = double(ncread(mwrret_file, 'qc_phys_lwp')) == 0 & double(ncread(mwrret_file, 'phys_qc_flag')) == 0;
clear_flag = double(ncread(mwrret_file, 'clearsky_flag'));
time = nc_time_utc(mwrret_file, 'time', D.time);

row = floor(minutes(time - D.time(1)) + 1e-9) + 1;                    % minute of D that holds each sample
on_grid = row >= 1 & row <= height(D);
n_min = height(D);

ok = on_grid & passed & isfinite(lwp_gm2);
lwp_1min = accumarray(row(ok), lwp_gm2(ok), [n_min 1], @mean, NaN);
clear_1min = accumarray(row(on_grid), clear_flag(on_grid), [n_min 1], @min, NaN) == 1;        % every sample of the minute


% ----- no cloud overhead within +/- 30 minutes -----
no_cloud_near = movmax(D.pier_cloud_frac, [30 30], 'omitnan') == 0 & movsum(isfinite(D.pier_cloud_frac), [30 30]) >= 30;

lwp_1min(~(clear_1min & no_cloud_near & abs(lwp_1min) < 100)) = NaN;


% ----- means over windows, and their spread -----
[window_start, window_lwp] = window_mean(D.time, lwp_1min, window_min, min_minutes);
used = isfinite(window_lwp);
x = window_lwp(used);

local_day = dateshift(window_start(used) + hours(utc_offset_h), 'start', 'day');
[~, ~, day_index] = unique(local_day);
day_mean = accumarray(day_index, x, [], @mean);

E.n_windows           = numel(x);
E.mean_gm2            = mean(x);
E.median_gm2          = median(x);
E.sd_gm2              = std(x);
E.sd_between_days_gm2 = std(day_mean);
E.sd_within_days_gm2  = std(x - day_mean(day_index));

end
