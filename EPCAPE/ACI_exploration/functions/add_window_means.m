%% Add window means of more 1-min variables to the scene table, with the rule of build_scene_windows.m
%
% DESCRIPTION:
%   build_scene_windows.m averages a fixed list of 1-min variables over the
%   cloud-scene minutes of each window. This function averages any other
%   1-min column of D in exactly the same way, so that a new data set (here
%   MICROBASE) describes the same minutes as the rest of the scene table:
%
%     * only the minutes that pass every filter count (pass == true);
%     * the window mean is the mean of those passing minutes that have a
%       value (window_mean.m);
%     * the window value is kept only if at least S.minCoverage of the
%       window's passing minutes (W.n_pass) have a value.
%
%   The windows are matched to the rows of W by their start time.
%
% INPUTS:
%   W     - scene table from build_scene_windows.m (needs W.time, W.n_pass)
%   D     - the 1-min timetable the scenes were built from
%   pass  - logical column, the cloud-scene minutes (find_cloud_scenes.m)
%   names - string array: the columns of D to average. The column of W has
%           the same name.
%   S     - settings struct with averageWindow_min and minCoverage
%
% OUTPUTS:
%   W - the input table with one more column per name
%
% DEPENDENCIES: EPCAPE/SW_transmittance (window_mean.m)
%
% By Andrew John Buggee, with help from Claude
%%

function W = add_window_means(W, D, pass, names, S)


if numel(pass) ~= height(D)
    error([newline, 'add_window_means: pass must have one element per row of D', newline]);
end

for vv = 1:numel(names)

    name = names(vv);
    if ~ismember(name, string(D.Properties.VariableNames))
        error([newline, 'add_window_means: D has no column "%s"', newline], name);
    end

    x = double(D.(name));
    x(~pass) = NaN;                                     % only the passing minutes count

    [t_win, x_win, n_val] = window_mean(D.time, x, S.averageWindow_min);

    % place the windows on the rows of W
    [found, loc] = ismember(W.time, t_win);
    col = nan(height(W), 1);
    col(found) = x_win(loc(found));
    n_with_value = zeros(height(W), 1);
    n_with_value(found) = n_val(loc(found));

    % too few of the passing minutes have a value: no window value
    col(n_with_value < S.minCoverage * W.n_pass) = NaN;

    W.(name) = col;

end


end
