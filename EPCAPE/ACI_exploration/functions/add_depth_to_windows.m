%% The cloud depth of the chosen source for another set of windows
%
% DESCRIPTION:
%   Part 10 of ver2 builds its scenes again with other windows or filters
%   (60-min scenes, scenes without the overcast filter). With the optional
%   adiabaticity term those need a cloud depth from the same source as the main
%   scene table W. "radar_ceilometer" and "sonde_rh" have a depth every minute
%   (D.depth_m), which is averaged; "sonde_launch" has one per launch, which is
%   matched to the windows (launch_depth_on_windows.m).
%
% INPUTS:
%   Wx    - scene table (build_scene_windows.m)
%   D     - 1-min timetable with depth_m (add_cloud_depth_adiabaticity.m)
%   pass  - logical column, the passing minutes of Wx
%   SND   - table of launches (third output of add_cloud_depth_adiabaticity.m)
%   S     - settings of Wx: depthSource, averageWindow_min, minCoverage,
%           sondeRh_pct, sondeMaxGap_min, sondeCrossDelay_min
%
% OUTPUTS:
%   Wx    - with the column depth_m (m; NaN without a depth)
%
% By Andrew John Buggee, with help from Claude
%%

function Wx = add_depth_to_windows(Wx, D, pass, SND, S)

if S.depthSource == "sonde_launch"
    L = launch_depth_on_windows(Wx.time, S.averageWindow_min, SND, S.sondeRh_pct, S.sondeMaxGap_min, S.sondeCrossDelay_min);
    Wx.depth_m = L.depth_m;
else
    Wx = add_window_means(Wx, D, pass, "depth_m", S);
end

end
