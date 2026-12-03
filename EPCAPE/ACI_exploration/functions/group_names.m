%% Names and colors for ordered, equal-count groups (thirds, quarters, ...)
%
% DESCRIPTION:
%   Returns a short name for each of n_groups ordered groups ("lowest",
%   "middle", "highest" for thirds; "1 (lowest)" ... "n (highest)"
%   otherwise), the name of the split ("third", "quarter", "fifth",
%   "group"), and one color per group on a light-to-dark ramp, so that the
%   figures work for any number of groups.
%
% INPUTS:
%   n_groups - number of groups (>= 2)
%   style    - struct from aci_plot_style.m (uses color.ordinal3)
%
% OUTPUTS:
%   names      - (1 x n_groups) string array
%   split_name - "third", "quarter", "fifth" or "group"
%   colors     - (n_groups x 3) RGB, light (lowest) to dark (highest)
%
% By Andrew John Buggee, with help from Claude
%%

function [names, split_name, colors] = group_names(n_groups, style)

if n_groups == 3
    names = ["lowest" "middle" "highest"];
else
    names = string(1:n_groups);
    names(1)   = names(1) + " (lowest)";
    names(end) = names(end) + " (highest)";
end

switch n_groups
    case 3
        split_name = "third";
    case 4
        split_name = "quarter";
    case 5
        split_name = "fifth";
    otherwise
        split_name = "group";
end

% interpolate the three anchor colors (light, medium, dark) to n_groups colors
anchors = style.color.ordinal3;
colors = interp1(linspace(0, 1, size(anchors, 1)), anchors, linspace(0, 1, n_groups));

end
