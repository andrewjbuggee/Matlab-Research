%% One panel description for plot_re_scatter_grid.m, from name-value pairs (with defaults)
%
% DESCRIPTION:
%   plot_re_scatter_grid.m takes a struct array of panels, and a struct
%   array needs every element to have the same fields in the same order.
%   This function returns a panel struct with every field, set to its
%   default unless given, so that panels can be built one at a time and
%   concatenated: panels(k) = scatter_panel('x', ..., 'y', ...).
%
% INPUTS (name-value pairs; see plot_re_scatter_grid.m for their meaning):
%   x, y, y2 ([]), day ([]), kind ("points"), log (false), lims ([0 1]),
%   x_label (''), y_label (''), title (''), series ({}),
%   lines (no lines), unit_name ("scenes"), legend_loc ("southeast"; any other
%   location legend.m accepts inside the axes, e.g. "northwest")
%
% OUTPUTS:
%   P - the panel struct
%
% By Andrew John Buggee, with help from Claude
%%

function P = scatter_panel(varargin)

P = struct('x', [], 'y', [], 'y2', [], 'day', [], 'kind', "points", 'log', false, ...
           'lims', [0 1], 'x_label', '', 'y_label', '', 'title', '', 'series', {{}}, ...
           'lines', struct('slope', {}, 'label', {}, 'color', {}, 'style', {}), ...
           'unit_name', "scenes", 'legend_loc', "southeast");

if mod(numel(varargin), 2) ~= 0
    error([newline, 'scatter_panel: give name-value pairs', newline]);
end
for kk = 1:2:numel(varargin)
    name = char(varargin{kk});
    if ~isfield(P, name)
        error([newline, 'scatter_panel: unknown field "%s"', newline], name);
    end
    P.(name) = varargin{kk + 1};
end

end
