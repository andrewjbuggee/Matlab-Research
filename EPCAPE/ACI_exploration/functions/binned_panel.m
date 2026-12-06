%% One panel description for plot_binned_panels.m, from name-value pairs (with defaults)
%
% DESCRIPTION:
%   plot_binned_panels.m takes a struct array of panels, and a struct
%   array needs every element to have the same fields in the same order.
%   This function returns a panel struct with every field, set to its
%   default unless given: panels(k) = binned_panel('x', ..., 'y', ...).
%
% INPUTS (name-value pairs; see plot_binned_panels.m for their meaning):
%   x, y, series ({}), day ([]), x_label (''), y_label (''), title (''),
%   x_log (false), y_log (false), x_lims ([]), y_lims ([0 1]),
%   show_points (true), ref_y (NaN), ref_label (''), slope ([])
%
% OUTPUTS:
%   P - the panel struct
%
% By Andrew John Buggee, with help from Claude
%%

function P = binned_panel(varargin)

P = struct('x', [], 'y', [], 'series', {{}}, 'day', [], 'x_label', '', 'y_label', '', ...
           'title', '', 'x_log', false, 'y_log', false, 'x_lims', [], 'y_lims', [0 1], ...
           'show_points', true, 'ref_y', NaN, 'ref_label', '', 'slope', []);

if mod(numel(varargin), 2) ~= 0
    error([newline, 'binned_panel: give name-value pairs', newline]);
end
for kk = 1:2:numel(varargin)
    name = char(varargin{kk});
    if ~isfield(P, name)
        error([newline, 'binned_panel: unknown field "%s"', newline], name);
    end
    P.(name) = varargin{kk + 1};
end

end
