%% Put readable tick marks (1, 2, 5, 10, 20, 50, ...) on a logarithmic axis
%
% DESCRIPTION:
%   MATLAB labels a logarithmic axis only at powers of ten, so an axis that
%   spans less than a decade (an aerosol concentration from 200 to 900
%   cm-3, say) can end up with a single label. This function places ticks
%   on the 1-2-5 sequence inside the current axis limits and labels them
%   with plain numbers. If that gives fewer than three ticks, the denser
%   sequence 1, 1.5, 2, 3, 4, 5, 6, 8 is used.
%
% INPUTS:
%   ax         - axes handle (its limits must already be set)
%   which_axis - 'x' or 'y'
%
% OUTPUTS:
%   none (the axes are changed)
%
% By Andrew John Buggee, with help from Claude
%%

function apply_nice_log_ticks(ax, which_axis)

switch lower(which_axis)
    case 'x'
        limits = ax.XLim;
    case 'y'
        limits = ax.YLim;
    otherwise
        error([newline, 'apply_nice_log_ticks: which_axis must be ''x'' or ''y''', newline]);
end

if limits(1) <= 0
    return                                            % not a valid logarithmic range: leave the axis alone
end

decades = floor(log10(limits(1))):ceil(log10(limits(2)));

ticks = ticks_from([1 2 5], decades, limits);
if numel(ticks) < 3
    ticks = ticks_from([1 1.5 2 3 4 5 6 8], decades, limits);
end
if isempty(ticks)
    return
end

labels = compose('%g', ticks);

switch lower(which_axis)
    case 'x'
        set(ax, 'XTick', ticks, 'XTickLabel', labels, 'XMinorTick', 'off');
    case 'y'
        set(ax, 'YTick', ticks, 'YTickLabel', labels, 'YMinorTick', 'off');
end

end


% -------------------------------------------------------------------
% ticks = mantissas x 10^decades that fall inside the limits
% -------------------------------------------------------------------
function ticks = ticks_from(mantissas, decades, limits)

candidates = mantissas(:) * 10 .^ decades;            % every mantissa in every decade
candidates = sort(candidates(:))';
ticks = candidates(candidates >= limits(1) & candidates <= limits(2));

end
