%% How the transmittance optical depth of a modeled cloud responds to its depth at a fixed liquid water path
%
% DESCRIPTION:
%   Two panels from libRadtran runs in which the adiabaticity f_ad of the
%   cloud is varied at a fixed liquid water path, which changes the cloud
%   depth H as f_ad^(-1/2):
%   (a) tau* / tau*(adiabatic) against H / H(adiabatic), log-log, one line
%       per (LWP, N_d) pair at the reference sun angle, for the two mixing
%       limits; the straight lines of slope +1/3 and -1/3 through (1, 1)
%       are what the two-stream argument gives for them (my derivation,
%       described in the script);
%   (b) the fitted slope d ln tau* / d ln H at fixed LWP and droplet number
%       against the solar zenith angle, for the two limits (median over the
%       LWP and N_d pairs, and their range as a band).
%
% INPUTS:
%   G       - table of libRadtran results with the columns mixing (string),
%             lwp_gm2, nd_ad_cm3, sza_deg, fad, T_sw, cloud_thickness_m
%   ref_sza - the sun angle shown in (a) (degrees)
%   style   - aci_plot_style()
%   png_path - where to save the figure
%
% OUTPUTS:
%   slopes - table with one row per (mixing, lwp, nd_ad, sza): the fitted slope S_H
%
% DEPENDENCIES: new_figure.m (EPCAPE/supersaturation/functions), apply_nice_log_ticks.m
%
% By Andrew John Buggee, with help from Claude
%%

function slopes = plot_rt_depth_response(G, ref_sza, style, png_path)

G.tau_star = 1 ./ G.T_sw - 1;
mixings = ["homogeneous", "inhomogeneous"];
mix_color = [style.color.blue; style.color.orange];
mix_style = {'-', '--'};

% ----- the slope of ln tau* on ln H in every (mixing, LWP, N_d, sun angle) group -----
[groups, keys] = findgroups(G(:, {'mixing', 'lwp_gm2', 'nd_ad_cm3', 'sza_deg'}));
slopes = keys;
slopes.S_H = splitapply(@(t, h) polyfit(log(h), log(t), 1) * [1; 0], G.tau_star, G.cloud_thickness_m, groups);

fig = new_figure('Visible', 'off', 'Units', 'inches', 'Position', [1 1 8.6 3.9]);
layout = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');


% ----- (a) relative tau* against relative depth at the reference sun angle -----
ax = nexttile(layout);  hold(ax, 'on');  set(ax, 'XScale', 'log', 'YScale', 'log');
h = gobjects(1, 2);
for mm = 1:2
    rows = G.mixing == mixings(mm) & G.sza_deg == ref_sza;
    pairs = unique(G(rows, {'lwp_gm2', 'nd_ad_cm3'}), 'rows');
    for pp = 1:height(pairs)
        r = rows & G.lwp_gm2 == pairs.lwp_gm2(pp) & G.nd_ad_cm3 == pairs.nd_ad_cm3(pp);
        g = sortrows(G(r, :), 'fad', 'descend');
        ref = g.fad == 1;
        h(mm) = plot(ax, g.cloud_thickness_m / g.cloud_thickness_m(ref), g.tau_star / g.tau_star(ref), ...
            mix_style{mm}, 'Color', mix_color(mm, :), 'LineWidth', 1.1, 'Marker', 'o', ...
            'MarkerSize', 3.5, 'MarkerFaceColor', mix_color(mm, :), 'MarkerEdgeColor', 'none');
    end
end
x_line = [0.95 2.0];
h3 = plot(ax, x_line, x_line .^ (1/3), ':', 'Color', style.color.ink, 'LineWidth', style.line.reference + 0.2);
plot(ax, x_line, x_line .^ (-1/3), ':', 'Color', style.color.ink, 'LineWidth', style.line.reference + 0.2, ...
    'HandleVisibility', 'off');
text(ax, 2.0, 2.0 ^ (1/3), ' +1/3', 'FontSize', style.font.note, 'Color', style.color.ink, 'VerticalAlignment', 'top');
text(ax, 2.0, 2.0 ^ (-1/3), ' -1/3', 'FontSize', style.font.note, 'Color', style.color.ink, 'VerticalAlignment', 'bottom');
xlim(ax, [0.95 2.25]);  ylim(ax, [0.75 1.32]);
finish_axes(ax, style);
set(ax, 'YTick', [0.8 0.9 1 1.1 1.2 1.3], 'YTickLabel', string([0.8 0.9 1 1.1 1.2 1.3]));
xlabel(ax, 'H / H_{adiabatic}  (= f_{ad}^{-1/2})', 'FontSize', style.font.label);
ylabel(ax, '\tau^* / \tau^*_{adiabatic}', 'FontSize', style.font.label);
title(ax, '(a) Deeper cloud, same LWP', 'FontSize', style.font.title, 'Color', style.color.ink);
subtitle(ax, sprintf('libRadtran, sun at %g%s; one line per LWP and N_d', ref_sza, char(176)), ...
    'FontSize', style.font.note, 'Color', style.color.ink);
legend(ax, [h, h3], {'homogeneous', 'inhomogeneous', 'two-stream'}, ...
    'Location', 'northwest', 'Box', 'off', 'FontSize', style.font.note, 'TextColor', style.color.ink);


% ----- (b) the slope against the sun angle -----
ax = nexttile(layout);  hold(ax, 'on');
for mm = 1:2
    s = slopes(slopes.mixing == mixings(mm), :);
    [gz, sza] = findgroups(s.sza_deg);
    med = splitapply(@median, s.S_H, gz);
    lo  = splitapply(@min, s.S_H, gz);
    hi  = splitapply(@max, s.S_H, gz);
    patch(ax, [sza; flipud(sza)], [lo; flipud(hi)], mix_color(mm, :), 'FaceAlpha', 0.15, 'EdgeColor', 'none');
    plot(ax, sza, med, mix_style{mm}, 'Color', mix_color(mm, :), 'LineWidth', style.line.fit, 'Marker', 'o', ...
        'MarkerFaceColor', mix_color(mm, :), 'MarkerEdgeColor', 'w', 'MarkerSize', style.marker.bin);
end
yline(ax, 1/3, ':', 'two-stream +1/3', 'Color', style.color.ink, 'LineWidth', style.line.reference, ...
    'FontSize', style.font.note, 'LabelHorizontalAlignment', 'left');
yline(ax, -1/3, ':', 'two-stream -1/3', 'Color', style.color.ink, 'LineWidth', style.line.reference, ...
    'FontSize', style.font.note, 'LabelHorizontalAlignment', 'left', 'LabelVerticalAlignment', 'bottom');
yline(ax, 0, '-', 'Color', style.color.reference, 'LineWidth', style.line.reference);
ylim(ax, [-0.6 0.6]);
finish_axes(ax, style);
xlabel(ax, 'solar zenith angle (degrees)', 'FontSize', style.font.label);
ylabel(ax, 'S_H = d ln \tau^* / d ln H  (fixed LWP, N_d)', 'FontSize', style.font.label);
title(ax, '(b) The expected depth coefficient', 'FontSize', style.font.title, 'Color', style.color.ink);
subtitle(ax, 'line: median over the LWP and N_d pairs; band: their range', 'FontSize', style.font.note, ...
    'Color', style.color.ink);

exportgraphics(fig, png_path, 'Resolution', style.resolution_dpi);
close(fig);

end



function finish_axes(ax, style)
set(ax, 'FontSize', style.font.tick, 'TickDir', 'out', 'Box', 'off', ...
    'XColor', style.color.ink, 'YColor', style.color.ink, ...
    'XGrid', 'on', 'YGrid', 'on', 'GridColor', style.color.grid, 'GridAlpha', 1, 'Layer', 'top');
if strcmp(ax.XScale, 'log'), apply_nice_log_ticks(ax, 'x'); end
if strcmp(ax.YScale, 'log'), apply_nice_log_ticks(ax, 'y'); end
end
