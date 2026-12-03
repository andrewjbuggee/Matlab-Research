%% Figure: how much an added aerosol layer changes the SW transmittance under cloud
%
% DESCRIPTION:
%   One panel per position of the added aerosol layer (below the cloud,
%   inside it, above it). Each panel shows the change of the SW
%   transmittance of the reference cloud against the optical depth of the
%   added layer at 550 nm, with one curve per single-scattering albedo: 1
%   is an aerosol that only scatters, smaller values absorb more. A dashed
%   horizontal line marks the size of the observed response, so that the
%   optical depth an aerosol layer would need to produce it can be read
%   off.
%
% INPUTS:
%   A        - table of the aerosol experiment with the columns
%                addPlacement  "below", "inside" or "above"
%                addAod550     optical depth of the added layer at 550 nm
%                addSsa        its single-scattering albedo
%                dT            T_SW with the layer minus T_SW without it
%   opt      - struct with the fields
%                observed_dT     the observed change of T_SW to mark (negative)
%                observed_label  text for that line
%                cloud_label     one line describing the cloud, for the figure title
%   style    - struct from aci_plot_style.m
%   png_path - where to save the figure (PNG)
%
% OUTPUTS:
%   The saved PNG file. The figure is drawn invisibly and closed.
%
% DEPENDENCIES: EPCAPE/supersaturation/functions (new_figure.m)
%
% By Andrew John Buggee, with help from Claude
%%

function plot_rt_aerosol_effect(A, opt, style, png_path)

placements = ["below" "inside" "above"];
titles     = ["(a) Aerosol below the cloud", "(b) Aerosol inside the cloud", "(c) Aerosol above the cloud"];

ssaValues = sort(unique(A.addSsa), 'descend');           % 1 first: least absorbing
n_ssa     = numel(ssaValues);

% one hue, light to dark: darker = more absorbing (an ordered quantity)
ramp   = style.color.ordinal3;
colors = interp1(linspace(0, 1, size(ramp, 1)), ramp, linspace(0, 1, n_ssa));

y_low = min([A.dT; opt.observed_dT]) * 1.12;

fig = new_figure('Visible', 'off', 'Units', 'inches', 'Position', [1 1 13.2 4.3]);
layout = tiledlayout(fig, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

for pp = 1:3

    ax = nexttile(layout);  hold(ax, 'on');

    h = gobjects(n_ssa, 1);
    for ss = 1:n_ssa
        rows = A.addPlacement == placements(pp) & A.addSsa == ssaValues(ss);
        [aod, order] = sort(A.addAod550(rows));
        dT = A.dT(rows);
        % every curve starts at the origin: no added aerosol, no change
        h(ss) = plot(ax, [0; aod], [0; dT(order)], '-o', 'Color', colors(ss, :), 'LineWidth', style.line.fit, ...
            'MarkerFaceColor', colors(ss, :), 'MarkerEdgeColor', 'w', 'MarkerSize', style.marker.bin);
    end

    h_obs = yline(ax, opt.observed_dT, '--', 'Color', style.color.orange, 'LineWidth', style.line.fit);

    set(ax, 'FontSize', style.font.tick, 'TickDir', 'out', 'Box', 'off', ...
        'XColor', style.color.ink, 'YColor', style.color.ink, ...
        'YGrid', 'on', 'XGrid', 'on', 'GridColor', style.color.grid, 'GridAlpha', 1, 'Layer', 'bottom');
    xlim(ax, [0, max(A.addAod550) * 1.03]);
    ylim(ax, [y_low, 0.005]);
    xlabel(ax, 'Optical depth of the added aerosol layer at 550 nm', 'FontSize', style.font.label);
    if pp == 1
        ylabel(ax, 'Change of the SW transmittance', 'FontSize', style.font.label);
    end
    title(ax, titles(pp), 'FontSize', style.font.title, 'FontWeight', 'bold', 'Color', style.color.ink);

    if pp == 1
        legend(ax, [h; h_obs], [compose('single-scattering albedo %.2f', ssaValues(:)); {opt.observed_label}], ...
            'Location', 'southwest', 'Box', 'off', 'FontSize', style.font.note, 'TextColor', style.color.ink);
    end

end

title(layout, opt.cloud_label, 'FontSize', style.font.note, 'Color', style.color.inkSoft);

exportgraphics(fig, png_path, 'Resolution', style.resolution_dpi);
close(fig);

end
