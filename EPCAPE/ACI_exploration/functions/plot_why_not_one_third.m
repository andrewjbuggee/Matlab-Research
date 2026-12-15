%% Figure and table: why the droplet-number response S_N is about 0.40 and not 1/3
%
% DESCRIPTION:
%   The two-stream argument of the first script gives S_N = d ln(tau*) / d ln(N_d)
%   = 1/3 at a fixed liquid water path. The libRadtran runs give about 0.40.
%   This function evaluates the formula that explains the difference,
%
%       S_N = (1/3) * eta * (1 + gamma)
%
%       eta   = x / (x + 2/3 - mu0),         x = (1 - g) tau   (sun angle)
%       gamma = -d ln(1 - g) / d ln(r_e)                       (size dependence of g)
%
%   (my derivation, from the Eddington expression quoted in Part 6 of
%   aci_expected_signal_libradtran and the adiabatic scalings tau ~ N_d^(1/3),
%   r_e ~ N_d^(-1/3) at a fixed liquid water path; see the text there), and
%   draws three panels:
%
%     (a) the asymmetry parameter g of libRadtran's Mie table (gamma size
%         distribution, alpha = 7) against the effective radius, at five
%         wavelengths. Shaded: the effective radii of the upper part of the
%         reference cloud that holds 90 % of its optical depth. In an adiabatic
%         cloud the optical depth below height z is tau (z/H)^(5/3) and
%         r_e(z) = r_e,top (z/H)^(1/3), so 10 % of tau lies below
%         r_e = 0.1^(1/5) r_e,top = 0.63 r_e,top (my derivation from the
%         scalings of Grosvenor et al. 2018, Sec. 2.2);
%     (b) gamma = -d ln(1 - g) / d ln(r_e) for the same wavelengths (centred
%         differences on the 1-um grid of the table), with the effective gamma
%         that the libRadtran runs imply (dashed);
%     (c) S_N against mu0: the four sets of diagnostic runs (points, a finite
%         difference between N_d = 100 and 400 cm-3) and the formula with
%         gamma = 0 and with the implied gamma (lines). The shaded band marks
%         the sun angles of the middle 90 % of the cloud scenes.
%
%   THE IMPLIED GAMMA. g in the transmittance is a spectrally and vertically
%   weighted mean, so there is no single gamma to read from the table. The
%   effective value is taken from the runs themselves (my choice):
%       gamma_eff = S_N(Hu and Stamnes) / S_N(Hu and Stamnes, g fixed) - 1
%   at each sun angle, averaged over the sun angles. The line in (c) that uses
%   it is therefore NOT an independent prediction; panel (b) only shows that
%   the value lies inside the range that Mie theory gives for these droplets.
%
% INPUTS:
%   diagnostics - table of the diagnostic libRadtran runs (Part 4 of the
%                 libRadtran script), with columns nd_cm3, sza_deg, method,
%                 wcModify and T_sw
%   cloud       - the reference cloud from adiabatic_cloud_profile.m (re_um, tau_analytic)
%   mie_file    - libRadtran's data/wc/mie/wc.sol.mie.cdf
%   opt         - struct with g_fixed (the asymmetry parameter of the g-fixed
%                 runs) and mu0Range ([low high] mu0 of the middle 90 % of the scenes)
%   style       - struct from aci_plot_style.m
%   png_path    - where to save the figure (PNG)
%
% OUTPUTS:
%   tbl - one row per sun angle of the diagnostic runs: mu0, eta, S_N from the
%         formula with gamma = 0 and with gamma_eff, S_N of the four sets of
%         runs, and the implied gamma
%   The saved PNG file. The figure is drawn invisibly and closed.
%
% DEPENDENCIES: new_figure.m
%
% By Andrew John Buggee, with help from Claude
%%

function tbl = plot_why_not_one_third(diagnostics, cloud, mie_file, opt, style, png_path)


% ----- S_N of the four sets of runs, at each sun angle -----
modify = string(diagnostics.wcModify);
modify(ismissing(modify)) = "";
variant = strings(height(diagnostics), 1);
variant(diagnostics.method == "reptran_mie" & modify == "")                       = "mie";
variant(diagnostics.method == "reptran_hu"  & modify == "")                       = "hu";
variant(diagnostics.method == "reptran_hu"  & contains(modify, "gg set") & ~contains(modify, "ssa")) = "gfix";
variant(diagnostics.method == "reptran_hu"  & contains(modify, "gg set") &  contains(modify, "ssa"))  = "gfix_noabs";
variants = ["mie" "hu" "gfix" "gfix_noabs"];

sza_deg = unique(diagnostics.sza_deg);
S_N = nan(numel(sza_deg), numel(variants));
for vv = 1:numel(variants)
    for zz = 1:numel(sza_deg)
        rows = variant == variants(vv) & diagnostics.sza_deg == sza_deg(zz);
        part = sortrows(diagnostics(rows, {'nd_cm3', 'T_sw'}), 'nd_cm3');
        y    = log(1 ./ part.T_sw - 1);                                   % ln(tau*)
        S_N(zz, vv) = (y(end) - y(1)) / log(part.nd_cm3(end) / part.nd_cm3(1));
    end
end


% ----- the formula -----
x_scaled  = (1 - opt.g_fixed) * cloud.tau_analytic;               % (1 - g) tau of the reference cloud
eta_of    = @(mu0) x_scaled ./ (x_scaled + 2/3 - mu0);            % sun-angle factor (my derivation)
gammaEach = S_N(:, 2) ./ S_N(:, 3) - 1;                           % implied gamma at each sun angle
gammaEff  = mean(gammaEach);

mu0 = cosd(sza_deg);
tbl = table(sza_deg, round(mu0, 3), round(eta_of(mu0), 3), round(eta_of(mu0) / 3, 3), ...
            round(eta_of(mu0) * (1 + gammaEff) / 3, 3), ...
            round(S_N(:, 4), 3), round(S_N(:, 3), 3), round(S_N(:, 2), 3), round(S_N(:, 1), 3), round(gammaEach, 3), ...
    'VariableNames', {'sza_deg', 'mu0', 'eta', 'formula_gamma0', 'formula_gammaEff', ...
                      'run_gfix_noabs', 'run_gfix', 'run_hu', 'run_mie', 'gamma_implied'});


% ----- the Mie table: g = (first Legendre moment) / 3 -----
wl_um  = double(ncread(mie_file, 'wavelen'));                     % um
re_um  = double(ncread(mie_file, 'reff'));                        % um
% pmom is (nmommax, nphamat, nreff, nlam) in MATLAB order and includes the factor 2l + 1,
% so the moment l = 1 of the first phase-matrix element is 3 g
pmom1  = double(ncread(mie_file, 'pmom', [1 1 1 1], [2 1 Inf Inf]));
g_all  = squeeze(pmom1(2, 1, :, :)) / 3;                          % (nreff x nlam)

wlShow_um = [0.55 0.86 1.24 1.64 2.13];
[~, iw]   = min(abs(wl_um(:) - wlShow_um), [], 1);
g_show    = g_all(:, iw);                                         % (nreff x 5)
gamma_show = -gradient_columns(log(1 - g_show), log(re_um));      % (nreff x 5)

% a sequential ramp, light (short wavelength) to dark (long), one hue (blue)
ramp = interp1([0 1], [0.525 0.714 0.937; 0.051 0.212 0.420], linspace(0, 1, numel(wlShow_um)));
reBand = [0.1 ^ (1/5), 1] * cloud.re_top_um;                     % r_e of the top 90 % of the optical depth (see above)


fig = new_figure('Visible', 'off', 'Units', 'inches', 'Position', [1 1 13.2 4.2]);
layout = tiledlayout(fig, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');


% ----- (a) g against r_e -----
ax = nexttile(layout);  hold(ax, 'on');
shade_x(ax, reBand, [0.76 0.90], style);
h = gobjects(numel(wlShow_um), 1);
for ww = 1:numel(wlShow_um)
    h(ww) = plot(ax, re_um, g_show(:, ww), '-', 'Color', ramp(ww, :), 'LineWidth', style.line.fit);
end
format_axes(ax, style);
xlim(ax, [2 20]);  ylim(ax, [0.76 0.90]);
xlabel(ax, 'Effective radius r_e (\mum)', 'FontSize', style.font.label);
ylabel(ax, 'Asymmetry parameter g', 'FontSize', style.font.label);
title(ax, '(a) Larger droplets scatter more forward', 'FontSize', style.font.title, 'FontWeight', 'bold', 'Color', style.color.ink);
legend(ax, h, compose('%.2f \\mum', wl_um(iw)), 'Location', 'southeast', 'Box', 'off', ...
    'FontSize', style.font.note, 'TextColor', style.color.ink);
text(ax, mean(reBand), 0.765, {'r_e of 90 % of the', 'reference cloud''s \tau'}, 'HorizontalAlignment', 'center', ...
    'VerticalAlignment', 'bottom', 'FontSize', style.font.note, 'Color', style.color.inkSoft);


% ----- (b) gamma against r_e -----
ax = nexttile(layout);  hold(ax, 'on');
shade_x(ax, reBand, [0 0.6], style);
for ww = 1:numel(wlShow_um)
    plot(ax, re_um, gamma_show(:, ww), '-', 'Color', ramp(ww, :), 'LineWidth', style.line.fit);
end
h_eff = yline(ax, gammaEff, '--', 'Color', style.color.orange, 'LineWidth', style.line.fit);
format_axes(ax, style);
xlim(ax, [4 20]);  ylim(ax, [0 0.6]);
xlabel(ax, 'Effective radius r_e (\mum)', 'FontSize', style.font.label);
ylabel(ax, '\gamma = -d ln(1 - g) / d ln r_e', 'FontSize', style.font.label);
title(ax, '(b) How fast 1 - g falls with droplet size', 'FontSize', style.font.title, 'FontWeight', 'bold', 'Color', style.color.ink);
legend(ax, h_eff, sprintf('\\gamma implied by the runs: %.2f   (lines: wavelengths as in a)', gammaEff), 'Location', 'northeast', 'Box', 'off', ...
    'FontSize', style.font.note, 'TextColor', style.color.ink);


% ----- (c) S_N against mu0 -----
ax = nexttile(layout);  hold(ax, 'on');
shade_x(ax, opt.mu0Range, [0.25 0.50], style);
mu0_fine = linspace(0.2, 1, 100)';
h = gobjects(7, 1);
h(1) = plot(ax, mu0_fine, eta_of(mu0_fine) / 3, '-', 'Color', style.color.green, 'LineWidth', style.line.fit);
h(2) = plot(ax, mu0_fine, eta_of(mu0_fine) * (1 + gammaEff) / 3, '-', 'Color', style.color.orange, 'LineWidth', style.line.fit);
h(3) = yline(ax, 1/3, '--', 'Color', style.color.reference, 'LineWidth', style.line.reference);
% the two g-fixed sets nearly coincide, and so do the Hu and Mie sets: one of each pair is a larger open marker
marker = {'^', 's', 'o', 'o'};
face   = {'none', style.color.blue, style.color.orange, 'none'};
edge   = {style.color.green, [1 1 1], [1 1 1], style.color.ink};
size_pt = [11 6 7 11];
order  = [4 3 2 1];                                                % no absorption, g fixed, Hu, Mie
for kk = 1:4
    vv = order(kk);
    h(3 + kk) = plot(ax, mu0, S_N(:, vv), marker{kk}, 'MarkerSize', size_pt(kk), 'MarkerFaceColor', face{kk}, ...
                     'MarkerEdgeColor', edge{kk}, 'LineWidth', 1.4, 'LineStyle', 'none');
end
format_axes(ax, style);
xlim(ax, [0.2 1]);  ylim(ax, [0.25 0.50]);
text(ax, mean(opt.mu0Range), 0.253, 'sun angles of 90 % of the scenes', 'HorizontalAlignment', 'center', ...
    'VerticalAlignment', 'bottom', 'FontSize', style.font.note, 'Color', style.color.inkSoft);
xlabel(ax, 'Cosine of the solar zenith angle \mu_0', 'FontSize', style.font.label);
ylabel(ax, 'S_N = d ln \tau* / d ln N_d   at fixed LWP', 'FontSize', style.font.label);
title(ax, '(c) The two factors, against the runs', 'FontSize', style.font.title, 'FontWeight', 'bold', 'Color', style.color.ink);
legend(ax, h, {'formula, \gamma = 0: \eta/3', sprintf('formula, \\gamma = %.2f: \\eta(1+\\gamma)/3', gammaEff), ...
               'two-stream: 1/3', 'runs: g fixed, no absorption', 'runs: g fixed at 0.86', ...
               'runs: g from Hu and Stamnes', 'runs: Mie table (used)'}, ...
    'Location', 'northwest', 'Box', 'off', 'FontSize', style.font.note, 'TextColor', style.color.ink);

exportgraphics(fig, png_path, 'Resolution', style.resolution_dpi);
close(fig);

end


% ===================================================================
function d = gradient_columns(y, x)
% centred differences of every column of y with respect to x (one-sided at the ends)
d = nan(size(y));
for cc = 1:size(y, 2)
    d(:, cc) = gradient(y(:, cc), x);
end
end


function shade_x(ax, xRange, yLimits, style)
% a light band over an x range, behind everything else
patch(ax, xRange([1 2 2 1]), yLimits([1 1 2 2]), style.color.band, 'EdgeColor', 'none', 'HandleVisibility', 'off');
end


function format_axes(ax, style)
set(ax, 'FontSize', style.font.tick, 'XColor', style.color.inkSoft, 'YColor', style.color.inkSoft, ...
    'TickDir', 'out', 'Box', 'off', 'Layer', 'top');
grid(ax, 'on');  ax.GridColor = style.color.grid;  ax.GridAlpha = 1;
end
