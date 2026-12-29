% P4_plot_distogram.m  (2D_DL_Bayesian)
% Distograms: posterior PDF of log10 rho against depth, below chosen y
% positions (e.g. MT sites). Each depth row is the marginal posterior PDF
% in that grid cell; the mean and the credible interval are drawn on top.
% Needs P_posterior.mat from P0_process_chains.m.
clc; clear; close all

y_profiles = [];                 % y positions (km); [] = 4 MT sites spread along the profile
z_lim      = [0 90];             % depth range (km)
pdf_clim   = [];                 % colour limits of the PDF, [] = automatic per panel
normalise_rows = true;           % true: each depth scaled to its maximum
dpi        = 200;

load('P_posterior.mat', 'stats', 'H', 'grid', 'CData', 'settings', 'nsamp');
if isempty(y_profiles)
    s = sort(CData.MT.cord.y/1000);
    y_profiles = s(round(linspace(1, numel(s), min(4, numel(s)))))';
end
np = numel(y_profiles);
ci = round(100*diff(settings.credible));
cmap = flipud(gray(64));         % white = 0, dark = high probability

s = stats;
fig = figure('Position', [50 50 260*np 520], 'Color', 'w');
tl = tiledlayout(fig, 1, np, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl, sprintf('Distograms of %s  (%d samples)', s.name, nsamp));
for k = 1:np
    [~, iy] = min(abs(grid.ygrid_half - y_profiles(k)));
    pix = iy + (0:grid.nz-1)*grid.ny;              % this column, all depths
    P = double(H(pix,:)) / nsamp;                  % nz x nbins
    P = P ./ diff(s.edges);                        % probability density
    if normalise_rows
        P = P ./ max(max(P, [], 2), eps);
    end
    ax = nexttile(tl);  hold(ax, 'on');  box(ax, 'on');
    Pp = P;  Pp(end+1,:) = Pp(end,:);  Pp(:,end+1) = Pp(:,end); %#ok<AGROW>
    h = pcolor(ax, s.edges, grid.zgrid, Pp);
    set(h, 'EdgeColor', 'none');
    colormap(ax, cmap);
    if ~isempty(pdf_clim), set(ax, 'CLim', pdf_clim); end
    z = grid.zgrid_half;
    hm = plot(ax, s.mean(iy,:),   z, '-r',  'LineWidth', 1.2);
    hl = plot(ax, s.lower(iy,:),  z, '--r', 'LineWidth', 0.8);
    plot(ax, s.upper(iy,:),  z, '--r', 'LineWidth', 0.8);
    set(ax, 'YDir', 'reverse', 'Layer', 'top', 'TickDir', 'out');
    xlim(ax, s.edges([1 end]));  ylim(ax, z_lim);
    xlabel(ax, s.name);
    if k == 1, ylabel(ax, 'z (km)'); else, set(ax, 'YTickLabel', []); end
    title(ax, sprintf('y = %.1f km', grid.ygrid_half(iy)), 'FontWeight', 'normal');
    if k == np
        c = colorbar(ax);
        if normalise_rows, c.Label.String = 'PDF / max PDF at depth';
        else,              c.Label.String = 'Posterior PDF'; end
    end
    if k == 1
        legend(ax, [hm hl], {'mean', sprintf('%d%% CI', ci)}, 'Location', 'southwest', 'Box', 'off');
    end
end
exportgraphics(fig, 'distogram_rho.png', 'Resolution', dpi);
fprintf('Saved distogram_rho.png\n');
