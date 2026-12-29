% P2_plot_rho_maps.m  (2D_DL_Bayesian)
% Posterior maps of log10 rho: mean, median, mode, standard deviation,
% entropy and the width of the credible interval.
% Needs P_posterior.mat from P0_process_chains.m.
clc; clear; close all

lims      = [-130 130 0 90];     % [ymin ymax zmin zmax] in km
rho_clim  = [0 3];               % colour limits of log10 rho, [] = automatic
sd_clim   = [0 1];
ent_clim  = [];                  % entropy (bits), [] = automatic
ci_clim   = [0 3];               % width of the credible interval
dpi       = 200;

load('P_posterior.mat', 'stats', 'grid', 'CData', 'settings', 'nsamp');
cmap_rho = flipud(jet(64));      % conductive = red, resistive = blue
cmap_unc = parula(64);
ci = round(100*diff(settings.credible));

s = stats;
fig = figure('Position', [50 50 1100 900], 'Color', 'w');
tl = tiledlayout(fig, 3, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl, sprintf('Posterior of %s  (%d samples)', s.name, nsamp));
panels = {
    s.mean,              rho_clim, cmap_rho, ['Mean of ' s.name]
    s.median,            rho_clim, cmap_rho, ['Median of ' s.name]
    s.mode,              rho_clim, cmap_rho, ['Mode of ' s.name]
    s.sd,                sd_clim,  cmap_unc, ['SD of ' s.name]
    s.entropy,           ent_clim, cmap_unc, ['Entropy of ' s.name ' (bits)']
    s.upper - s.lower,   ci_clim,  cmap_unc, sprintf('%d%% credible width of %s', ci, s.name)};
for p = 1:6
    ax = nexttile(tl);
    plot_map_panel(ax, grid, panels{p,1}, CData, panels{p,2}, panels{p,3}, ...
        panels{p,4}, ['(' char('a'+p-1) ')'], lims);
end
exportgraphics(fig, 'rho_maps.png', 'Resolution', dpi);
fprintf('Saved rho_maps.png\n');
