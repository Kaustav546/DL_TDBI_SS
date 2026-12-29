% P1_plot_chain_convergence.m  (2D_DL_Bayesian)
% Chain convergence: nRMS and number of cells against iteration for every
% chain (cold chains in colour, hot chains in grey), with the burn-in, and
% the posterior distributions of the number of cells and of nRMS.
% Needs P_convergence.mat and P_posterior.mat from P0_process_chains.m.
clc; clear; close all

show_hot   = true;       % also draw the hot chains (grey)
log_x      = false;      % logarithmic iteration axis
nrms_ylim  = [];         % [] = automatic
fig_name   = 'chain_convergence';
dpi        = 200;

load('P_convergence.mat', 'conv', 'CData');
load('P_posterior.mat', 'post_ncells', 'post_misfit', 'nsamp');

cold = find(abs([conv.temperature] - 1) < 1e-12);
hot  = setdiff(1:numel(conv), cold);
cols = lines(max(numel(cold),1));
bi = median([conv(cold).burnin_iteration]);

fig = figure('Position', [50 50 900 750], 'Color', 'w');
tl = tiledlayout(fig, 3, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

% --- nRMS against iteration ---------------------------------------------
ax1 = nexttile(tl, [1 2]);  hold(ax1, 'on');  box(ax1, 'on');
if show_hot
    for c = hot
        stairs(ax1, conv(c).iteration, conv(c).misfit, '-', 'Color', [0.75 0.75 0.75]);
    end
end
hc = gobjects(numel(cold),1);
for k = 1:numel(cold)
    c = cold(k);
    hc(k) = stairs(ax1, conv(c).iteration, conv(c).misfit, '-', 'Color', cols(k,:));
end
yline(ax1, 1, '--k', 'LineWidth', 1.2);
xline(ax1, bi, ':k', 'burn-in', 'LineWidth', 1.2, 'LabelVerticalAlignment', 'middle');
if log_x, set(ax1, 'XScale', 'log'); end
if ~isempty(nrms_ylim), ylim(ax1, nrms_ylim); end
xlabel(ax1, 'Iteration');  ylabel(ax1, 'nRMS');
legend(ax1, hc, arrayfun(@(c) sprintf('chain %d', c), cold, 'UniformOutput', false), ...
    'Location', 'northeast', 'NumColumns', 2, 'Box', 'off');
text(ax1, -0.06, 1.05, '(a)', 'Units', 'normalized', 'FontWeight', 'bold');

% --- number of cells against iteration -----------------------------------
ax2 = nexttile(tl, [1 2]);  hold(ax2, 'on');  box(ax2, 'on');
if show_hot
    for c = hot
        stairs(ax2, conv(c).iteration, conv(c).ncells, '-', 'Color', [0.75 0.75 0.75]);
    end
end
for k = 1:numel(cold)
    c = cold(k);
    stairs(ax2, conv(c).iteration, conv(c).ncells, '-', 'Color', cols(k,:));
end
yline(ax2, CData.maxnodes, '--r', 'maxnodes', 'LabelHorizontalAlignment', 'left');
xline(ax2, bi, ':k', 'LineWidth', 1.2);
if log_x, set(ax2, 'XScale', 'log'); end
ylim(ax2, [CData.minnodes-1 CData.maxnodes+2]);
xlabel(ax2, 'Iteration');  ylabel(ax2, 'Number of cells');
text(ax2, -0.06, 1.05, '(b)', 'Units', 'normalized', 'FontWeight', 'bold');

% --- posterior of the number of cells ------------------------------------
ax3 = nexttile(tl);  hold(ax3, 'on');  box(ax3, 'on');
histogram(ax3, post_ncells, (CData.minnodes:CData.maxnodes+1) - 0.5, ...
    'Normalization', 'pdf', 'EdgeColor', 'none');
xlim(ax3, [CData.minnodes-1 CData.maxnodes+1]);
xlabel(ax3, 'Number of cells');  ylabel(ax3, 'p(n | d)');
title(ax3, sprintf('%d samples after burn-in', nsamp), 'FontWeight', 'normal');
text(ax3, -0.15, 1.05, '(c)', 'Units', 'normalized', 'FontWeight', 'bold');

% --- posterior of nRMS ----------------------------------------------------
ax4 = nexttile(tl);  hold(ax4, 'on');  box(ax4, 'on');
histogram(ax4, post_misfit, 'Normalization', 'pdf', 'EdgeColor', 'none');
xline(ax4, 1, '--k', 'LineWidth', 1.2);
xlabel(ax4, 'nRMS');  ylabel(ax4, 'p(nRMS | d)');
text(ax4, -0.15, 1.05, '(d)', 'Units', 'normalized', 'FontWeight', 'bold');

exportgraphics(fig, [fig_name '.png'], 'Resolution', dpi);
fprintf('Saved %s.png\n', fig_name);
