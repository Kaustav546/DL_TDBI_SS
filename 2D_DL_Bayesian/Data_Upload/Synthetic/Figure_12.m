clc; clear all; close all;

% Model limits for
xl = 0;   xr = 25;   yl = 0.5;  yr = 2.5;
% Ticks labels
xtickks = 0:5:30;     ytickks = yl:0.5:yr;
% Marker size propoerties
marksize = 2;  markstyle = 'v';
% ylabel to right hand side, working as headings.
fnt_ticks = 10;  fnt_label = 10;  fnt_headg = 14;

[ha, pos] = tight_subplot(1,2,[.05 .08],[.325 .05],[.08 .02]);
close all

figure1 = figure;
set(gcf,'PaperPositionMode','auto')
set(figure1, 'Position', [0 0 800 400])

% Load data
ncell_edges = 0.5:1:25.5;  % Edges to bin integer values 1–25
% nrms_edges = linspace(min(nrms_processed), max(nrms_processed), 100);  % 100 NRMS bins
nrms_edges = linspace(0.5, 2.05, 100);  % 100 NRMS bins

for i = 1:2
    if i == 1
        load([pwd,'\No_Static_DL\processed_models.mat'],'nrms_processed','cell_processed');
        % nrms_processed = nrms_processed - 0.2;
    else
        load([pwd,'\No_Static_FD\processed_models.mat'],'nrms_processed','cell_processed');
        % nrms_processed = nrms_processed + 0.1;
    end

    size(cell_processed)
    % Compute 2D histogram
    [N, ~, ~] = histcounts2(cell_processed, nrms_processed, ncell_edges, nrms_edges);

    % Normalize to get joint probability
    P = N / sum(N(:));
    P(P==0) = 1.0E-10;
    % Take log10 of probabilities, avoiding log10(0)
    logP = log10(P);
    % logP(logP < -10) = NaN;  % Avoid -Inf for zero probabilities

    % Plot: log10 joint probability heatmap
    colormap(flipud(hot));
    pv = pos{i};
    subplot = axes('Position',pv,'Parent',figure1,...
        'XTick',xtickks,'XMinorTick','on',...
        'YTick',ytickks,'YMinorTick','on','YDir','reverse',...
        'TickDir','in','MinorGridLineStyle','none',...
        'FontSize',fnt_ticks);

    h = pcolor(ncell_edges(1:end-1), nrms_edges(1:end-1), logP');
    set(h, 'edgecolor', 'none');
    axis xy;
    ylabel('nRMS');
    xlabel('Number of Voronoi Cells');
    set(gca, 'clim', [-5.0 -1.0]);

    % title('log_{10}(Probability) of Joint Distribution');
    if i == 1
        c = colorbar('southoutside');
        c.Label.String = 'log_{10}(Probability)';
        pv = c.Position;
        c.Position = [0.3 0.14 0.4 0.04];
        text(-4,2.0,'(a)','FontWeight','bold','FontSize',fnt_headg)
    else
        text(-4,2.0,'(b)','FontWeight','bold','FontSize',fnt_headg)
    end
    % c.Ticks = -6:-1;

    set(gca,'layer','top', 'ylim', [0 2], 'Xlim', [0 30]);
    set(gca, 'FontSize', 12);

end


f = gcf; %f is the handle of the figure you want to export
print(f,'Figure_12','-djpeg',['-r',num2str(600)]) %save file


