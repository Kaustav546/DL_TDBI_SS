clc; clear all; close all;

load([pwd,'\Data_SS_Inv_Yes_SS\dist_processed.mat'],'dist_processed', 'CData')

load('DL_model_4_blk')

% Model limits for
yl = -120;   yr = 120;   zu = -3;  zd = 50;
% Ticks labels
ytickks = 0:0.2:2;     ztickks = 0:500:5000;
% Limits for conductivity
% loglims = [0 1];
% Marker size propoerties
marksize = 6;  markstyle = 'v';
% ylabel to right hand side, working as headings.
fnt_ticks = 12;  fnt_label = 12;  fnt_headg = 14;

% c_elements = sqrt(c_elements);

% process all the elements 
for i = 1:size(dist_processed,2)
    c_elem = log10((10.^(squeeze(dist_processed(:,i,:)))));
    for j = 1:2
        temp = c_elem(:,j);
        cmean(i,j) = mean(temp);
        cstd(i,j) = std(temp, 0, 1);
        c5pnt(i,j) = prctile(temp,5);
        c95pnt(i,j) = prctile(temp,95);
    end
end

[ha, pos] = tight_subplot(2, 1, [.1 .03], [0.14 0.08], [0.12 0.02]);
close all;

figure1 = figure;
set(gcf,'PaperPositionMode','auto')
set(figure1, 'Renderer','zbuffer', 'Position', [0 0 600 400])
plot_std = true;

x = [-60 -20 20 60];
label_continuous = (x + 126)/4 + 1;

for j = 1:2
    subplot = axes('Position',pos{j},'Parent',figure1);
    box on;
    hold on

    % main values
    if plot_std
        h = errorbar(1:size(cmean,1), cmean(:,j), cstd(:,j), 'sk','markersize',4);
        h.CapSize = 3;
        ylim manual
        % h.LData = h.YData - max(eps,h.YData-h.LData);
    else
        plot(1:size(cmean,1), cmean(:,j), 'sk', 'MarkerSize',marksize);
        % for i = 1:size(c_elements(:,1))
        %     plot([i i] , [c5pnt(i,j) c95pnt(i,j)], '-b', 'LineWidth',1);
        % end
    end
    if j == 1
        plot(1:size(c_elements,1), log10(c_elements(:,1)), '*k', 'MarkerSize',marksize);
    else
        plot(1:size(c_elements,1), log10(c_elements(:,4)), '*k', 'MarkerSize',marksize);
    end
    if j == 2
        xlabel('Site No','FontWeight','bold','FontSize',fnt_headg);
    end
    if j == 1
        ylabel('log_1_0 s (TE)','FontWeight','bold','FontSize',fnt_headg)
    else
        ylabel('log_1_0 s (TM)','FontWeight','bold','FontSize',fnt_headg)
    end

    if j == 2
        hleg =legend ('Prd.','Obs.');
        set(hleg,'FontSize',9,'Position',[0.80 0.95 0.03 0.035],'box','off','Numcolumn',2);
    end

    for ik = 1:4
        plot([label_continuous(ik) label_continuous(ik)],[-5 5],'--k', ...
            'LineWidth',1.5, 'HandleVisibility', 'off');
    end

    set(gca, 'xlim', [0 65]);
    set(gca, 'ylim', [-1 1]);
    set(gca,'FontSize',fnt_headg, 'XGrid','off','XTick',...
    1:7:64,'YGrid','off','YMinorTick','on')
end
rez=600;
f=gcf;
print(f,'Figure_17','-djpeg',['-r',num2str(rez)]) %save file
