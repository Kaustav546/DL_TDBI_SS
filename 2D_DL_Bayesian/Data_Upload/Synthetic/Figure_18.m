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
marksize = 2;  markstyle = 'v';
% ylabel to right hand side, working as headings.
fnt_ticks = 11;  fnt_label = 11;  fnt_headg = 11;

c_elements = log10(c_elements);

[ha, pos] = tight_subplot(4,10,[.05 .02],[.08 .04],[.08 .03]);
close all

figure1 = figure;
set(gcf,'PaperPositionMode','auto')
set(figure1, 'Position', [0 0 1000 600])

k = 0;
for j = 1:2
    for i = 4:3:61
        c_elem = squeeze(dist_processed(:,i,:));
        k = k + 1;
        pv = pos{k};
        subplot = axes('Position',pv,'Parent',figure1,...
            'XMinorTick','on','YMinorTick','on',...
            'TickDir','in','MinorGridLineStyle','none',...
            'FontSize',fnt_ticks);

        box on;
        hold on
        h = histogram(c_elem(:,j), 'EdgeColor', 'none', 'Normalization','pdf');
        cmean = mean(c_elem);
        if j == 1
            plot([c_elements(i,1) c_elements(i,1)] , [0 60], '--k', 'LineWidth',1.25);
            set(gca, 'ylim', [0 60], 'xlim', [c_elements(i,1)-.1 c_elements(i,1)+.1])
            
        else
            plot([c_elements(i,4) c_elements(i,4)] , [0 60], '--k', 'LineWidth',1.25);
            set(gca, 'ylim', [0 60], 'xlim', [c_elements(i,4)-.1 c_elements(i,4)+.1])
        end

        text(0.05, 0.9, sprintf('%02d',i),'sc');
        
        % make the elements based on the probability
        [m, s] = normfit(c_elem(:,j));

        x_loc = linspace(m-5*s,m+5*s,1000);
        y = normpdf(x_loc, m, s);
        plot(x_loc, y, '-k', 'LineWidth',1.0)
        if i ~= 4 && i ~= 34
            set(gca,'YTickLabel',[]);
        else
            ylabel('prob. density','FontWeight','bold','FontSize',fnt_headg)
        end
        if j == 2 && i >= 34
            xlabel('log_1_0 s','FontWeight','bold','FontSize',fnt_headg)
        end
        set(gca, 'TickLength', [0.02 0.0250])
        if j == 1 && i == 4
            text(-1.1, 1, '(a)','sc', 'FontWeight','bold','FontSize',fnt_headg+3);
            text(-0.9, -0.55, 'TE mode','sc', 'FontWeight','bold','FontSize',fnt_headg+3,'rotation',90);
        elseif j == 2 && i == 4
            text(-1.1, 1, '(b)','sc', 'FontWeight','bold','FontSize',fnt_headg+3);
            text(-0.9, -0.55, 'TM mode','sc', 'FontWeight','bold','FontSize',fnt_headg+3,'rotation',90);
        end
    end
end
% add lines and add text
annotation(figure1,'line',[0.03 0.03],[0.515 0.98],'LineStyle','-','Color','k');
annotation(figure1,'line',[0.03 0.04],[0.515 0.515],'LineStyle','-','Color','k');
annotation(figure1,'line',[0.03 0.04],[0.98 0.98],'LineStyle','-','Color','k');

annotation(figure1,'line',[0.03 0.03],[0.05 0.505],'LineStyle','-','Color','k');
annotation(figure1,'line',[0.03 0.04],[0.05 0.05],'LineStyle','-','Color','k');
annotation(figure1,'line',[0.03 0.04],[0.505 0.505],'LineStyle','-','Color','k');

f = gcf; %f is the handle of the figure you want to export
print(f,'Figure_18','-djpeg',['-r',num2str(300)]) %save file
