clc; clear all; close all;

load([pwd,'\Data_No_SS_Inv_Yes_SS\dist_processed.mat'],'dist_processed', 'CData')
disp('Data loading done')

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

[ha, pos] = tight_subplot(4,10,[.05 .02],[.08 .04],[.08 .03]);
close all

figure1 = figure;
set(gcf,'PaperPositionMode','auto')
set(figure1, 'Position', [0 0 1100 600])

k = 0;
for j = 1:2
    for i = 4:3:61
        c_elem = squeeze(dist_processed(:,i,:));
        % c_elem = 10.^c_elem;
        k = k + 1;
        pv = pos{k};
        subplot = axes('Position',pv,'Parent',figure1,...
            'XMinorTick','on','YMinorTick','on','Xtick', [-0.08 0 0.08], 'Xticklabel',{'-0.08','0','0.08'},...
            'TickDir','in','MinorGridLineStyle','none',...
            'FontSize',fnt_ticks);

        ax = gca;
        ax.XTickLabelRotation = 0;

        box on;
        hold on
        h = histogram(c_elem(:,j), 'EdgeColor', 'none', 'Normalization','pdf');
        cmean = mean(c_elem);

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

        set(gca,'Xlim',[-0.1 0.1]);
        set(gca,'ylim',[0 120]);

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
print(f,'Figure_16','-djpeg',['-r',num2str(300)]) %save file