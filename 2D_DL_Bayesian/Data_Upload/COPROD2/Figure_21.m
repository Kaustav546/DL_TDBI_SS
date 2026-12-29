clc; clear all; close all;

load('dist_processed.mat','dist_processed','CData')
disp('Data loading done')

load('factors_computed.mat','stat_factor');
stat_factor = stat_factor/2;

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

% compute and plot the distortion elements
% c = [1 -tan(t*pi/180); tan(t*pi/180) 1] * ...
%         [1 tan(s*pi/180);  tan(s*pi/180) 1] * ...
%         [1+a 0; 0 1-a];

% c_elements = log10(c_elements);

sites_name = {'09','08','07','06','05','45','04','35','03','02','01','e1','e2','e3','e4','14','13','12','11','10','09','08','07'};

load('site_names.mat');

[ha, pos] = tight_subplot(4,12,[.05 .02],[.08 .04],[.08 .04]);
close all

figure1 = figure;
set(gcf,'PaperPositionMode','auto')
set(figure1, 'Position', [0 0 1200 600])

k = 0;
for j = 1:2
    for i = 1:24
        % factor of 2 is included as we are computing these factors from
        % the imepedance
        if i == 24 
            k = 24;
            continue;
        end
        try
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
                plot([stat_factor(i,1) stat_factor(i,1)] , [0 30], '--k', 'LineWidth',1.25);
                set(gca, 'ylim', [0 15])
            else
                plot([stat_factor(i,2) stat_factor(i,2)] , [0 20], '--k', 'LineWidth',1.25);
                set(gca, 'ylim', [0 15])
            end

            % title(['Site:',sprintf('%02d',i)],'FontWeight','bold','FontSize',fnt_headg)
            text(0.1, 0.55, sprintf('%02s',sites_name{i}),'sc','fontsize',11,'rotation',90);

            % make the elements based on the probability
            [m, s] = normfit(c_elem(:,j));
            x_loc = linspace(m-5*s,m+5*s,1000);
            y = normpdf(x_loc, m, s);
            plot(x_loc, y, '-k', 'LineWidth',1.0)
            if k == 1 || k == 13 || k == 25 || k == 37
                ylabel('prob. density','FontWeight','bold','FontSize',fnt_headg)
            else
                set(gca,'YTickLabel',[]);
            end
            if k == 12 || k >= 36
                xlabel('log_1_0 s','FontWeight','bold','FontSize',fnt_headg)
            end
            set(gca, 'TickLength', [0.02 0.0250])
            if j == 1 && i == 1
                text(-1.35, 1, '(a)','sc', 'FontWeight','bold','FontSize',fnt_headg+3);
                text(-1.25, -0.55, 'TE mode','sc', 'FontWeight','bold','FontSize',fnt_headg+3,'rotation',90);
            elseif j == 2 && i == 1
                text(-1.35, 1, '(b)','sc', 'FontWeight','bold','FontSize',fnt_headg+3);
                text(-1.25, -0.55, 'TM mode','sc', 'FontWeight','bold','FontSize',fnt_headg+3,'rotation',90);
            end
        catch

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
print(f,'Figure_21','-djpeg',['-r',num2str(300)]) %save file