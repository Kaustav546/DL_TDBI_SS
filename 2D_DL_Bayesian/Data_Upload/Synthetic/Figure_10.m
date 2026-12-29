clc; clear; close all;

% Model limits for
yl = -130;   yr = 130;   zu = -3;  zd = 50;
% Ticks labels
ytickks = -100:50:100;     ztickks = 0:10:40;
% Marker size propoerties
marksize = 1;  markstyle = 'v';
% ylabel to right hand side, working as headings.
fnt_ticks = 12;  fnt_label = 11;  fnt_headg = 12;

[ha, pos] = tight_subplot(6,2,[.025 .03],[.1 .025],[.08 .05]);
close all

figure1 = figure;
set(gcf,'PaperPositionMode','auto')
set(figure1, 'Position', [0 0 700 900])
% text_array = ['a','b','c','d','e','f','g','h','i','j','k','l','m','n','o','p'];

text_array = ['a','f','b','g','c','h','d','i','e','j','k','o','d','h','l','p'];

load([pwd,'\No_Static_DL\processed_data_DL.mat'])
CData1 = CData;    models_1 = models;
load([pwd,'\No_Static_FD\processed_data_FD.mat'])
CData2 = CData;    models_2 = models;

for j = 1:2
    for i = 2:5
        k = (i-1)*2 + j;

        pv = pos{k};
        subplot = axes('Position',pv,'Parent',figure1,...
            'XTick',ytickks,'XMinorTick','on',...
            'YMinorTick','on',...
            'TickDir','in','MinorGridLineStyle','none',...
            'FontSize',fnt_ticks);
        box(subplot,'on');        hold(subplot,'all');

        % plot the certical contact lines
        if j == 1
            plot([-200 -60 -60 -20 -20 20 20 60 60 200],...
                [2   2   1    1   2  2  3  3  2  2  ],'-k','LineWidth',1.2)
        elseif j == 2
            plot([-200 -60 -60 -20 -20 20 20 60 60 200],...
                [2   2   3    3   2  2  1  1  2  2  ],'-k','LineWidth',1.2)
        end
        % Now i need to plot two line along the central pofile
        disp([k i-1])
        temp = models_1{i-1};   temp(end+1,:) = temp(end,:); temp(:,end+1) = temp(:,end);
        temp1 = models_2{i-1};  temp1(end+1,:) = temp1(end,:); temp1(:,end+1) = temp1(:,end);
        if j == 1
            plot(CData1.ygrid, temp(:,9), '--k','LineWidth',1.2);
            plot(CData2.ygrid, temp1(:,9), ':k','LineWidth',1.5);
        elseif j == 2
            plot(CData1.ygrid, temp(:,33), '--k','LineWidth',1.2); clear temp
            plot(CData2.ygrid, temp1(:,33), ':k','LineWidth',1.5);
        end

        if i <= 5
            set(gca, 'XTickLabel',[]);
        end

        if i <= 4
            if j == 1
                ylabel('log_1_0 \rho [\Omega\cdotm]','FontWeight','bold','FontSize',fnt_headg)
            end
            ylim(subplot,[0.7 3.6]);
        else
            if j == 1
                ylabel('log_1_0 \rho [\Omega\cdotm]','FontWeight','bold','FontSize',fnt_headg)
            end
            ylim(subplot,[0 0.7]);
        end
        if i <= 3
            set(gca, 'XTickLabel',[]);
        end
        if i <= 4
            text(yl-25,3.9,['(',text_array(k),')'],'FontWeight','bold','FontSize',fnt_headg+2)
        else
            text(yl-15,0.75,['(',text_array(k),')'],'FontWeight','bold','FontSize',fnt_headg+2)
        end
        if j == 2
            if i <= 5
                set(gca, 'YTickLabel',[]);
            end
            if i <= 5
                set(gca, 'XTickLabel',[]);
            end
        end
        xlim(subplot,[yl yr]);  %   ylim(subplot,[zu zd]);

        if i == 5
            plot([-60 -60],[0.0 3.5],'-.k','LineWidth',1.0);
            plot([-20 -20],[0.0 3.5],'-.k','LineWidth',1.0);
            plot([60 60],[0.0 3.5],'-.k','LineWidth',1.0);
            plot([20 20],[0.0 3.5],'-.k','LineWidth',1.0);
        end
        if j == 2
            loc_x = +145;  loc_y1 = 2.5;  loc_y2 = 0.5;  
            if i == 1
                text(loc_x,10,'True Model','FontWeight','bold','FontSize',fnt_headg,'Rotation',-90)
            elseif i == 2
                text(loc_x,loc_y1,'Mean','FontWeight','bold','FontSize',fnt_headg,'Rotation',-90)
            elseif i == 3
                text(loc_x,loc_y1,'Median','FontWeight','bold','FontSize',fnt_headg,'Rotation',-90)
            elseif i == 4
                text(loc_x,loc_y1,'Mode','FontWeight','bold','FontSize',fnt_headg,'Rotation',-90)
            elseif i == 5
                text(loc_x,loc_y2,'SD','FontWeight','bold','FontSize',fnt_headg,'Rotation',-90)
            elseif i == 6
                text(loc_x,loc_y1,'ModEM','FontWeight','bold','FontSize',fnt_headg,'Rotation',-90)
            end
        end
    end
end
ytickks = -100:50:100;     ztickks = 0:10:40;

for j = 1:1
    M1 = ReadModel('DL_model_4_blk.dat');
    pv = pos{j};
    pv = [0.31 0.87 pos{j}(3) pos{j}(4)];
    subplot = axes('Position',pv,'Parent',figure1,...
        'XTick',ytickks,'XMinorTick','on',...
        'YTick',ztickks,'YMinorTick','on','YDir','reverse',...
        'TickDir','in','MinorGridLineStyle','none',...
        'FontSize',fnt_ticks);

    xlim(subplot,[yl yr]);    ylim(subplot,[zu zd]);
    box(subplot,'on');        hold(subplot,'all');
    colormap(subplot, flipud(jet(256)))


    h = pcolor(M1.y(1:end-1)/1000,M1.z(1:end-1)/1000,log10(M1.reg)');
    set(h,'EdgeColor','none');

    set(gca,'CLim', [0.7 3.3])
    mt_sites = CData.MT.cord.y/1000;
    plot(mt_sites,0*mt_sites-1,'kv','markersize',marksize, 'MarkerFaceColor','k');

    if j == 1
        plot([-200 200],[8 8],':k','LineWidth',1.5);
        plot([-200 200],[32 32],':k','LineWidth',1.5);
    else
        plot([-200 200],[32 32],':k','LineWidth',1.5);
    end
    plot([-60 -20 -20 -60 -60],[2.96 2.96 13.552 13.552 2.96],'-k');
    plot([20 60 60 20 20],[2.96 2.96 13.552 13.552 2.96],'-k');
    plot([-60 -20 -20 -60 -60],[23.599 23.599 40.961 40.961 23.599],'-k');
    plot([20 60 60 20 20],[23.599 23.599 40.961 40.961 23.599],'-k');
    if j == 1
        ylabel('z [km]','FontWeight','bold','FontSize',fnt_headg)
    end
    set(gca,'layer','top');
    if j == 2
        set(gca,'XTickLabel',[],'YTickLabel',[]);
        text(loc_x,5,'True Model','FontWeight','bold','FontSize',fnt_headg,'Rotation',-90)
    end
    if j == 1
        text(yl-35,0,'(a)','FontWeight','bold','FontSize',fnt_headg)
    else
        text(yl-15,-9,'(k)','FontWeight','bold','FontSize',fnt_headg)
    end
    % if j == 1
    %     text(-95,-8,'Inversion with DL-based solver','FontWeight','bold','FontSize',fnt_headg)
    % else
    %     text(-95,-8,'Inversion with FD-based solver','FontWeight','bold','FontSize',fnt_headg)
    % end

end

M1 = ReadModel('Model_MT_059.dat');
for j = 1:2
    pv = pos{10+j};
    
    subplot = axes('Position',pv,'Parent',figure1,...
        'XTick',ytickks,'XMinorTick','on',...
        'YMinorTick','on',...
        'TickDir','in','MinorGridLineStyle','none',...
        'FontSize',fnt_ticks);
    box(subplot,'on');        hold(subplot,'all');

    % Now i need to plot two line along the central pofile
    if j == 1
        plot(M1.y(1:end-1)/1000, log10(M1.reg(:,17)), '--k','LineWidth',1.2);
    else
        plot(M1.y(1:end-1)/1000, log10(M1.reg(:,28)), '--k','LineWidth',1.2); clear temp
    end

    xlabel('y [km]','FontWeight','bold','FontSize',fnt_headg)
    if j == 1
        ylabel('log_1_0 \rho [\Omega\cdotm]','FontWeight','bold','FontSize',fnt_headg)
    end
    ylim(subplot,[0.7 3.35]);
    xlim(subplot,[yl yr]);

    if j == 1
        text(yl-15,3.5,'(f)','FontWeight','bold','FontSize',fnt_headg)
        plot([-200 -60 -60 -20 -20 20 20 60 60 200],...
            [2   2   1    1   2  2  3  3  2  2  ],'-k','LineWidth',1.2)
    else
        plot([-200 -60 -60 -20 -20 20 20 60 60 200],...
            [2   2   3    3   2  2  1  1  2  2  ],'-k','LineWidth',1.2)
        text(yl-15,3.5,'(k)','FontWeight','bold','FontSize',fnt_headg)
    end
    if j == 2
        set(gca,'YTickLabel',[]);
    end
    if j == 2
        text(loc_x,loc_y1,'ModEM','FontWeight','bold','FontSize',fnt_headg,'Rotation',-90)
    end
end
% annotation(figure1,'line',[0.00 1],[0.239 0.239],...
%     'LineStyle',':','LineWidth',1.5);

annotation(figure1,'line',[0.38 0.42],[0.055 0.055],'LineStyle','-','Color','k','LineWidth',1.2);
annotation(figure1,'line',[0.38 0.42],[0.035 0.035],'LineStyle','--','Color','k','LineWidth',1.2);
annotation(figure1,'line',[0.38 0.42],[0.015 0.015],'LineStyle',':','Color','k','LineWidth',1.5);
% annotation(figure1,'line',[0.34 0.37],[0.14 0.14],'LineStyle','-','Color','r');
% annotation(figure1,'line',[0.38 0.41],[0.14 0.14],'LineStyle','-','Color','b');

text(-185, -0.2, 'True Model','Fontsize',11);
text(-185, -0.6, 'DL Solver','Fontsize',11);
text(-185, -1.1, 'FD Solver','Fontsize',11);
% text(-345, 60, 'ModEM','Fontsize',10);

annotation(figure1,'line',[0.56 0.60],[0.035 0.035],'LineStyle','--','Color','k','LineWidth',1.2);
annotation(figure1,'line',[0.56 0.60],[0.015 0.015],'LineStyle','-.','Color','k','LineWidth',1.2);

text(-75, -0.6, 'ModEM','Fontsize',11);
text(-75, -1.1, 'Interface Position','Fontsize',11);

print(gcf,fullfile(pwd,'4blk_models_S2'),'-djpeg',['-r',num2str(600)]) %save file
