clc; clear; close all;

% Model limits for
yl = -130;   yr = 130;   zu = -3;  zd = 50;
% Ticks labels
ytickks = -100:50:100;     ztickks = 0:10:40;
% Marker size propoerties
marksize = 1;  markstyle = 'v';
% ylabel to right hand side, working as headings.
fnt_ticks = 12;  fnt_label = 14;  fnt_headg = 14;

[ha, pos] = tight_subplot(5,2,[.03 .03],[.07 .05],[.06 .06]);
close all

figure1 = figure;
set(gcf,'PaperPositionMode','auto')
set(figure1, 'Position', [0 0 800 800])
% text_array = ['a','b','c','d','e','f','g','h','i','j','k','l','m','n','o','p'];

text_array = ['a','e','b','f','c','g','d','h','c','g','k','o','d','h','l','p'];

k = 0;
for j = 1:2
    if j == 1
        load([pwd,'\No_Static_DL\processed_data_DL.mat'])
    elseif j == 2
        load([pwd,'\No_Static_FD\processed_data_FD.mat'])
    end
    for i = 1:4
        k = (i-1)*2 + j;
        pv = pos{k};
        subplot{k} = axes('Position',pv,'Parent',figure1,...
            'XTick',ytickks,'XMinorTick','on',...
            'YTick',ztickks,'YMinorTick','on','YDir','reverse',...
            'TickDir','in','MinorGridLineStyle','none',...
            'FontSize',fnt_ticks);

        xlim(subplot{k},[yl yr]);    ylim(subplot{k},[zu zd]);
        box(subplot{k},'on');        hold(subplot{k},'all');

        temp = models{i};  temp(end+1,:) = temp(end,:); temp(:,end+1) = temp(:,end);
        h = pcolor(CData.ygrid, CData.zgrid, temp'); clear temp
        set(h,'EdgeColor','none');
        % shading interp

        mt_sites = CData.MT.cord.y/1000;
        plot(mt_sites,0*mt_sites-1,'kv','markersize',marksize, 'MarkerFaceColor','k');

        set(gca,'layer','top');

        if i == 4 && j == 1
            xlabel('y [km]','FontWeight','bold','FontSize',fnt_headg)
        end
        if j == 1
            ylabel('z [km]','FontWeight','bold','FontSize',fnt_headg)
        end
        if i <= 3
            set(gca, 'XTickLabel',[]);
            set(gca,'CLim', [0.7 3.3])
            colormap(subplot{k}, flipud(jet(256)))
        else
            set(gca,'CLim', [0. 0.5])
            colormap(subplot{k}, flipud(jet(32)))
        end

        if j == 2 
            set(gca, 'YTickLabel',[]);
        end
        if j == 2 && i == 4
            set(gca, 'XTickLabel',[]);
        end
        if j == 1
            text(yl-25,-10,['(',text_array(k),')'],'FontWeight','bold','FontSize',fnt_headg+1)
        else
            text(yl-18,-10,['(',text_array(k),')'],'FontWeight','bold','FontSize',fnt_headg+1)
        end

        epss = 0.05;
        if j == 1 && i == 1
            c = colorbar('southoutside');
            c.Position = [pos{1}(1)+epss 0.16 pos{1}(3)-2*epss 0.02];
            c.Label.String = 'Mean/ Median/ Mode of log_1_0 \rho [\Omega\cdotm] ';
            c.Ticks = 0:4;
            c.Label.FontSize = 12;
            c.FontSize = 11;
            c.Label.Position = [2.0000 -1.4 0];
        elseif j == 1 && i == 4
            c = colorbar('southoutside');
            c.Position = [pos{1}(1)+epss 0.06 pos{2}(3)-2*epss 0.02];
            c.Label.String = 'SD of log_1_0 \rho [\Omega\cdotm] ';
            c.Ticks = 0:0.2:1;
            c.Label.FontSize = 12;
            c.FontSize = 11;
            c.Label.Position = [0.25000 -1.4 0];
        end
        plot([-60 -20 -20 -60 -60],[2.96 2.96 13.552 13.552 2.96],'-k');
        plot([20 60 60 20 20],[2.96 2.96 13.552 13.552 2.96],'-k');
        plot([-60 -20 -20 -60 -60],[23.599 23.599 40.961 40.961 23.599],'-k');
        plot([20 60 60 20 20],[23.599 23.599 40.961 40.961 23.599],'-k');

        if i == 1 && j == 1
            text(-110,-8,'Inversion with DL-based solver','FontWeight','bold','FontSize',fnt_headg+1)
        end
        if i == 1 && j == 2
            text(-110,-8,'Inversion with FD-based solver','FontWeight','bold','FontSize',fnt_headg+1)
        end
        if j == 2
            loc_x = +140;  loc_y = 10;
            if i == 1
                text(loc_x,loc_y,'Mean','FontWeight','bold','FontSize',fnt_headg+2,'Rotation',-90)
            elseif i == 2
                text(loc_x,loc_y,'Median','FontWeight','bold','FontSize',fnt_headg+2,'Rotation',-90)
            elseif i == 3
                text(loc_x,loc_y,'Mode','FontWeight','bold','FontSize',fnt_headg+2,'Rotation',-90)
            elseif i == 4
                text(loc_x,loc_y,'SD','FontWeight','bold','FontSize',fnt_headg+2,'Rotation',-90)
            end
        end
    end
end
ytickks = -100:50:100;     ztickks = 0:10:40;

M1 = ReadModel('Model_MT_059.dat');
pv = pos{10};
subplot = axes('Position',pv,'Parent',figure1,...
    'XTick',ytickks,'XMinorTick','on',...
    'YTick',ztickks,'YMinorTick','on','YDir','reverse',...
    'TickDir','in','MinorGridLineStyle','none',...
    'FontSize',fnt_ticks);

xlim(subplot,[yl yr]);    ylim(subplot,[zu zd]);
box(subplot,'on');        hold(subplot,'all');
colormap(subplot, flipud(jet(256)))
% colormap(flipud(colormap('jet')));

h = pcolor(M1.y(1:end-1)/1000,M1.z(1:end-1)/1000,log10(M1.reg)');
set(h,'EdgeColor','none');

set(gca,'CLim', [0.7 3.3])
mt_sites = CData.MT.cord.y/1000;
plot(mt_sites,0*mt_sites-1,'kv','markersize',marksize, 'MarkerFaceColor','k');

% plot([-200 200],[8 8],'--b','LineWidth',1.2);
% plot([-200 200],[32 32],'--m','LineWidth',1.2);

plot([-60 -20 -20 -60 -60],[2.96 2.96 13.552 13.552 2.96],'-k');
plot([20 60 60 20 20],[2.96 2.96 13.552 13.552 2.96],'-k');
plot([-60 -20 -20 -60 -60],[23.599 23.599 40.961 40.961 23.599],'-k');
plot([20 60 60 20 20],[23.599 23.599 40.961 40.961 23.599],'-k');

set(gca,'layer','top');
xlabel('y [km]','FontWeight','bold','FontSize',fnt_headg)
ylabel('z [km]','FontWeight','bold','FontSize',fnt_headg)

text(loc_x,loc_y,'ModEM','FontWeight','bold','FontSize',fnt_headg,'Rotation',-90)
text(yl-15,-8,'(i)','FontWeight','bold','FontSize',fnt_headg)

print(gcf,'Figure_9','-djpeg',['-r',num2str(600)]) %save file
