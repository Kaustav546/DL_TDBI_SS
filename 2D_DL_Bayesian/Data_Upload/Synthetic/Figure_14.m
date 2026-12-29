clc; clear; close all;

% Model limits for
yl = -140;   yr = 140;   zu = -3;  zd = 50;
% Ticks labels
ytickks = -200:50:200;     ztickks = 0:10:40;
% Marker size propoerties
marksize = 2;  markstyle = 'v';
% ylabel to right hand side, working as headings.
fnt_ticks = 12;  fnt_label = 12;  fnt_headg = 12;

[ha, pos] = tight_subplot(4,3,[.03 .03],[.15 .06],[.06 .05]);
close all

figure1 = figure;
set(gcf,'PaperPositionMode','auto')
set(figure1, 'Position', [0 0 1000 750])
text_array = ['a','e','i','m';
              'b','f','j','n';
              'c','g','k','o',;
              'd','h','l','p'];
k = 0;
for j = 1:4
    for i = 1:3

        % let them load multiple times, doesnt matter much
        if i == 1
            load([pwd,'\Data_No_SS_Inv_Yes_SS\processed_NS_SY.mat'])
        elseif i == 2
            load([pwd,'\Data_SS_Inv_No_SS\processed_YS_SN.mat'])
        elseif i == 3
            load([pwd,'\Data_SS_Inv_Yes_SS\processed_YS_SY.mat'])
        end

        k = k + 1;
        pv = pos{k};
        subplot{k} = axes('Position',pv,'Parent',figure1,...
            'XTick',ytickks,'XMinorTick','on',...
            'YTick',ztickks,'YMinorTick','on','YDir','reverse',...
            'TickDir','in','MinorGridLineStyle','none',...
            'FontSize',fnt_ticks);
        
        if j <= 3
            set(gca, 'XTickLabel',[]);
            set(gca,'CLim', [0.7 3.3])
            colormap(subplot{k}, flipud(jet(256)))
        else
            set(gca,'CLim', [0. 1.0])
            colormap(subplot{k}, flipud(jet(32)))
        end

        xlim(subplot{k},[yl yr]);    ylim(subplot{k},[zu zd]);
        box(subplot{k},'on');        hold(subplot{k},'all');
        
        temp = models{j};  temp(end+1,:) = temp(end,:); temp(:,end+1) = temp(:,end);
        h = pcolor(CData.ygrid, CData.zgrid, temp'); clear temp
        set(h,'EdgeColor','none');
        shading interp

        mt_sites = CData.MT.cord.y/1000;
        plot(mt_sites,0*mt_sites-1,'kv','markersize',marksize, 'MarkerFaceColor','k');

        set(gca,'layer','top');

        
        if i == 1
            ylabel('z [km]','FontWeight','bold','FontSize',fnt_headg+2)
        else
            set(gca, 'YTickLabel', []);
        end
        if j == 4
            xlabel('y [km]','FontWeight','bold','FontSize',fnt_headg+2)
        else
            set(gca, 'XTickLabel', []);
        end

        if i == 1
            text(yl-40,-5,['(',text_array(j,i),')'],'FontWeight','bold','FontSize',fnt_headg+2)
        else
            text(yl-25,-5,['(',text_array(j,i),')'],'FontWeight','bold','FontSize',fnt_headg+2)
        end
        % c.Label.FontSize = 8;
        % c.FontSize = 8;
        set(gca,'layer','top');
        

        plot([-60 -20 -20 -60 -60],[2.96 2.96 13.552 13.552 2.96],'-k');
        plot([20 60 60 20 20],[2.96 2.96 13.552 13.552 2.96],'-k');
        plot([-60 -20 -20 -60 -60],[23.599 23.599 40.961 40.961 23.599],'-k');
        plot([20 60 60 20 20],[23.599 23.599 40.961 40.961 23.599],'-k');

        if j == 1
            if i == 1
                text(-20,-18,'Noisy Data ','FontWeight','bold','FontSize',fnt_headg)
                text(-70,-10,'Static Shift Inversion','FontWeight','bold','FontSize',fnt_headg)
            elseif i == 2
                text(-100,-18,'Static Shifted + Noisy Data ','FontWeight','bold','FontSize',fnt_headg)
                text(-90,-10,'No Static Shift Inversion','FontWeight','bold','FontSize',fnt_headg)
            elseif i == 3
                text(-100,-18,'Static Shifted + Noisy Data ','FontWeight','bold','FontSize',fnt_headg)
                text(-70,-10,'Static Shift Inversion','FontWeight','bold','FontSize',fnt_headg)
            end
        end

        epss = 0.05;
        if j == 1 && i == 1
            c = colorbar('southoutside');
            c.Position = [0.25 0.06 pos{1}(3)-1*epss 0.02];
            c.Label.String = 'Mean/ Median/ Mode of log_1_0 \rho [\Omega\cdotm] ';
            c.Ticks = 0:4;
            c.Label.FontSize = 10;
            c.FontSize = 10;
            c.Label.Position = [2.0000 -1.4 0];
        elseif j == 4 && i == 3
            c = colorbar('southoutside');
            c.Position = [0.55 0.06 pos{2}(3)-1*epss 0.02];
            c.Label.String = 'SD of log_1_0 \rho [\Omega\cdotm] ';
            c.Ticks = 0:0.2:1;
            c.Label.FontSize = 10;
            c.FontSize = 10;
            c.Label.Position = [0.5000 -1.4 0];
        end    

        if i == 3
            loc_x = +150;  loc_y = 15;
            if j == 1
                text(loc_x,loc_y,'Mean','FontWeight','bold','FontSize',fnt_headg+2,'Rotation',-90)
            elseif j == 2
                text(loc_x,loc_y,'Median','FontWeight','bold','FontSize',fnt_headg+2,'Rotation',-90)
            elseif j == 3
                text(loc_x,loc_y,'Mode','FontWeight','bold','FontSize',fnt_headg+2,'Rotation',-90)
            elseif j == 4
                text(loc_x,loc_y,'SD','FontWeight','bold','FontSize',fnt_headg+2,'Rotation',-90)
            end
        end

    end
end
f = gcf; %f is the handle of the figure you want to export
print(f,'Figure_14','-djpeg',['-r',num2str(300)]) %save file
% save('processed_sy.mat','models_dcr','models','dcr')


