clc; clear; close all;

% Model limits for
yl = -130;   yr = 130;   zu = -3;  zd = 50;
% Ticks labels
ytickks = -200:50:200;     ztickks = 0:10:zd;
% Marker size propoerties
marksize = 2;  markstyle = 'v';
% ylabel to right hand side, working as headings.
fnt_ticks = 12;  fnt_label = 12;  fnt_headg = 12;

[ha, pos] = tight_subplot(5,2,[.015 .03],[.10 .09],[.06 .05]);
close all

figure1 = figure;
set(gcf,'PaperPositionMode','auto')
set(figure1, 'Position', [0 0 1000 1000])
text_array = ['a','e';
    'b','f';
    'c','g',;
    'd','h'
    ' ','i'];
k = 0;

load('site_names.mat', "sites_name", "cord");
mt_sites = cord;

% read the traditional inversion file
M1 = ReadModel('C_NLCG_059.rho',[]);


for j = 1:5
    for i = 1:2

        % let them load multiple times, doesnt matter much
        if i == 1
            load('processed_data_org.mat')
            mt_sites = sort(CData.MT.cord.y/1000);
        elseif i == 2
            load('processed_data_cor.mat')
            mt_sites = sort(CData.MT.cord.y/1000);
        end

        k = k + 1;

        if k == 9
            continue
        end

        pv = pos{k};
        subplot{k} = axes('Position',pv,'Parent',figure1,...
            'XTick',ytickks,'XMinorTick','on',...
            'YTick',ztickks,'YMinorTick','on','YDir','reverse',...
            'TickDir','in','MinorGridLineStyle','none',...
            'FontSize',fnt_ticks);

        if j ~= 4
            set(gca,'CLim', [0.0 3.0])
            colormap(subplot{k}, flipud(jet(256)))
        else
            set(gca,'CLim', [0. 1.5])
            colormap(subplot{k}, flipud(jet(32)))
        end

        if j <= 3
            set(gca, 'XTickLabel',[]);
        elseif j == 4 && i == 2
            set(gca, 'XTickLabel',[]);
        end

        xlim(subplot{k},[yl yr]);    ylim(subplot{k},[zu zd]);
        box(subplot{k},'on');        hold(subplot{k},'all');

        if k <= 9
            temp = models{j};  temp(end+1,:) = temp(end,:); temp(:,end+1) = temp(:,end);
            h = pcolor(CData.ygrid, CData.zgrid, temp'); clear temp
        else
            h = pcolor(M1.y(1:end-1)/1000 + 10,M1.z(1:end-1)/1000,log10(M1.reg)');
        end
        set(h,'EdgeColor','none');
        shading interp

        
        plot(mt_sites,0*mt_sites-1,'kv','markersize',marksize, 'MarkerFaceColor','k');

        if j == 1
            for is = 1:23
                text(mt_sites(is), -4,sites_name{is},'FontWeight','normal','FontSize',10,'Rotation',90)
            end
        end
        set(gca,'layer','top');

        if i == 1
            ylabel('z [km]','FontWeight','bold','FontSize',14)
        end
        if i == 2 && j <= 4
            set(gca, 'YTickLabel', []);
        end

        if (j == 4 && i == 1 ) || (j == 5 && i == 2)
            xlabel('y [km]','FontWeight','bold','FontSize',14)
        end

        if i == 1
            text(yl-35,-8,['(',text_array(j,i),')'],'FontWeight','bold','FontSize',14)
        else
            text(yl-15,-8,['(',text_array(j,i),')'],'FontWeight','bold','FontSize',14)
        end

        if j == 1
            if i == 1
                text(-50,-30,'COPROD2: Original Data','FontWeight','bold','FontSize',fnt_headg)
                text(-45,-25,'Static Shift Inversion','FontWeight','bold','FontSize',fnt_headg)
            elseif i == 2
                text(-80,-30,'COPROD2: Static Corrected Data','FontWeight','bold','FontSize',fnt_headg)
                text(-60,-25,'No Static Shift Inversion','FontWeight','bold','FontSize',fnt_headg)
            end
        end

        epss = 0.05;
        if j == 1 && i == 1
            c = colorbar('southoutside');
            c.Position = [0.1 0.185 0.3 0.02];
            c.Label.String = 'Mean/ Median/ Mode of log_1_0 \rho [\Omega\cdotm] ';
            c.Ticks = 0:4;
            c.Label.FontSize = 12;
            c.FontSize = 12;
            c.Label.Position = [1.5 -1.4 0];
        elseif j == 4 && i == 2
            c = colorbar('southoutside');
            c.Position = [0.1 0.10 0.3 0.02];
            c.Label.String = 'SD of log_1_0 \rho [\Omega\cdotm] ';
            c.Ticks = 0:0.25:1.5;
            c.Label.FontSize = 12;
            c.FontSize = 12;
            c.Label.Position = [0.7500 -1.4 0];
        end

        if i == 2
            loc_x = +140;  loc_y = 15;
            if j == 1
                text(loc_x,loc_y,'Mean','FontWeight','bold','FontSize',14,'Rotation',-90)
            elseif j == 2
                text(loc_x,loc_y,'Median','FontWeight','bold','FontSize',14,'Rotation',-90)
            elseif j == 3
                text(loc_x,loc_y,'Mode','FontWeight','bold','FontSize',14,'Rotation',-90)
            elseif j == 4
                text(loc_x,loc_y,'SD','FontWeight','bold','FontSize',14,'Rotation',-90)
            elseif j == 5
                text(loc_x,loc_y,'ModEM','FontWeight','bold','FontSize',14,'Rotation',-90)
            end
        end

    end
end
f = gcf; %f is the handle of the figure you want to export
print(f,'Figure_19','-djpeg',['-r',num2str(300)]) %save file
% save('processed_sy.mat','models_dcr','models','dcr')


