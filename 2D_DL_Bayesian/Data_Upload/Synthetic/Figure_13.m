%This script plots the contour maps of observed and predicted responses for
%each frequency. The user need to input the original data file and the
%response file.
clc;    clear; close all;

observed_name = '4_block_data_Z_64_stat.dat';  % % Blue color say computed (RB)

[CP, MT] = Read_Data_MT(observed_name, []);

for i=1:CP.MT.nfreq
    Rhoxyo(i,:) = ((abs(squeeze(MT.data(:,1,i)))).^2)/(CP.MT.omega(i) * CP.mu0);
    Rhoyxo(i,:) = ((abs(squeeze(MT.data(:,2,i)))).^2)/(CP.MT.omega(i) * CP.mu0);

    Phsxyo(i,:) = atan2d(CP.MT.isign*imag(squeeze(MT.data(:,1,i))), real(squeeze(MT.data(:,1,i))));
    Phsyxo(i,:) = 180+atan2d(CP.MT.isign*imag(squeeze(MT.data(:,2,i))), real(squeeze(MT.data(:,2,i))));

    % error for rho and phase
    c1 = squeeze(Rhoxyo(i,:)); c2 = (squeeze(MT.err(:,1,i))).';   c3 = abs(squeeze(MT.data(:,1,i))).';
    Rxy(i,:) = 2 * c3 .* (c2 ./ (CP.MT.omega(i) * CP.mu0));
    c1 = squeeze(Rhoyxo(i,:)); c2 = (squeeze(MT.err(:,2,i))).';   c3 = abs(squeeze(MT.data(:,2,i))).';
    Ryx(i,:) = 2 * c3 .* (c2 ./ (CP.MT.omega(i) * CP.mu0));

    c2 = (squeeze(MT.err(:,1,i))).';   c3 = abs(squeeze(MT.data(:,1,i))).';
    Pxy(i,:) = (c2 ./ c3)/pi*180;
    c2 = (squeeze(MT.err(:,2,i))).';   c3 = abs(squeeze(MT.data(:,2,i))).';
    Pyx(i,:) = (c2 ./ c3)/pi*180;
end

id = CP.MT.id(:,1:2,:); id = find(id==1);
obs = MT.data(:,1:2,:);   err = MT.err(:,1:2,:);
obs = obs(id);  err = err(id);  npts = 2*length(id);

load([pwd, '\No_Static_FD\Fwd_Response.mat'])
nmodel_fwd = size(Data_pred.MTdata,1);
for k = 1:nmodel_fwd
    MT.data = squeeze(Data_pred.MTdata(k,:,:,:));

    prd = MT.data(id);
    for i=1:CP.MT.nfreq
        Rhoxyp(k,i,:) = ((abs(squeeze(MT.data(:,1,i)))).^2)/(CP.MT.omega(i) * CP.mu0);
        Rhoyxp(k,i,:) = ((abs(squeeze(MT.data(:,2,i)))).^2)/(CP.MT.omega(i) * CP.mu0);

        Phsxyp(k,i,:) = atan2d(CP.MT.isign*imag(squeeze(MT.data(:,1,i))), real(squeeze(MT.data(:,1,i))));
        Phsyxp(k,i,:) = 180+atan2d(CP.MT.isign*imag(squeeze(MT.data(:,2,i))), real(squeeze(MT.data(:,2,i))));
    end
end

modem = true;
if modem == true
    [~, MT] = Read_Data_MT('MT_Data_Model_059.dat', []);
    for i=1:CP.MT.nfreq
        Rhoxym(i,:) = ((abs(squeeze(MT.data(:,1,i)))).^2)/(CP.MT.omega(i) * CP.mu0);
        Rhoyxm(i,:) = ((abs(squeeze(MT.data(:,2,i)))).^2)/(CP.MT.omega(i) * CP.mu0);
        Phsxym(i,:) = atan2d(CP.MT.isign*imag(squeeze(MT.data(:,1,i))), real(squeeze(MT.data(:,1,i))));
        Phsyxm(i,:) = 180+atan2d(CP.MT.isign*imag(squeeze(MT.data(:,2,i))), real(squeeze(MT.data(:,2,i))));
    end
end
per=CP.MT.T;
% Plot the misfit images
per_min = 0.04;      per_max = 2000;
phs_min = 0;         phs_max = 90;

rho_min = 5;        rho_max =  1000;
% rho_min = 15;   rho_max = 200;
rho_yy_ticks = [1E-3, 1E-2, 1E-1, 1E0, 1E1, 1E2, 1E3, 1E4, 1E5];
rho_xx_ticks = 10.^(-5:1:4);% [1E-5, 1E-4, 1E-3,1E-2, 1E-1, 1E0, 1E1, 1E2, 1E3];

phs_yy_ticks = [-180 -90 0 +90 +180];
phs_xx_ticks = 10.^(-5:1:4);% [1E-5, 1E-4, 1E-3,1E-2, 1E-1, 1E0, 1E1, 1E2, 1E3];

fnt_tick=9; fnt_label=9;fnt_title=9;

indx = [22 32 40 45 22 32 40 45];
k = 0;
for ipanel = 1:1 % size(indx,1)
    %parameters for figure and panel size
    %  [ha, pos] = tight_subplot(Nh, Nw,   gap,      marg_h,      marg_w)
    [ha, pos] = tight_subplot(4, 4, [.04 .03], [0.2 0.05], [0.07 0.02]);
    close all;
    figure1 = figure;
    set(gcf,'PaperPositionMode','auto')
    set(figure1, 'Position', [0 0 800 600])

    ip = 0;
    for icol = 1:4
        try
            % rho xy and yx
            k = indx(ipanel, icol);
            Rho_err = [Rxy(:,k) Ryx(:,k)];
            Phs_err = [Pxy(:,k) Pyx(:,k)];

            Rho_obs = [Rhoxyo(:,k) Rhoyxo(:,k)];
            Phs_obs = [Phsxyo(:,k) Phsyxo(:,k)];
            if modem == true
                Rho_mod = [Rhoxym(:,k) Rhoyxm(:,k)];
                Phs_mod = [Phsxym(:,k) Phsyxm(:,k)];
            end
            for imodel = 1:nmodel_fwd
                Rho_prd{imodel} = [Rhoxyp(imodel,:,k)' Rhoyxp(imodel,:,k)'];
                Phs_prd{imodel} = [Phsxyp(imodel,:,k)' Phsyxp(imodel,:,k)'];
            end

            % RHO XY
            pv = pos{icol};
            subplot = axes('Position',pv,'Parent',figure1);
            hold on
            box on
            ind1 = intersect(find(Phs_obs(:,1)~=0),find(Phs_obs(:,1)~=180));
            h = errorbar(per(ind1), Rho_obs(ind1,1), Rho_err(ind1,1), 'sk','markersize',3);
            h.CapSize = 0;
            ylim manual
            h.LData = h.YData - max(eps,h.YData-h.LData);

            for imodel = 1:nmodel_fwd
                rh_prd = Rho_prd{imodel};
                plot(per(ind1), rh_prd(ind1,1),'-k','markersize',3,'LineWidth',0.01);
            end
            if modem == true
                plot(per(ind1), Rho_mod(ind1,1),'--k','markersize',3,'LineWidth',1);
            end
            axis([per_min per_max rho_min rho_max]);
            if icol == 1
                set(gca,'xTick', rho_xx_ticks,'yTick',rho_yy_ticks,...
                    'XScale','log','YScale','log','xticklabel',[],...
                    'TickDir','in','TickLength',[0.02 0.03],'FontSize',fnt_tick)
            else
                set(gca,'xTick', rho_xx_ticks,'yTick',rho_yy_ticks,...
                    'XScale','log','YScale','log','xticklabel',[],'yticklabel',[],...
                    'TickDir','in','TickLength',[0.02 0.03],'FontSize',fnt_tick)
            end
            if icol == 1
                ylabel('{\rho^a_x_y [\Omega\cdotm]}','FontWeight','bold','FontSize',fnt_label)
            end
            hold off
            site_name = char(CP.MT.Stat.code{k});
            t = title(site_name((2:3)),'FontSize',fnt_title);
            tp = get(t, 'pos'); tp(2) = rho_max;  set(t, 'pos', tp);

            % PHASE XY
            pv = pos{icol+4};
            subplot = axes('Position',pv,'Parent',figure1);
            hold on
            box on
            h = errorbar(per(ind1), Phs_obs(ind1,1), Phs_err(ind1,1), 'sk','markersize',3);
            h.CapSize = 0;
            for imodel = 1:nmodel_fwd
                ph_prd = Phs_prd{imodel};
                semilogx(per(ind1), ph_prd(ind1,1),'-k','markersize',3,'LineWidth',0.01);
            end
            if modem == true
                semilogx(per(ind1), Phs_mod(ind1,1),'--k','markersize',3,'LineWidth',1);
            end
            axis([per_min per_max phs_min phs_max]);
            if icol == 1
                set(gca,'xTick', rho_xx_ticks,'xticklabel',[],'yTick',[0 30 60 90],...
                    'XScale','log','TickDir','in','TickLength',[0.02 0.03],'FontSize',fnt_tick);
            else
                set(gca,'xTick', rho_xx_ticks,'xticklabel',[],'yticklabel',[],'yTick',[0 45 90],...
                    'XScale','log','TickDir','in','TickLength',[0.02 0.03],'FontSize',fnt_tick);
            end
            if icol == 1
                ylabel('{\phi_x_y [deg.]}','FontWeight','bold','FontSize',fnt_label)
            end
            % RHO YX
            pv = pos{icol+8};
            subplot = axes('Position',pv,'Parent',figure1);
            hold on
            box on
            ind2 = intersect(find(Phs_obs(:,2)~=0),find(Phs_obs(:,2)~=180));
            h = errorbar(per(ind2), Rho_obs(ind2,2), Rho_err(ind2,2), 'sk','markersize',3);
            h.CapSize = 0;
            ylim manual
            h.LData = h.YData - max(eps,h.YData-h.LData);
            for imodel = 1:nmodel_fwd
                rh_prd = Rho_prd{imodel};
                plot(per(ind2), rh_prd(ind2,2),'-k','markersize',3,'LineWidth',0.01);
            end
            if modem == true
                plot(per(ind2), Rho_mod(ind1,2),'--k','markersize',3,'LineWidth',1);
            end
            if icol == 1
                set(gca,'xTick', rho_xx_ticks,'yTick',rho_yy_ticks,...
                    'XScale','log','YScale','log','xticklabel',[],...
                    'TickDir','in','TickLength',[0.02 0.03],'FontSize',fnt_tick)
            else
                set(gca,'xTick', rho_xx_ticks,'yTick',rho_yy_ticks,...
                    'XScale','log','YScale','log','xticklabel',[],'yticklabel',[],...
                    'TickDir','in','TickLength',[0.02 0.03],'FontSize',fnt_tick)
            end
            axis([per_min per_max rho_min rho_max]);
            if icol == 1
                ylabel('{\rho^a_y_x [\Omega\cdotm]}','FontWeight','bold','FontSize',fnt_label)
            end

            % PHASE YX
            pv = pos{icol+12};
            subplot = axes('Position',pv,'Parent',figure1);
            hold on
            box on
            h = errorbar(per(ind2), Phs_obs(ind2,2), Phs_err(ind2,2), 'sk','markersize',3);
            h.CapSize = 0;
            for imodel = 1:nmodel_fwd
                ph_prd = Phs_prd{imodel};
                semilogx(per(ind2), ph_prd(ind2,2),'-k','markersize',3,'LineWidth',0.01);
            end
            if modem == true
                semilogx(per(ind2), Phs_mod(ind2,2),'--k','markersize',3,'LineWidth',1);
            end
            if icol == 1
                set(gca,'xTick', rho_xx_ticks,'yTick',[0 30 60 90],...
                    'XScale','log','TickDir','in','TickLength',[0.02 0.03],'FontSize',fnt_tick);
            else
                set(gca,'xTick', rho_xx_ticks,'yTick',[0 45 90],'yticklabel',[],...
                    'XScale','log','TickDir','in','TickLength',[0.02 0.03],'FontSize',fnt_tick);
            end
            axis([per_min per_max phs_min phs_max]);
            xlabel('Period [s]','FontWeight','bold','FontSize',fnt_label)
            if icol == 1
                ylabel('{\phi_y_x [deg.]}','FontWeight','bold','FontSize',fnt_label)
            end
        catch
            % in case we have few number of sites then required for the
            % whole of the panel
        end
    end
    % Add the map of the site locations
    xl = -1;   xr = 1;   yl = -130;   yr = 130;
    h = axes('Position',[0.5 0.1 0.4 0.025],'Parent',figure1);
    box on

    hold on
    plot(CP.MT.cord.y/1000, CP.MT.cord.x/1000, 'LineStyle','none','Marker','o','MarkerSize',1,...
        'MarkerEdgeColor','black','MarkerFaceColor','black');
    try
        plot(CP.MT.cord.y(indx(ipanel,1:4))/1000, CP.MT.cord.x(indx(ipanel,1:4))/1000, ...
            'LineStyle','none','Marker','o','MarkerSize',2,...
            'MarkerEdgeColor','red','MarkerFaceColor','red');
    catch
    end
    xlabel('Distance [km]','FontWeight','bold','FontSize',fnt_label)
    % ylabel('Distance (km)','FontWeight','bold','FontSize',fnt_label)
    for i = 1:4
        try
            site_name = char(CP.MT.Stat.code{indx(ipanel,i)});
            if mod(i,2) == 0
                eps1 = 0.4; eps2 = 0.7;
                text(CP.MT.cord.y(indx(ipanel,i))/1000-eps1, CP.MT.cord.x(indx(ipanel,i))/1000-eps2, ...
                    site_name((2:3)),'FontSize',10,'Color','red')
            else
                eps1 = 0.4; eps2 = 0.7;
                text(CP.MT.cord.y(indx(ipanel,i))/1000-eps1, CP.MT.cord.x(indx(ipanel,i))/1000+eps2, ...
                    site_name((2:3)),'FontSize',10,'Color','red')
            end
        catch
        end
    end
    set(gca, 'YTick',0, 'XTick',-100:50:100,'TickDir','out',...
        'MinorGridLineStyle','none',...
        'FontWeight','bold','FontSize',fnt_tick);

    axis([yl yr xl xr]);
    hold off

    %% figure resolution
    rez=600;
    f=gcf;
    print(f,'Figure_13','-djpeg',['-r',num2str(rez)]) %save file
end