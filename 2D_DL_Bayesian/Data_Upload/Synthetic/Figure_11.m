clc; % close all;

load([pwd,'\No_Static_DL\vertical_PDF_Sy.mat'],'CData');

% bin interval for grids
y_interval = 1;     z_interval = 1;
% bins for log10(resistivity)
rho_interval = 0.05;

ygrid = CData.min_y:y_interval:CData.max_y;
% zgrid = 0:z_interval:10^CData.max_z/1000;
zgrid = CData.zgrid;

rhoBinEdges = CData.min_res_log : rho_interval : CData.max_res_log;
nRhobins = length(rhoBinEdges) - 1;
rhoBinEdgesplot = rhoBinEdges(1:end-1) + 0.5*(rhoBinEdges(2:end)-rhoBinEdges(1:end-1));

y_loc1 = -40;     y_loc2 = 40;     y_loc3 = 20;    y_loc4 = 80;  
ind1 = find(ygrid >= y_loc1);  ind1 = ind1(1);
ind2 = find(ygrid >= y_loc2);  ind2 = ind2(1);
% ind3 = find(ygrid >= y_loc3);  ind3 = ind3(1);
% ind4 = find(ygrid >= y_loc4);  ind4 = ind4(1);


if exist([pwd,'\No_Static_DL\vertical_PDF_Sy.mat'],'file')
    disp('data loaded ...')
    load([pwd,'\No_Static_DL\vertical_PDF_Sy.mat'],'posterior_rho','rho');
else
    load([pwd,'\No_Static_DL\processed_models.mat'],'rho_processed');
    % posteriori and entrophy evaluation
    [n,m,pp] = size(rho_processed);
    posterior_rho = zeros(2,pp,nRhobins);
    for j = 1:pp
        posterior_rho(1,j,:) = histcounts(rho_processed(:,ind1,j),rhoBinEdges,'Normalization','pdf');
        posterior_rho(2,j,:) = histcounts(rho_processed(:,ind2,j),rhoBinEdges,'Normalization','pdf');

        rho(1,j,:) = rho_processed(:,ind1,j);
        rho(2,j,:) = rho_processed(:,ind2,j);

    end
    clear rho_processed samp_all step_all nrms_all like_all entropy
    save('vertical_PDF_Sy.mat','posterior_rho','rho','CData')
    disp('data saved ...')
end

y = ygrid;  z = zgrid;

% Model limits for
yl = -1;   yr = 5;   zu = 0;  zd = 60;
% Ticks labels
ytickks = -1:6;     ztickks = 0:25:zd;
% Limits for conductivity
loglims = [0.01 3.0];
% Marker size propoerties
marksize = 6;  markstyle = 'v';
% ylabel to right hand side, working as headings.
fnt_ticks = 12;  fnt_label = 12;  fnt_headg = 12;
%                       Nh, Nw, gap,      marg_h,    marg_w)
[ha, pos] = tight_subplot(1,2,[.04 .04],[.2 .04],[.1 .02]);
close all

% read the traditional inversion file
try
    M1 = ReadModel('Model_MT_059.dat',[]);
    M2 = ReadModel('DL_model_4_blk.dat',[]);
    ind1 = find(M1.y/1000 >= y_loc1);  ind1 = ind1(1);
    ind2 = find(M1.y/1000 >= y_loc2);  ind2 = ind2(1);
    rho_modem{1} = M1.reg(ind1,:);  z_modem = M1.z/1000;
    rho_modem{2} = M1.reg(ind2,:);
    rho_true{1} = M2.reg(ind1,:);   z_modem = M1.z/1000;
    rho_true{2} = M2.reg(ind2,:);
catch

end

rhoBinEdges = CData.min_res_log : rho_interval : CData.max_res_log;
nRhobins = length(rhoBinEdges) - 1;

figure1 = figure;
set(gcf,'PaperPositionMode','auto')
set(figure1, 'Renderer','zbuffer', 'Position', [0 0 500 600])
textvec = ['(a)';'(b)';'(c)';'(d)'];
k = 0;
for j = 1:2
    k = k + 1;
    pv = pos{k};
    subplot = axes('Position',pv,'Parent',figure1,...
        'XTick',ytickks,'XMinorTick','off',...
        'YMinorTick','off','Ydir','reverse',...
        'TickDir','in','MinorGridLineStyle','-',...
        'FontSize',fnt_ticks); %
    % colormap turbo
    colormap(slanCM('viridis'))
    xlim(subplot,[yl yr]);    % ylim(subplot,[zu zd]);
    box(subplot,'on');        % grid(subplot,'on');
    hold(subplot,'all');

    threshold = 0.001;  p5 = [];  p95 = [];

    temp = squeeze(posterior_rho(j,:,:));
    temp(temp<threshold)=threshold;

    % c=colormap;
    cmap = parula(252);
    cmap = [ones(4,3); cmap];   % First 16 colors are white
    colormap(cmap)
    temp0 = squeeze(rho(j,:,:));
    h = pcolor(rhoBinEdgesplot,z(1:end-1),temp);
    set(h, 'FaceAlpha', 0.8)
    set(h,'EdgeColor','none');
    shading interp

    set(gca,'Clim',[threshold 3]);
    % compute the p5 and p95 from the model
    for iZbin = 1:length(zgrid)-1
        p5(iZbin) = prctile(temp0(iZbin,:),5);
        p95(iZbin) = prctile(temp0(iZbin,:),95);
        pmean(iZbin) = mean(temp0(iZbin,:));
        pmedian(iZbin) = median(temp0(iZbin,:));
        % lets compute the mode
        p = histcounts(squeeze(temp0(iZbin,:)),rhoBinEdges);
        % mode model
        in = find(p == max(p));
        pmode(iZbin) = rhoBinEdges(in(1));
    end

    % Plot the models
    hTrue = plotModel1D(z_modem(1:end-1), log10(rho_true{j}), '-k', 1.5);
    % stairs(log10(rho_true{j}),z_modem(1:end-1),'-k','linewidth',1.5)
    % stairs(log10(rho_modem{j}),z_modem(1:end-1),'-r','linewidth',1.5)
    hMean = plotModel1D(z(1:end-1), pmean, ':k', 1.5);
    hP595 = plotModel1D(z(1:end-1), p5, '--k', 1.5);
    plotModel1D(z(1:end-1), p95, '--k', 1.5);

    hMedian = plotModel1D(z(1:end-1), pmedian, ':r', 1.5);
    hMode = plotModel1D(z(1:end-1), pmode, '--r', 1.5);

    % ModEM: solid magenta and thicker, drawn last so no curve hides it
    hModEM = plotModel1D(z_modem(1:end-1), log10(rho_modem{j}), '-m', 2.5);

    % stairs(pmean,z(1:end-1),'-c','linewidth',1.5)
    % stairs(p5,z(1:end-1),'--c','linewidth',1.5)
    % stairs(p95,z(1:end-1),'--c','linewidth',1.5)
    % plot the modem model
    
    plot([-1 -0.2],[2.96 2.96],'-k','LineWidth',1.5);
    plot([-1 -0.2],[13.552 13.552],'-k','LineWidth',1.5);
    plot([-1 -0.2],[23.599 23.599],'-k','LineWidth',1.5);
    plot([-1 -0.2],[40.961 40.961],'-k','LineWidth',1.5); clear hh
    
    hh = legend([hTrue hModEM hMean hP595 hMedian hMode], ...
        {'True','ModEM','Mean','p5/95','Median','Mode'});
    legend box off
    hh.NumColumns = 2;
    hh.Position = [0.65 0.04 0.2 0.05];

    xlabel('log_1_0 \rho [\Omega\cdotm]','FontWeight','bold','FontSize',fnt_headg)
    
    text(-2,-2,textvec(j,:),'FontWeight','bold','FontSize',fnt_headg)
    if j == 1
        text(1,-2,'y = -40 km','FontWeight','bold','FontSize',fnt_headg)
    else
        text(1,-2,'y = +40 km','FontWeight','bold','FontSize',fnt_headg)
    end

    text(-0.5,12.0,'Blocks','FontWeight','bold','FontSize',fnt_headg,'Rotation',90)
    text(-0.5,36,'Blocks','FontWeight','bold','FontSize',fnt_headg,'Rotation',90)

    set(gca, 'ylim', [0 zd]);
    if j == 1
        c = colorbar('southoutside');
        % cb = colorbar;
        c.Ticks = [threshold 1 2 3];
        c.TickLabels = {'<0.01','1','2','3'};
        c.Ruler.TickLabelRotation = 0;
        % c.TickLabels = [0:4];
        c.Label.String = 'Probability density';
        c.Position = [0.15 0.05 .3 .02];
        c.Label.Position = [1.5 2.7 0];
        % 
        % rectangle('Position',[0.15 0.05 0.5 0.02],...   % bottom 8% of colorbar
        %     'FaceColor','k','EdgeColor','k');
    end
    set(gca, 'XTick',-1:2:5);
    if j > 1
        set(gca, 'YTickLabel',[]);
    else
        ylabel('z [km]','FontWeight','bold','FontSize',fnt_headg)
    end
    set(gca,'layer','top');

    
    % plot([-1 5],[19.624 19.624],'-k');
    % plot([-1 5],[34.093 34.093],'-k'); clear hh
end

% 19.624  34.093
f = gcf; %f is the handle of the figure you want to export
print(f,'Figure_11','-djpeg',['-r',num2str(600)]) %save file
% % save('processed_sy.mat','rmt_dcr','rmt','dcr')



function h = plotModel1D(z, r, strng1, linwidth)% plotModel1D(b,l,x)
for i=1:length(r)
    k = 2*i-1;
    rr(k) = r(i);
    rr(k+1) = r(i);
end
for i=1:length(z)-1
    k = 2*i - 1;
    zz(k) = z(i);
    zz(k+1) = z(i+1);
end
zz(k+2) = z(end);
zz(k+3) = 2*z(end);
h = plot(rr,zz,strng1,'linewidth',linwidth);
end
