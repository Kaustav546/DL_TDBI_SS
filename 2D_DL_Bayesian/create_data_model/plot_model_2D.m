function plot_model_2D(mesh, rho, plot_y, plot_z, ttl)
% PLOT_MODEL_2D  Plot log10 resistivity sections of a model.
%   rho : ny x nz x 3 (rho_x, rho_y, rho_z). If the three blocks are equal
%         (isotropic model) one section is plotted, otherwise three.
%   plot_y, plot_z : plot window (km)

iso = isequal(rho(:,:,1), rho(:,:,2)) && isequal(rho(:,:,1), rho(:,:,3));
if iso
    names = {'\rho'};  nk = 1;  pos = [100 100 500 350];
else
    names = {'\rho_x (TE)', '\rho_y', '\rho_z'};  nk = 3;  pos = [100 100 1200 350];
end
clim_ = log10([min(rho(:)) max(rho(:))]);
if diff(clim_) == 0, clim_ = clim_ + [-0.5 0.5]; end
figure('Name', ttl, 'Position', pos);
for k = 1:nk
    subplot(1, nk, k);
    C = log10(rho(:,:,k))';
    C(end+1,:) = C(end,:);  C(:,end+1) = C(:,end);      % pcolor needs nodes
    pcolor(mesh.y_edges/1e3, mesh.z_edges/1e3, C);
    shading flat
    set(gca, 'YDir', 'reverse', 'CLim', clim_, 'Layer', 'top');
    xlim(plot_y);  ylim(plot_z);
    xlabel('y (km)');  ylabel('Depth (km)');
    title(sprintf('%s: log_{10} %s (\\Omega m)', ttl, names{k}));
    colorbar
end
end
