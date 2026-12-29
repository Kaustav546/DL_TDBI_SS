function ax = plot_map_panel(ax, grid, field, CData, clim, cmap, label, tag, lims)
% One y-z section of a gridded posterior statistic (cell-centred values,
% drawn on the cell edges so every value sits on its own cell).
%   field : ny x nz          clim : [cmin cmax] or [] for automatic
%   cmap  : colormap matrix  label: colorbar label   tag: '(a)' etc.
%   lims  : [ymin ymax zmin zmax] in km
temp = field;
temp(end+1,:) = temp(end,:);  temp(:,end+1) = temp(:,end);
h = pcolor(ax, grid.ygrid, grid.zgrid, temp');
set(h, 'EdgeColor', 'none');  shading(ax, 'flat');
hold(ax, 'on');  box(ax, 'on');
set(ax, 'YDir', 'reverse', 'Layer', 'top', 'TickDir', 'out');
colormap(ax, cmap);
if ~isempty(clim), clim_set(ax, clim); end
xlim(ax, lims(1:2));  ylim(ax, lims(3:4));
if isfield(CData,'MT') && isfield(CData.MT,'cord')
    s = CData.MT.cord.y/1000;
    plot(ax, s, 0*s + lims(3) + 0.02*diff(lims(3:4)), 'kv', ...
        'MarkerSize', 4, 'MarkerFaceColor', 'k');
end
xlabel(ax, 'y (km)');  ylabel(ax, 'z (km)');
c = colorbar(ax, 'southoutside');  c.Label.String = label;
if ~isempty(tag)
    text(ax, -0.12, 1.06, tag, 'Units', 'normalized', 'FontWeight', 'bold');
end
end

function clim_set(ax, c)
set(ax, 'CLim', c);
end
