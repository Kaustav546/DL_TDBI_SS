function mesh = read_mesh_MT(fname)
% READ_MESH_MT  Read the mesh (and resistivities) of a model file in the
% format of ReadModel_MT.m (first resistivity block only).
%
%   mesh.b, mesh.c            : cell widths (y) and thicknesses (z), m
%   mesh.origin               : [y z] of the top-left corner, m
%   mesh.y_edges, mesh.z_edges: cell edges (m)
%   mesh.y_mid, mesh.z_mid    : cell centres
%   mesh.Y, mesh.Z            : ny x nz grids of the cell centres
%   mesh.rho                  : ny x nz resistivities of the file (ohm-m)

fid = fopen(fname, 'r');
if fid < 0, error('Cannot open %s.', fname); end
fgetl(fid);                                   % comment
n = sscanf(fgetl(fid), '%d', 2);
ny = n(1);  nz = n(2);
b = fscanf(fid, '%f', ny)';
c = fscanf(fid, '%f', nz)';
rho = fscanf(fid, '%f', [ny nz]);
origin = fscanf(fid, '%f', 2)';
fclose(fid);
if numel(origin) < 2 || origin(1) == 0
    origin = [-sum(b)/2 0];                   % as ReadModel_MT
end

mesh.b = b;  mesh.c = c;  mesh.origin = origin;  mesh.rho = rho;
mesh.y_edges = origin(1) + [0 cumsum(b)];
mesh.z_edges = [0 cumsum(c)];
mesh.y_mid = 0.5*(mesh.y_edges(1:end-1) + mesh.y_edges(2:end));
mesh.z_mid = 0.5*(mesh.z_edges(1:end-1) + mesh.z_edges(2:end));
[mesh.Y, mesh.Z] = ndgrid(mesh.y_mid, mesh.z_mid);

iu = find(b == min(b));
fprintf('Mesh of %s: ny = %d, nz = %d\n', fname, ny, nz);
fprintf('  y: %.1f to %.1f km (finest cells %.2f km from %.1f to %.1f km)\n', ...
    mesh.y_edges(1)/1e3, mesh.y_edges(end)/1e3, min(b)/1e3, ...
    mesh.y_edges(iu(1))/1e3, mesh.y_edges(iu(end)+1)/1e3);
fprintf('  z: 0 to %.1f km (first layer %.0f m)\n', mesh.z_edges(end)/1e3, c(1));
end
