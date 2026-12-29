function write_model_MT(fname, b, c, rho, comment, origin)
% WRITE_MODEL_MT  Write an ISOTROPIC 2D model in the format read by
% ReadModel_MT.m of 2D_DL_Bayesian (one resistivity block):
%   line 1      : comment
%   line 2      : ny nz LINEAR
%   b (ny), c (nz)                      cell widths / thicknesses (m)
%   resistivity : nz rows of ny values (ohm-m), row iz = layer iz
%   origin      : y z of the top-left corner (m)
%   rotation    : 0
%
%   rho    : ny x nz resistivities (ohm-m)
%   origin : default [-sum(b)/2 0] (mesh centred on y = 0)

b = b(:)';  c = c(:)';
ny = numel(b);  nz = numel(c);
if ~isequal(size(rho), [ny nz])
    error('rho must be ny x nz = %d x %d (got %s).', ny, nz, mat2str(size(rho)));
end
if any(rho(:) <= 0), error('Resistivities must be positive.'); end
if nargin < 5 || isempty(comment), comment = '2D model'; end
if nargin < 6 || isempty(origin),  origin = [-sum(b)/2 0]; end

fid = fopen(fname, 'w');
if fid < 0, error('Cannot open %s for writing.', fname); end
fprintf(fid, '%s\n', comment);
fprintf(fid, '%d %d LINEAR\n', ny, nz);
fprintf(fid, ' %10.2f', b);  fprintf(fid, '\n');
fprintf(fid, ' %10.2f', c);  fprintf(fid, '\n');
for iz = 1:nz
    fprintf(fid, ' %10.3E', rho(:,iz));  fprintf(fid, '\n');
end
fprintf(fid, '%12.2f %10.2f\n', origin(1), origin(2));
fprintf(fid, '%6.2f\n', 0);
fclose(fid);
end
