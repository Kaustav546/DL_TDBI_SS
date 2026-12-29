function write_data_MT(fname, T, y, Z, err, errindx, header, modes)
% WRITE_DATA_MT  Write TE and/or TM impedances in the format read by
% Read_Data_MT.m (one block per mode: TE_Impedance, TM_Impedance).
%
%   fname   : output file name
%   T       : nfreq periods (s)
%   y       : nobs site positions along the profile (m), same origin as
%             the model file (x = 0, z = 0 are written)
%   Z       : nobs x 2 x nfreq complex impedances in [V/m]/[A/m] (ohm),
%             (:,1,:) = TE (Zxy), (:,2,:) = TM (Zyx), time dependence
%             exp(-i omega t). The column of a mode that is not written
%             is ignored.
%   err     : nobs x 2 x nfreq errors (standard deviation of the complex
%             value, same units as Z)
%   errindx : nobs x 2 x nfreq integer error index (>= 1); data with the
%             same index share one noise factor in the hierarchical case
%   header  : text for the first comment line of each block
%   modes   : 'TE', 'TM' or 'TE+TM' (default): which blocks to write
%
% A datum with Z = 0 is read as missing by Read_Data_MT.

T = T(:);  y = y(:);
nfreq = numel(T);  nobs = numel(y);
if ~isequal(size(Z,1), nobs) || size(Z,2) < 2 || size(Z,3) ~= nfreq
    error('Z must be nobs x 2 x nfreq (%d x 2 x %d).', nobs, nfreq);
end
if nargin < 7 || isempty(header)
    header = 'Synthetic 2D MT data';
end
if nargin < 8 || isempty(modes)
    modes = 'TE+TM';
end
use = parse_modes(modes);

name = {'TE_Impedance', 'TM_Impedance'};
comp = {'TE', 'TM'};
fid = fopen(fname, 'w');
if fid < 0, error('Cannot open %s for writing.', fname); end
for m = find(use)
    fprintf(fid, '#  %s\n', header);
    fprintf(fid, '#  Period(s) Code Lat Lon X(m) Y(m) Z(m) Component Real Imag Error ErrIndex\n');
    fprintf(fid, '>  %s\n', name{m});
    fprintf(fid, '>  exp(-i\\omega t)\n');
    fprintf(fid, '>  [V/m]/[A/m]\n');
    fprintf(fid, '>   0.000\n');
    fprintf(fid, '>     0.000    0.000\n');
    fprintf(fid, '>  %d %d\n', nfreq, nobs);
    for k = 1:nobs
        for j = 1:nfreq
            fprintf(fid, '%12.6E %03d %8.3f %8.3f %12.3f %12.3f %12.3f %s %15.6E %15.6E %15.6E %4d\n', ...
                T(j), k, 0, 0, 0, y(k), 0, comp{m}, real(Z(k,m,j)), imag(Z(k,m,j)), ...
                err(k,m,j), errindx(k,m,j));
        end
    end
end
fclose(fid);
end

function use = parse_modes(modes)
% 'TE' -> [1 0], 'TM' -> [0 1], 'TE+TM' / 'TETM' / {'TE','TM'} -> [1 1]
s = upper(strjoin(cellstr(modes), '+'));
use = [contains(s, 'TE'), contains(s, 'TM')];
if ~any(use)
    error('modes must be ''TE'', ''TM'' or ''TE+TM'' (got ''%s'').', s);
end
end
