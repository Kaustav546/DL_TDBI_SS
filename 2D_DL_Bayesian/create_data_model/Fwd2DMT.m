% FWD2DMT  Compute the TE and TM impedances of a model at the sites and
% periods of an array file, then add noise (and, optionally, static shift)
% and write the synthetic data files.
%
% The forward calculation always uses the FINITE-DIFFERENCE solver of the
% inversion (../Inversion_Code/2D_MT: ReadModel_MT, Read_Data_MT,
% InterpolantMatrix_TE/TM, Forward_MT_Efficient), never the EFDO surrogate,
% with the constants of ../Inversion_Code/GetDefaultParameters.m (air layers, air
% resistivity).
%
% Noise is added AFTER the response is computed:
%   Z_obs = Z * 10^s + e,   e = sigma (n1 + i n2)/sqrt(2),  n1, n2 ~ N(0,1)
%   sigma = noise_pct/100 * |Z * 10^s|   (the error written to the file)
% so sigma is the standard deviation of the complex value as a whole, the
% convention of the likelihood (Residual.m). s is the static shift
% (log10 of the factor) of the site and mode; s = 0 without static shift.
%
% Files written (prefix = out_prefix):
%   <prefix>_pure.dat         noise-free response, errors noise_pct
%   <prefix>_noise.dat        with noise
%   <prefix>_static_noise.dat with static shift and noise (add_static = true)
%   <prefix>_info.mat         settings, noise-free data, static shifts
%
% Run order: Make_2D_model_iso -> Create_MT_array_data -> Fwd2DMT

clc; clear; close all;

%% ------------------------------- settings ------------------------------
model_file = 'True_model_4blk.dat'; % from Make_2D_model_iso.m
array_file = 'MT_array.dat';       % from Create_MT_array_data.m
out_prefix = 'DL_4blk';            % output file prefix
data_modes = 'TE+TM';              % modes to write: 'TE', 'TM' or 'TE+TM'
                                   % (must be in the array file)

noise_pct  = 3;                    % noise / error, % of |Z|
add_static = true;                 % also write a file with static shift
static_sd  = 0.25;                 % SD of the static shift, log10 units
                                   % (0.25 -> factor 10^0.25 = 1.8 on Z,
                                   %  3.2 on apparent resistivity)
seed       = 1;                    % random seed (noise and static shift)

%% ------------------------------- set up --------------------------------
here = fileparts(mfilename('fullpath'));
if isempty(here), here = pwd; end
proj = fullfile(fileparts(here), 'Inversion_Code');
addpath(fullfile(proj, '2D_MT'));

% constants of the inversion (nzAir, AirReg, itotal, ...)
old = cd(proj);  CData = GetDefaultParameters();  cd(old);
cd(here);

rng(seed);

%% --------------------------- forward response --------------------------
[M1, CData] = ReadModel_MT(model_file, CData);
[CData, dobs] = Read_Data_MT(array_file, CData);
CData = InterpolantMatrix_TE(M1, CData);
CData = InterpolantMatrix_TM(M1, CData);

fprintf('Computing the forward response (%d sites, %d periods) ...\n', CData.MT.nobs, CData.MT.nfreq);
tic
CData.M1DTE = matrix_1D(M1, 'TE');            % TE-mode matrices, as in Bay_hier_static.m
CData.M2DTE = matrix_2D(M1, 'TE');
d = Forward_MT_Efficient(M1, CData);          % finite-difference solver
fprintf('done in %.1f s\n', toc);

T = CData.MT.T(:);
y = CData.MT.cord.y(:);
nobs = numel(y);  nfreq = numel(T);
Z = d.data(:, 1:2, :);                         % TE (Zxy), TM (Zyx)
eid = dobs.errindx(:, 1:2, :);                 % error index from the array file

% modes: in the array file, and to be written
types = cellfun(@strtrim, CData.MT.datatype, 'UniformOutput', false);
in_array = [any(strcmpi(types, 'TE_Impedance')), any(strcmpi(types, 'TM_Impedance'))];
s = upper(data_modes);
use = [contains(s, 'TE'), contains(s, 'TM')];
if ~any(use), error('data_modes must be ''TE'', ''TM'' or ''TE+TM''.'); end
if any(use & ~in_array)
    error('data_modes = ''%s'' but the array file %s has only %s.', data_modes, ...
        array_file, strjoin(types, ', '));
end
mi = find(use);                                % columns of Z that are written
mode = {'TE', 'TM'};
fprintf('Writing mode(s): %s\n', strjoin(mode(mi), ' + '));

% error indices of the written data renumbered 1..N without gaps: the
% inversion (estimate_noise.m) uses noise factor j for index j = 1..N
eid = renumber_errindx(eid, mi);

check_mesh(M1, CData, T, y);

%% --------------------------- noise and output --------------------------
p = noise_pct/100;

% noise-free
write_data_MT([out_prefix '_pure.dat'], T, y, Z, p*abs(Z), eid, ...
    sprintf('Synthetic 2D MT data, noise-free (errors %g %%), model %s', noise_pct, model_file), data_modes);

% noise only
Zn = add_noise(Z, p);
write_data_MT([out_prefix '_noise.dat'], T, y, Zn, p*abs(Z), eid, ...
    sprintf('Synthetic 2D MT data, %g %% noise, model %s', noise_pct, model_file), data_modes);

% static shift and noise
static = zeros(nobs, 2);
if add_static
    static = static_sd * randn(nobs, 2);       % log10 factor per site, TE and TM
    Zs = Z .* repmat(10.^static, 1, 1, nfreq);
    Zsn = add_noise(Zs, p);
    write_data_MT([out_prefix '_static_noise.dat'], T, y, Zsn, p*abs(Zs), eid, ...
        sprintf('Synthetic 2D MT data, static shift (SD %g log10) and %g %% noise, model %s', ...
        static_sd, noise_pct, model_file), data_modes);
end

save([out_prefix '_info.mat'], 'model_file', 'array_file', 'noise_pct', 'add_static', ...
    'static_sd', 'seed', 'data_modes', 'T', 'y', 'Z', 'static');

fprintf('Written %s_pure.dat, %s_noise.dat', out_prefix, out_prefix);
if add_static, fprintf(', %s_static_noise.dat', out_prefix); end
fprintf(' and %s_info.mat\n', out_prefix);
fprintf('nRMS of the noisy data against the noise-free response: %.3f (expected about 1)\n', ...
    sqrt(mean(abs(Zn(:,mi,:)-Z(:,mi,:)).^2 ./ (p*abs(Z(:,mi,:))).^2, 'all')));

%% -------------------------------- plots --------------------------------
mu0 = 4*pi*1e-7;
w = 2*pi./T(:)';
% Zk: Z(:,m,:) or Z(k,m,:) -> (sites x periods)
rhoa = @(Zk) abs(reshape(Zk, [], nfreq)).^2 ./ (mu0 * w);
% phase shown in the first quadrant: the code's TE impedance lies in the
% 4th quadrant (about -45 deg) and TM in the 2nd (about 135 deg)
phs  = @(Zk, m) (m == 2)*180 - angle(reshape(Zk, [], nfreq)) * 180/pi;
if add_static, Zp = Zsn; lab = 'static + noise'; else, Zp = Zn; lab = 'noise'; end
col = [0 0.45 0.74; 0.85 0.33 0.10];

% apparent resistivity / phase pseudo-sections of the noise-free data
figure('Name', 'Noise-free response', 'Position', [80 80 550*numel(mi) 600]);
for im = 1:numel(mi)
    m = mi(im);
    subplot(2,numel(mi),im);
    pcolor(y/1e3, log10(T), log10(rhoa(Z(:,m,:)))');  shading interp
    set(gca, 'YDir', 'reverse');  colorbar
    xlabel('y (km)');  ylabel('log_{10} T (s)');  title([mode{m} ': log_{10} \rho_a (\Omega m)']);
    subplot(2,numel(mi),im+numel(mi));
    pcolor(y/1e3, log10(T), phs(Z(:,m,:), m)');  shading interp
    set(gca, 'YDir', 'reverse');  colorbar
    xlabel('y (km)');  ylabel('log_{10} T (s)');  title([mode{m} ': phase (deg)']);
end

% sounding curves at three sites: noise-free and noisy data
ks = unique(round([1, nobs/2, nobs]));
figure('Name', 'Sounding curves', 'Position', [120 120 1100 600]);
for i = 1:numel(ks)
    k = ks(i);
    subplot(2, numel(ks), i);
    for m = mi
        loglog(T, rhoa(Z(k,m,:)), '-', 'Color', col(m,:), 'LineWidth', 1.2);  hold on
        loglog(T, rhoa(Zp(k,m,:)), 'o', 'Color', col(m,:), 'MarkerSize', 4);
    end
    grid on;  xlabel('T (s)');  ylabel('\rho_a (\Omega m)');
    title(sprintf('site %03d, y = %.1f km', k, y(k)/1e3));
    if i == 1
        leg = [mode(mi); strcat(mode(mi), {[' ' lab]})];
        legend(leg(:), 'Location', 'best');
    end
    subplot(2, numel(ks), i + numel(ks));
    for m = mi
        semilogx(T, phs(Z(k,m,:), m), '-', 'Color', col(m,:), 'LineWidth', 1.2);  hold on
        semilogx(T, phs(Zp(k,m,:), m), 'o', 'Color', col(m,:), 'MarkerSize', 4);
    end
    ylim([0 90]);  grid on;  xlabel('T (s)');  ylabel('phase (deg)');
end

%% ======================================================================
function Zn = add_noise(Z, p)
% complex Gaussian noise with standard deviation p*|Z| for the complex value
sig = p * abs(Z);
Zn = Z + sig .* complex(randn(size(Z)), randn(size(Z))) / sqrt(2);
end

function eid = renumber_errindx(eid, mi)
% map the indices used by the written modes mi to 1..N (order kept)
v = eid(:, mi, :);
[u, ~, j] = unique(v(:));
v(:) = j;
eid(:, mi, :) = v;
if ~isequal(u(:)', 1:numel(u))
    fprintf('Error indices %s renumbered to 1..%d\n', mat2str(u(:)'), numel(u));
end
end

function check_mesh(M1, CData, T, y)
% warn if the mesh is small compared with the skin depth at the longest
% period (estimated with the median resistivity of the model)
rho = median(10.^(-M1.reg(:, M1.nzAir+1:end, 1)), 'all');
delta = 503 * sqrt(rho * max(T));                       % skin depth (m)
depth = M1.z(end);
left  = min(y) - M1.y(1);   right = M1.y(end) - max(y);
fprintf('Skin depth at T = %g s in %.0f ohm-m: %.0f km; mesh depth %.0f km, padding %.0f / %.0f km\n', ...
    max(T), rho, delta/1e3, depth/1e3, left/1e3, right/1e3);
if depth < 2*delta || min(left, right) < 2*delta
    warning('The mesh extends less than 2 skin depths beyond the sites; extend the padding / depth.');
end
if min(y) < M1.y(1) || max(y) > M1.y(end)
    error('Sites lie outside the mesh.');
end
end
