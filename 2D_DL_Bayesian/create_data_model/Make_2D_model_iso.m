% MAKE_2D_MODEL_ISO  Isotropic true model and guess model for 2D_DL_Bayesian,
% written in the format read by ReadModel_MT.m (one resistivity block).
%
%   TRUE model  : background + layers + rectangular bodies on the mesh of
%                 mesh_file (default DL_model_4_blk.dat). Fwd2DMT.m computes
%                 its response with the finite-difference solver.
%   GUESS model : homogeneous half-space on the mesh of guess_mesh_file,
%                 used by the inversion (CData.model_file). With the EFDO
%                 surrogate (CData.DL_based_FWD = true) this must be the
%                 network's training mesh (../Inversion_Code/DL_model_revised.dat):
%                 Bayesian_Run.m takes the 64 x 32 network grid from fixed
%                 cell indices of this mesh. With the FD solver any mesh works.
%
% The meshes are read from the files, not rebuilt: the layer thicknesses of
% DL_model_4_blk.dat do not follow a simple formula exactly.
%
% Order of filling: background, then layers, then bodies (a later entry
% overwrites an earlier one). A cell takes a value when its CENTRE lies
% inside the layer / body.
%
% Run order: Make_2D_model_iso -> Create_MT_array_data -> Fwd2DMT

clc; clear; close all;

%% ----------------------------- files -----------------------------------
mesh_file        = 'DL_model_4_blk.dat';                          % mesh of the true model
guess_mesh_file  = fullfile('..', 'Inversion_Code', 'DL_model_revised.dat');  % EFDO training mesh
true_model_file  = 'True_model_4blk.dat';
guess_model_file = 'Guess_model.dat';

%% -------------------------------- model --------------------------------
% Default: the 4-block model of DL_model_4_blk.dat (the depths are cell
% edges of its mesh: 2960, 13552, 23599, 40961 m)
% resistivity in ohm-m
background = 100;

% layers: [z_top z_bottom rho]  (m, ohm-m); none by default
layers = zeros(0, 3);

% bodies: [y_left y_right z_top z_bottom rho]  (m, ohm-m)
% use -Inf / Inf to extend a body to the mesh edge
bodies = [
    -60000 -20000   2960  13552    10    % upper left, conductor
     20000  60000   2960  13552  1000    % upper right, resistor
     20000  60000  23599  40961    10    % lower right, conductor
    -60000 -20000  23599  40961  1000    % lower left, resistor
    ];

% guess model: homogeneous half-space
guess_rho = 100;

% plot window (km)
plot_y = [-140 140];
plot_z = [0 60];

%% ============================ build and write ===========================
mesh = read_mesh_MT(mesh_file);
ny = numel(mesh.b);  nz = numel(mesh.c);

rho = background * ones(ny, nz);
for i = 1:size(layers,1)
    in = mesh.Z >= layers(i,1) & mesh.Z < layers(i,2);
    rho(in) = layers(i,3);
end
for i = 1:size(bodies,1)
    in = mesh.Y >= bodies(i,1) & mesh.Y < bodies(i,2) & ...
         mesh.Z >= bodies(i,3) & mesh.Z < bodies(i,4);
    if ~any(in(:))
        warning('Body %d contains no cell centre; make it larger than the cells.', i);
    end
    rho(in) = bodies(i,5);
end
write_model_MT(true_model_file, mesh.b, mesh.c, rho, ...
    'TRUE MODEL, isotropic (written by Make_2D_model_iso.m)', mesh.origin);

gmesh = read_mesh_MT(guess_mesh_file);
write_model_MT(guess_model_file, gmesh.b, gmesh.c, guess_rho*ones(numel(gmesh.b), numel(gmesh.c)), ...
    'GUESS MODEL (written by Make_2D_model_iso.m)', gmesh.origin);
fprintf('Written: %s (true, mesh of %s), %s (guess, mesh of %s)\n', ...
    true_model_file, mesh_file, guess_model_file, guess_mesh_file);

plot_model_2D(mesh, repmat(rho, 1, 1, 3), plot_y, plot_z, 'True model');
