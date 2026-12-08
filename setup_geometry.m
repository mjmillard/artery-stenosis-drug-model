% Shared geometry, grid, and physical constants for every figure script.
% The vessel radius R(z) comes from stenosisRadius.m (Back et al. data).

addpath(fullfile(fileparts(mfilename('fullpath')), 'functions'));

% grid init, same as blood_flow_finale.mlx
h = 360; % r grid step count
k = 800; % z grid step count
z_cords = linspace(0,2,k+1);
r_vals = stenosisRadius(z_cords); % vessel radius R(z) on the z grid

R = 1;
T = 298.65; % temperature [K], as in Orizaga et al. (2020)
Beta = (1 - min(stenosisRadius(0:1e-4:2)))/0.004; % geometric, independent of C
