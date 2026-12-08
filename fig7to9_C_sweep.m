% Figures 7-9: Neumann BC, C sweep (baseline D=0.01, r1=0.1)
%   fig7to9_C_grouped.png    - G(r,z) for C = 0.35, 0.40, 0.55
%   fig7to9_C_difference.png - G - G_baseline (C = 0.5), shared color scale
%
% Standalone: run this file directly, no other script needs to run first.

here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'functions'));
outdir = fullfile(here, 'output');
if ~exist(outdir, 'dir'); mkdir(outdir); end
outdir = [outdir filesep];

setup_geometry;

r1_base = 0.1;
D_base = 0.01;
C_base = 0.5;
r_grid = linspace(r1_base, 1, h+1);
groupPosition = [100 100 1500 420]; % 1x3 panels

viscosity = @(C) 0.07*exp(2.49*C + (1107/T)*exp(-1.69*C));
sol_base = bdf2Eq4(h,k,r1_base,R,r_vals,D_base,viscosity(C_base),C_base,Beta);

C_vals = [0.35, 0.40, 0.55];
C_titles = {'C = 0.35 (anemia)', 'C = 0.40 (normal)', 'C = 0.55 (polycythemia)'};
sols = cell(1, numel(C_vals));
for i = 1:numel(C_vals)
    sols{i} = bdf2Eq4(h,k,r1_base,R,r_vals,D_base,viscosity(C_vals(i)),C_vals(i),Beta);
end

% grouped concentration figure
figure('Visible','off', 'Position', groupPosition);
plotGPanels(@(i) plotG(sols{i}, z_cords, r_grid, r_vals), numel(C_vals), C_titles, 'G Value');
set(gcf,'Theme','light');
print(gcf, '-dpng', '-r300', [outdir 'fig7to9_C_grouped.png']);
close(gcf);

% difference from baseline: same r1, so the grids coincide
dGs = cellfun(@(s) s - sol_base, sols, 'UniformOutput', false);
dmax = max(cellfun(@(d) max(abs(d(:))), dGs));
fprintf('C sweep: max |G_C - G_baseline| = %.3e\n', dmax);

figure('Visible','off', 'Position', groupPosition);
plotGPanels(@(i) plotGDiff(dGs{i}, z_cords, r_grid, r_vals, dmax), numel(C_vals), C_titles, 'G - G_{baseline}');
set(gcf,'Theme','light');
print(gcf, '-dpng', '-r300', [outdir 'fig7to9_C_difference.png']);
close(gcf);
