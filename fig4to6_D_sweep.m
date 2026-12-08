% Figures 4-6: Neumann BC, D sweep (baseline C=0.5, r1=0.1)
%   fig4to6_D_grouped.png - G(r,z) for D = 0.01, 0.001, 0.0001
%
% Standalone: run this file directly, no other script needs to run first.

here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'functions'));
outdir = fullfile(here, 'output');
if ~exist(outdir, 'dir'); mkdir(outdir); end
outdir = [outdir filesep];

setup_geometry;

C_base = 0.5;
r1_base = 0.1;
m_base = 0.07*exp(2.49*C_base + (1107/T)*exp(-1.69*C_base));
r_grid = linspace(r1_base, 1, h+1);
groupPosition = [100 100 1500 420]; % 1x3 panels

D_vals = [0.01, 0.001, 0.0001];
D_titles = {'D = 0.01', 'D = 0.001', 'D = 0.0001'};
sols = cell(1, numel(D_vals));
for i = 1:numel(D_vals)
    sols{i} = bdf2Eq4(h,k,r1_base,R,r_vals,D_vals(i),m_base,C_base,Beta);
end

figure('Visible','off', 'Position', groupPosition);
plotGPanels(@(i) plotG(sols{i}, z_cords, r_grid, r_vals), numel(D_vals), D_titles, 'G Value');
set(gcf,'Theme','light');
print(gcf, '-dpng', '-r300', [outdir 'fig4to6_D_grouped.png']);
close(gcf);
