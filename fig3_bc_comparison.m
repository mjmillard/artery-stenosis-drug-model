% Figure 3: Dirichlet vs Neumann BC comparison at baseline (BDF2 solver)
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

D_base = 0.01;
solDiri = bdf2Eq4(h,k,r1_base,R,r_vals,D_base,m_base,C_base,Beta,'dirichlet');
solNeum = bdf2Eq4(h,k,r1_base,R,r_vals,D_base,m_base,C_base,Beta,'neumann');

fig3FontScale = 0.457; % matches on-page text size of the grouped sweep figures

figure('Visible','off','Units','inches','Position',[0 0 3.12 1.88]);
plotG(solDiri, z_cords, r_grid, r_vals, fig3FontScale, 1.5);
set(gcf,'Theme','light');
print(gcf, '-dpng', '-r300', [outdir 'fig3a_dirichlet.png']);
close(gcf);

figure('Visible','off','Units','inches','Position',[0 0 3.12 1.88]);
plotG(solNeum, z_cords, r_grid, r_vals, fig3FontScale, 1.5);
set(gcf,'Theme','light');
print(gcf, '-dpng', '-r300', [outdir 'fig3b_neumann.png']);
close(gcf);
