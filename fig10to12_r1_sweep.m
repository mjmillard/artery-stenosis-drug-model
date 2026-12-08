% Figures 10-12: Neumann BC, r1 sweep (baseline D=0.01, C=0.5)
%   fig10to12_r1_grouped.png    - G(r,z) for r1 = 0.05, 0.2, 0.3
%   fig10to12_r1_difference.png - G - G_baseline (r1 = 0.1), shared color
%                                 scale; blank wherever either catheter is
%
% Standalone: run this file directly, no other script needs to run first.

here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'functions'));
outdir = fullfile(here, 'output');
if ~exist(outdir, 'dir'); mkdir(outdir); end
outdir = [outdir filesep];

setup_geometry;

C_base = 0.5;
D_base = 0.01;
r1_base = 0.1;
m_base = 0.07*exp(2.49*C_base + (1107/T)*exp(-1.69*C_base));
groupPosition = [100 100 1500 420]; % 1x3 panels
r_ticks = 0:0.2:1;                  % common r-axis across panels

r1_vals = [0.05, 0.2, 0.3];
r1_titles = {'r_1 = 0.05 (thin)', 'r_1 = 0.2 (medium)', 'r_1 = 0.3 (large)'};

% each r1 has its own radial grid, so compare on a common one; interp1
% returns NaN below each r1, which masks the catheter in the difference
r_common = linspace(min(r1_vals), 1, h+1);
onCommonGrid = @(sol, r1) interp1(linspace(r1, 1, h+1), sol, r_common);
sol_base = onCommonGrid(bdf2Eq4(h,k,r1_base,R,r_vals,D_base,m_base,C_base,Beta), r1_base);

sols = cell(1, numel(r1_vals));
dGs = cell(1, numel(r1_vals));
for i = 1:numel(r1_vals)
    sols{i} = bdf2Eq4(h,k,r1_vals(i),R,r_vals,D_base,m_base,C_base,Beta);
    dGs{i} = onCommonGrid(sols{i}, r1_vals(i)) - sol_base;
end
dmax = max(cellfun(@(d) max(abs(d(:)), [], 'omitnan'), dGs));
fprintf('r1 sweep: max |G_r1 - G_baseline| = %.4f\n', dmax);

% grouped concentration figure
figure('Visible','off', 'Position', groupPosition);
axs = plotGPanels(@(i) plotG(sols{i}, z_cords, linspace(r1_vals(i), 1, h+1), r_vals), ...
    numel(r1_vals), r1_titles, 'G Value');
setCommonRAxis(axs, r_ticks);
set(gcf,'Theme','light');
print(gcf, '-dpng', '-r300', [outdir 'fig10to12_r1_grouped.png']);
close(gcf);

% difference from baseline
figure('Visible','off', 'Position', groupPosition);
axs = plotGPanels(@(i) plotGDiff(dGs{i}, z_cords, r_common, r_vals, dmax), ...
    numel(r1_vals), r1_titles, 'G - G_{baseline}');
setCommonRAxis(axs, r_ticks);
set(gcf,'Theme','light');
print(gcf, '-dpng', '-r300', [outdir 'fig10to12_r1_difference.png']);
close(gcf);

function setCommonRAxis(axs, r_ticks)
    % show the full [0,1] r-range so panels with different r1 line up
    tickLabels = arrayfun(@(v) sprintf('%.2f', v), r_ticks, 'UniformOutput', false);
    set(axs, 'YLim', [0 1], 'YTick', r_ticks, 'YTickLabel', tickLabels);
end
