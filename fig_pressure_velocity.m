% Pressure gradient and plasma velocity through the stenosis
% (flow rate Q = 1 prescribed; no-slip U_f = 0 at r1 and R(z))
%   fig_pgrad_r1.png        - -dP/dz along z for several r1 (C = 0.5)
%   fig_pgrad_C.png         - -dP/dz along z for several C (r1 = 0.1)
%   fig_velocity_z.png      - U_f along z at r = 0.6 for several r1 (C = 0.5)
%   fig_velocity_radial.png - radial U_f(r) in the healthy region and at
%                             the stenosis throat for several r1 (C = 0.5)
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
viscosity = @(C) 0.07*exp(2.49*C + (1107/T)*exp(-1.69*C));
shapeFactor = @(C) 4.5*((4 + 3*sqrt(8*C-3*C^2) + 3*C)/(2-3*C)^2); % S, as in computePGrad

z_fine = linspace(0, 2, 20001);
R_fine = stenosisRadius(z_fine);

r1_vals = [0.05, 0.1, 0.2, 0.3];
C_vals = [0.35, 0.40, 0.45, 0.50, 0.55];
r1_labels = arrayfun(@(v) sprintf('r_1 = %g', v), r1_vals, 'UniformOutput', false);
C_labels = arrayfun(@(v) sprintf('C = %.2f', v), C_vals, 'UniformOutput', false);

fprintf('Beta = %.4f\n\n   C        S          m\n', Beta);
for i = 1:numel(C_vals)
    fprintf('  %.2f   %8.3f   %8.4f\n', C_vals(i), shapeFactor(C_vals(i)), viscosity(C_vals(i)));
end
fprintf('\n');

% -dP/dz for several catheter radii
figure('Visible','off','Units','inches','Position',[0 0 4.55 2.74]);
hold on
for i = 1:numel(r1_vals)
    mPGrad = -computePGrad(R_fine, r1_vals(i), C_base, Beta, viscosity(C_base));
    plot(z_fine, mPGrad, 'LineWidth', 2);
    fprintf('r1 = %.2f: -dP/dz healthy = %.2f, peak = %.2f\n', r1_vals(i), mPGrad(1), max(mPGrad));
end
hold off
styleAxes('z-axis', '-dP/dz', r1_labels, 7.3, 8.2, 'northwest');
xticks([0 0.5 1 1.5 2])
set(gcf,'Theme','light');
print(gcf, '-dpng', '-r300', [outdir 'fig_pgrad_r1.png']);
close(gcf);

% -dP/dz for several hematocrit values
figure('Visible','off');
hold on
for i = 1:numel(C_vals)
    plot(z_fine, -computePGrad(R_fine, r1_base, C_vals(i), Beta, viscosity(C_vals(i))), 'LineWidth', 1.25);
end
hold off
styleAxes('z-axis', '-dP/dz', C_labels);
xticks([0 0.5 1 1.5 2])
set(gcf,'Theme','light');
print(gcf, '-dpng', '-r300', [outdir 'fig_pgrad_C.png']);
close(gcf);

% U_f along z at fixed r = 0.6 (inside the vessel everywhere, min R ~ 0.72)
r_probe = 0.6;
figure('Visible','off');
hold on
for i = 1:numel(r1_vals)
    plot(z_fine, computeVelocity(r1_vals(i), R_fine, viscosity(C_base), C_base, r_probe, Beta), 'LineWidth', 1.25);
end
hold off
styleAxes('z-axis', sprintf('U_f at r = %g', r_probe), r1_labels);
xticks([0 0.5 1 1.5 2])
set(gcf,'Theme','light');
print(gcf, '-dpng', '-r300', [outdir 'fig_velocity_z.png']);
close(gcf);

% radial U_f(r) profiles in the healthy region and at the stenosis throat
[~, i_throat] = min(R_fine);
z_profiles = [0.25, z_fine(i_throat)];
profile_titles = {sprintf('Healthy region, z = %.2f', z_profiles(1)), ...
                  sprintf('Stenosis throat, z = %.2f', z_profiles(2))};
fprintf('\nStenosis throat at z = %.3f\n', z_profiles(2));
figure('Visible','off', 'Position', [100 100 1100 420]);
tiledlayout(1, numel(z_profiles), 'TileSpacing', 'compact', 'Padding', 'compact');
for p = 1:numel(z_profiles)
    Rz = stenosisRadius(z_profiles(p));
    nexttile;
    hold on
    for i = 1:numel(r1_vals)
        r_profile = linspace(r1_vals(i), Rz, 400);
        U_f = computeVelocity(r1_vals(i), Rz, viscosity(C_base), C_base, r_profile, Beta);
        plot(r_profile, U_f, 'LineWidth', 1.25);
        if p == 2
            fprintf('r1 = %.2f: max U_f at throat = %.3f\n', r1_vals(i), max(U_f));
        end
    end
    hold off
    styleAxes('r-axis', 'U_f');
    title(profile_titles{p}, 'FontSize', 18);
end
lg = legend(r1_labels); % one legend for both panels, outside the curves
lg.Layout.Tile = 'east';
set(gcf,'Theme','light');
print(gcf, '-dpng', '-r300', [outdir 'fig_velocity_radial.png']);
close(gcf);

function styleAxes(xLabel, yLabel, legendLabels, tickFont, labelFont, legendLoc)
    % repo line-plot styling (matches fig1_geometry.m); legend, font sizes
    % and legend location optional
    if nargin < 4 || isempty(tickFont); tickFont = 16; end
    if nargin < 5 || isempty(labelFont); labelFont = 18; end
    if nargin < 6 || isempty(legendLoc); legendLoc = 'best'; end
    set(gca, 'FontSize', tickFont)
    xlabel(xLabel, 'FontSize', labelFont)
    ylabel(yLabel, 'FontSize', labelFont)
    if nargin > 2 && ~isempty(legendLabels)
        legend(legendLabels, 'Location', legendLoc, 'FontSize', tickFont)
    end
end
