% Convergence study of BE and BDF2 in z (Section "Convergence and Error
% Analysis" of the paper): the table of L1 errors and the log-log error
% figure. A BDF2 solve with dz = 1e-6 is the reference solution, and
% each coarser solve is compared with it at z = 0.5 and z = 1.5.
%
% The study uses its own configuration, not the baseline of the other
% scripts: dr = 0.01 (N_r = 90), D = 0.01, r1 = 0.1, C = 0.4, T = 310.5 K,
% and R(z) from the Back et al. areas normalized by their maximum radius
% and splined over z in [0.5, 1.5] (beta = 72.08). These reproduce the
% paper's table exactly.
%
% Takes about 2 minutes, most of it the reference solve, which needs
% about 1.5 GB of memory.
%
% Standalone: run this file directly, no other script needs to run first.

here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'functions'));
outdir = fullfile(here, 'output');
if ~exist(outdir, 'dir'); mkdir(outdir); end
outdir = [outdir filesep];

% plaque cross-section areas, Back et al. (1984)
area_plaque = [7.4 7.5 7.3 7.6 7.5 7.5 7.5 7.6 7.7 7.7 7.6 7.6 7.5 7.6 7.6 7.4 7.3 7.1 7.1 7.0 6.7 6.8 ...
               6.6 6.1 6.1 5.8 5.8 5.7 5.7 5.6 5.4 5.3 5.2 5.1 4.9 5.0 4.9 4.8 4.8 4.9 5.0 5.1 5.0 4.9 ...
               4.8 4.7 4.5 4.4 4.1 3.9 4.0 4.0 4.0 3.9 3.9 4.0 4.0 4.1 4.1 4.1 4.1 4.4 4.8 5.0 5.3 5.6 ...
               5.8 6.1 6.0 6.1 6.1 6.0 5.8 5.6 5.6 5.8 6.0 6.4 6.6 6.7 6.8 6.7 6.8 6.9 7.2 7.2 7.1 7.0 ...
               6.9 7.0 7.3 7.2 7.1];
radii_plaque = sqrt(area_plaque/pi);
radii_plaque = radii_plaque/max(radii_plaque);
radii_plaque = [1 radii_plaque(16:end) 1]; % drop the first 15 entries, pad with R = 1
z_plaque = linspace(0.5, 1.5, numel(radii_plaque));

h_conv = 90; R = 1; r1_conv = 0.1; D_conv = 0.01; C_conv = 0.4; T_conv = 310.5;
m_conv = 0.07*exp(2.49*C_conv + (1107/T_conv)*exp(-1.69*C_conv));
Beta_conv = (1 - min(radii_plaque))/0.004;
k_vals = 400*2.^(0:8); % dz = 1/200 ... 1/51200 over z in [0,2]
dz = 2./k_vals;

% reference solution at z = 0.5 and z = 1.5
k_ref = 2e6;
sol = bdf2Eq4(h_conv,k_ref,r1_conv,R,convRadius(k_ref,z_plaque,radii_plaque), ...
    D_conv,m_conv,C_conv,Beta_conv);
ref05 = sol(:,k_ref/4+1);
ref15 = sol(:,3*k_ref/4+1);
clear sol

% rows: BE, BDF2
E05 = zeros(2, numel(k_vals));
E15 = zeros(2, numel(k_vals));
for i = 1:numel(k_vals)
    kc = k_vals(i);
    rv = convRadius(kc, z_plaque, radii_plaque);
    sols = {backEulerEq4(h_conv,kc,r1_conv,R,rv,D_conv,m_conv,C_conv,Beta_conv), ...
            bdf2Eq4(h_conv,kc,r1_conv,R,rv,D_conv,m_conv,C_conv,Beta_conv)};
    for s = 1:2
        E05(s,i) = norm(ref05 - sols{s}(:,kc/4+1), 1);
        E15(s,i) = norm(ref15 - sols{s}(:,3*kc/4+1), 1);
    end
end
save([outdir 'convergence_errors.mat'], 'dz', 'E05', 'E15');

E = [E05; E15]'; % columns: BE 0.5, BDF2 0.5, BE 1.5, BDF2 1.5
fprintf('\nL1 errors (N_r = %d)\n', h_conv);
fprintf('%-9s %10s %10s %10s %10s\n', '', 'z = 0.5', '', 'z = 1.5', '');
fprintf('%-9s %10s %10s %10s %10s\n', 'dz', 'BE', 'BDF2', 'BE', 'BDF2');
for i = 1:numel(k_vals)
    fprintf('%-9s %10.2e %10.2e %10.2e %10.2e\n', sprintf('1/%d', k_vals(i)/2), E(i,:));
end
fprintf('\nObserved order between successive dz\n');
disp(log2(E(1:end-1,:)./E(2:end,:)));
p = log2(E(1,:)./E(end,:))/(numel(dz)-1); % from the coarsest to the finest dz
fprintf('Overall order: BE %.2f, BDF2 %.2f (z = 0.5); BE %.2f, BDF2 %.2f (z = 1.5)\n', p);

figure('Visible','off','Units','inches','Position',[0 0 6.9133 5.185]);
co = get(groot, 'defaultAxesColorOrder');
loglog(dz, E05(1,:), 'o-', 'Color', co(1,:))
hold on
loglog(dz, E15(1,:), 'o--', 'Color', co(1,:))
loglog(dz, E05(2,:), 'o-', 'Color', co(2,:))
loglog(dz, E15(2,:), 'o--', 'Color', co(2,:))
hold off
xlabel('Δz')
ylabel('L^1 Error')
legend('Backward Euler (z = 0.5)', 'Backward Euler (z = 1.5)', ...
    'Backward Difference Formula 2 (z = 0.5)', 'Backward Difference Formula 2 (z = 1.5)', ...
    'Location', 'northwest');
xlim([1e-5 1e-2]); xticks(10.^(-5:-2));
ylim([1e-9 1e-1]);
set(gcf,'Theme','light');
% R2025a hides the 10^-5 label where it meets the 10^-9 label; draw it so
% the axis is labeled at both ends, as in the paper's figure
ax = gca;
t = text(1e-5, 1e-9, '10^{-5}', 'HorizontalAlignment', 'center', ...
    'VerticalAlignment', 'top', 'FontSize', ax.FontSize, 'Color', ax.XColor);
t.Units = 'points'; t.Position(2) = t.Position(2) - 4;
print(gcf, '-dpng', '-r300', [outdir 'fig_convergence.png']);
close(gcf);

function r_vals = convRadius(k, z_plaque, radii_plaque)
    % R(z) on the k-step z grid: R = 1 outside the plaque region
    z = linspace(0, 2, k+1);
    idx = k/4+1:k-k/4+1;
    r_vals = ones(1, k+1);
    r_vals(idx) = interp1(z_plaque, radii_plaque, z(idx), 'spline');
end
