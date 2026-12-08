% Wall-clock time of the transport solver (Section "Computational
% Performance" of the paper). Plotting and setup are not timed.
%   Part 1: one simulation per parameter configuration, all other
%           parameters at baseline (N_r = 360, dz = 2.5e-3, BDF2).
%   Part 2: BE vs BDF2 at the finest convergence step (dr = 0.01), and
%           the dz = 1e-6 reference solve (~1 min; set run_reference).
% Each time is the median of 5 identical runs after one warm-up run.
%
% Standalone: run this file directly, no other script needs to run first.

here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'functions'));
setup_geometry;
if ~exist('run_reference', 'var'); run_reference = true; end

visc = @(C) 0.07*exp(2.49*C + (1107/T)*exp(-1.69*C));
sim = @(D, C, r1, bc) bdf2Eq4(h,k,r1,R,r_vals,D,visc(C),C,Beta,bc);

% {study, configuration, D, C, r1, bc}
configs = {
    'Baseline',  'D=0.01, C=0.5, r1=0.1', 0.01,   0.5,  0.1,  'neumann'
    'BC',        'Dirichlet',             0.01,   0.5,  0.1,  'dirichlet'
    'D',         'D = 0.001',             0.001,  0.5,  0.1,  'neumann'
    'D',         'D = 0.0001',            0.0001, 0.5,  0.1,  'neumann'
    'C',         'C = 0.35',              0.01,   0.35, 0.1,  'neumann'
    'C',         'C = 0.40',              0.01,   0.40, 0.1,  'neumann'
    'C',         'C = 0.55',              0.01,   0.55, 0.1,  'neumann'
    'r1',        'r1 = 0.05',             0.01,   0.5,  0.05, 'neumann'
    'r1',        'r1 = 0.2',              0.01,   0.5,  0.2,  'neumann'
    'r1',        'r1 = 0.3',              0.01,   0.5,  0.3,  'neumann'
};

fprintf('\nPart 1: one simulation per configuration (N_r = %d, %d axial steps, BDF2)\n', h, k);
fprintf('%-9s %-24s %9s %12s\n', 'Study', 'Configuration', 'Time (s)', 'vs baseline');
for i = 1:10; sim(0.01, 0.5, 0.1, 'neumann'); end % warm up MATLAB before timing
t = zeros(size(configs,1), 1);
for c = 1:size(configs,1)
    t(c) = medTime(@() sim(configs{c,3:6}));
    fprintf('%-9s %-24s %9.4f %11.2fx\n', configs{c,1:2}, t(c), t(c)/t(1));
end

fprintf('\nPart 2: convergence study (N_r = 90)\n');
h_conv = 90;
m0 = visc(0.5);
k_fine = 2*51200;
rv = stenosisRadius(linspace(0,2,k_fine+1));
tBE = medTime(@() backEulerEq4(h_conv,k_fine,0.1,R,rv,0.01,m0,0.5,Beta));
tBDF = medTime(@() bdf2Eq4(h_conv,k_fine,0.1,R,rv,0.01,m0,0.5,Beta));
fprintf('BE,   dz = 1/51200 (%d steps): %7.2f s\n', k_fine, tBE);
fprintf('BDF2, dz = 1/51200 (%d steps): %7.2f s\n', k_fine, tBDF);
if run_reference
    k_ref = 2e6;
    rv = stenosisRadius(linspace(0,2,k_ref+1));
    tic; bdf2Eq4(h_conv,k_ref,0.1,R,rv,0.01,m0,0.5,Beta); t_ref = toc; % one run
    fprintf('BDF2, dz = 1e-6 reference (%d steps): %.1f s\n', k_ref, t_ref);
end

cpu = getenv('PROCESSOR_IDENTIFIER'); % Windows
if isempty(cpu) && isfile('/proc/cpuinfo') % Linux
    cpu = regexp(fileread('/proc/cpuinfo'), 'model name\s*:\s*([^\n]*)', 'tokens', 'once');
    cpu = strjoin(cpu, '');
elseif isempty(cpu) && ismac
    [~, cpu] = system('sysctl -n machdep.cpu.brand_string');
end
fprintf('\nCPU: %s\nMATLAB version: %s\nComputational threads: %d\n', ...
    strtrim(cpu), version, maxNumCompThreads);

function tm = medTime(f)
    % one untimed warm-up run, then the median of 5 timed runs
    f();
    runs = zeros(1, 5);
    for i = 1:5
        tic; f(); runs(i) = toc;
    end
    tm = median(runs);
end
