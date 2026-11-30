%EXPORT_WEIGHT_POWER_FOR_PAPER Mean power of the ISI weights Theta_l(q) of the EEPN-induced
%error for LO-PC and compensation orders P = 0 (CPR), 1 (timing recovery), 10 (adaptive
%filtering), Monte-Carlo simulation, as CSV for the figure in Sec. VI-A of the shared paper
%(e_l = j sum_q x_{l-q} Theta_l(q)).
%
%   Model level (LO phase only): theta^FDPE_l(f_k) = phi_{l-k} - phi_l on the CD window
%   k = -M..M, residual theta^res = Pi_P^perp theta^FDPE (genie-aided least-squares fit of
%   order P; LO-PC: no fit), weights Theta_l(q) = (1/N_CD) sum_k theta^res_l(f_k)
%   exp(j 2 pi k q/N_CD) (midpoint rule of the Fourier coefficient over the band).
%   Theta_l(-q) = conj(Theta_l(q)), so only q >= 0 is exported.
%   Normalization: E{|Theta_l(q)|^2}/(2 pi Delta_nu tau_CD) with tau_CD = N_CD T_sym, i.e.
%   divided by sigma2_ph N_CD. Console check: LO-PC closed form 1/12 (q = 0), 1/(2 pi^2 q^2).
%
%   Output (only if save_results): Tex_Code/data/weight_power/
%     weight_power_simulation.csv   q,LOPC,CPR,TR,AF10   (normalized mean power)
%     run_parameters.txt
%   Runtime ~20 s. The environment variable EEPN_WEIGHT_POWER_SAVE=1 sets save_results.

clear; close all;
addpath('..'); addpath('../configs');

% Write results to disk? Default false: a plain run only computes, prints and plots.
save_results = false;
if strcmp(getenv('EEPN_WEIGHT_POWER_SAVE'), '1')
    save_results = true;
end

rng(1);

%% System configuration (normalized results do not depend on it up to O(q^2/N_CD^2))
system_name = 'Terrestrial';
cfg = system_config(system_name);
cfg.oversampling_factor = 2;
cfg.num_transmission_symbols = 1e3;         % only sizes cfg.f in init_parameter; not used here
cfg = init_parameter(cfg);
N = cfg.CD_memory;                         % Paper N
N_CD = N + 1;                               % Paper N_CD
M = N/2;
sigma2_ph = 2*pi*cfg.linewidth/cfg.symbol_rate;

orders = [-1 0 1 10];                       % -1 = LO-PC (no fit)
names = {'LOPC', 'CPR', 'TR', 'AF10'};
q_max = 30;                                 % exported weight indices q = 0..q_max
num_windows = 2e4;                          % independent CD windows
batch = 1000;

fprintf('%s: N_CD = %d, %d windows\n', system_name, N_CD, num_windows);

%% Simulation
k = (-M:M).';
q = 0:q_max;
F = exp(1j*2*pi*k*q/N_CD)/N_CD;             % N_CD x (q_max+1)
Q = orthonormal_polynomials(M, max(orders));
P_all = zeros(q_max+1, numel(orders));      % sum of |Theta|^2
total = zeros(1, numel(orders));            % sum of the full residual power (Parseval over all q)
tic;
for b = 1:num_windows/batch
    dphi = sqrt(sigma2_ph)*randn(N, batch);
    phi = [zeros(1, batch); cumsum(dphi, 1)];          % phi at window positions 1..N_CD
    phi = phi - phi(M+1, :);                           % subtract phi_l (window center): FDPE after LO-PC
    theta_fdpe = flipud(phi);                          % row k+M+1 <-> phi_{l-k}
    for i = 1:numel(orders)
        if orders(i) < 0
            res = theta_fdpe;
        else
            Qp = Q(:, 1:orders(i)+1);
            res = theta_fdpe - Qp*(Qp.'*theta_fdpe);
        end
        Theta = F.'*res;                               % (q_max+1) x batch
        P_all(:, i) = P_all(:, i) + sum(abs(Theta).^2, 2);
        total(i) = total(i) + sum(mean(res.^2, 1));
    end
end
fprintf('Simulation: %.1f s\n', toc);
norm_power = P_all/num_windows/(sigma2_ph*N_CD);
norm_total = total/num_windows/(sigma2_ph*N_CD);

%% Key numbers
closed_LO = [1/12, 1./(2*pi^2*(1:q_max).^2)];
fprintf('\nLO-PC: q, simulation, closed form\n');
fprintf('%3d %10.5f %10.5f\n', [q(1:6); norm_power(1:6, 1).'; closed_LO(1:6)]);
fprintf('\n%-6s %10s %12s %12s %12s %12s\n', 'Scheme', 'total', 'share |q|<=1', '|q|<=3', '|q|<=10', '|q|<=30');
for i = 1:numel(orders)
    two_sided = [norm_power(1, i); 2*norm_power(2:end, i)];
    c = cumsum(two_sided)/norm_total(i);
    fprintf('%-6s %10.5f %11.1f%% %11.1f%% %11.1f%% %11.1f%%\n', names{i}, norm_total(i), 100*c(2), 100*c(4), 100*c(11), 100*c(31));
end
[~, i_pk] = max(norm_power(:, end));
fprintf('AF10 peak at q = %d\n', q(i_pk));

%% Preview
figure('Name', 'Weight power (paper)');
semilogy(q, norm_power, 'o'); grid on;
legend(names); xlabel('q'); ylabel('E\{|\Theta(q)|^2\}/(2\pi\Delta\nu\tau_{CD})');

%% Export
if save_results
    out_dir = fullfile('..', '..', 'Tex_Code', 'data', 'weight_power');
    if ~isfolder(out_dir), mkdir(out_dir); end
    fid = fopen(fullfile(out_dir, 'weight_power_simulation.csv'), 'w');
    fprintf(fid, 'q,%s\n', strjoin(names, ','));
    fprintf(fid, ['%d' repmat(',%.6g', 1, numel(orders)) '\n'], [q; norm_power.']);
    fclose(fid);
    fid = fopen(fullfile(out_dir, 'run_parameters.txt'), 'w');
    fprintf(fid, 'Written by Code/experiments/export_weight_power_for_paper.m on %s\n', char(datetime('now')));
    fprintf(fid, 'system = %s, N_CD = %d, linewidth = %g Hz, R_sym = %g Bd\n', system_name, N_CD, cfg.linewidth, cfg.symbol_rate);
    fprintf(fid, 'columns: q and E{|Theta_l(q)|^2}/(2 pi linewidth tau_CD) for LO-PC, P = 0, 1, 10 (genie-aided LS fit)\n');
    fprintf(fid, 'simulation: %d independent CD windows of the LO phase (model level), seed rng(1)\n', num_windows);
    fclose(fid);
    fprintf('Written to %s\n', out_dir);
else
    fprintf('save_results = false: nothing written.\n');
end

%% Local functions
function Q = orthonormal_polynomials(M, P)
%ORTHONORMAL_POLYNOMIALS Unit-norm sampled psi_p, k = -M..M, p = 0..P (QR of Legendre polynomials).
    t = (-M:M).'/M;
    L = zeros(2*M+1, P+1);
    L(:, 1) = 1;
    L(:, 2) = t;
    for r = 2:P
        L(:, r+1) = ((2*r-1)*t.*L(:, r) - (r-1)*L(:, r-1))/r;
    end
    [Q, ~] = qr(L, 0);
    Q = Q.*sign(sum(Q.*L, 1));
end
