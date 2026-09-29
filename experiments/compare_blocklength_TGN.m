%COMPARE_BLOCKLENGTH_TGN Impact of the blocklength L on the distribution
%of the EEPN distortion power, TGN model only.
%
%   KnowledgeDataBase/BachelorStudi/HIWI.pdf (p.8-13, Fig. 2) shows that
%   averaging the instantaneous EEPN distortion power sigma^2_EEPN(ell)
%   over L neighbouring values shrinks its variance/CCDF spread. This
%   script reproduces that comparison using this repo's system model
%   (see Tex_Code/tex_files/02_system_model.tex, same parameters as
%   compare_CPR_modes.m) instead of the PDF's abstract N_CD=4000,
%   sigma^2=1 example, and only the "TGN model" curve (direct Rx_phi +
%   calculate_EEPN_distortion_power_CPR.m, no full Tx/channel/Rx pipeline,
%   no saddlepoint overlay) -- matching compare_CPR_modes_deep_tail.m's
%   approach for the same reason: it is the cheap path to many samples.
%
%   Blocklengths are swept as multiples of cfg.CD_memory (rather than
%   hard-coded absolute values as in the PDF), so the comparison still
%   spans both the L<N_CD and L>N_CD regimes regardless of the exact
%   CD_memory this config produces.
%
%   CCDF calculation: like compare_CPR_modes_deep_tail.m, this avoids
%   ecdf (slow and memory-heavy once sample counts run into the tens of
%   millions -- it returns one point per unique sample). Instead a fixed
%   threshold grid is evaluated once via a single sort + unique + interp1
%   pass per curve (local_counts_above below, copied from
%   compare_CPR_modes_deep_tail.m), whose output size is fixed
%   (NumGridPoints) regardless of the input sample count.
%
%   Smoothing: M independent TGN realizations (independent rng seeds, same
%   pattern as run_independent_replications.m / compare_CPR_modes_deep_
%   tail.m) are pooled per curve, instead of just lengthening a single
%   realization -- this also keeps the pooled samples for each L
%   genuinely independent draws (Code/README.md: "Für Monte-Carlo-
%   Unsicherheiten werden unabhängige Läufe verwendet"). The L=1
%   (unblocked) curve pools via running counts-above-threshold/sum/sumsq
%   accumulators (never concatenating raw per-replication samples, which
%   would be tens of millions of points each) exactly like compare_CPR_
%   modes_deep_tail.m; the per-L block-averaged curves are small enough
%   (at most a few thousand blocks per replication) to just concatenate.
%
%   Theoretical reference (per blocklength): Tex_Code/tex_files/
%   06_statistial_analysis.tex, Sec. "Block-based" (sec:statistics:block)
%   derives that the L-averaged statistic is itself a quadratic form
%   bar_Q = x'*B*x in an enlarged Gaussian vector, with
%   B = (1/L)*sum_{r=0}^{L-1} S_r'*A*S_r (A embedded repeatedly along the
%   diagonal of B, shifted by one each time) -- generalized chi-square
%   with the eigenvalues of B, for which that section gives no closed
%   form. Deliberately NOT using calculate_theoretical_ccdf.m's
%   Lugannani-Rice saddlepoint approximation here; instead B is built and
%   eig()'d numerically. Since undownsampled B is (CD_memory+L-1) x
%   (CD_memory+L-1) -- far too large to diagonalize at the L values swept
%   below -- this uses the "Downsampled Version" of the same tex file
%   (sec:statistics:downsampled, verified in
%   compare_downsampled_eigenvalues.m): summing K consecutive i.i.d.
%   Wiener increments is exactly one coarser increment of K times the
%   variance, so B is built at a K-times smaller size and its eigenvalues
%   rescaled by K. The coarse grid is aligned on the window *sample count*,
%   N_CD+1 = K*(N_CD_ds+1) (K real-valued), not on N_CD = K*N_CD_ds: the
%   latter leaves an O(1/N_CD_ds) scale bias (~2% at N_CD_ds=50) that shows
%   up as a constant gap between theory and simulation for every L; the
%   former reduces it to O(1/N_CD_ds^2). The eigenvalue spectrum used for
%   each L's theory curve is also plotted directly (Figure 2), to compare
%   how it shifts with L.

clear;
addpath('..');

%% Parameters (system model; see Tex_Code/tex_files/02_system_model.tex,
%  same values as compare_CPR_modes.m / compare_CPR_modes_deep_tail.m).
%  Only what Rx_phi generation and calculate_EEPN_distortion_power_CPR.m
%  need -- no modulation format or RRC/CPR-mode parameters, since no
%  symbols are ever generated here.
cfg.symbol_rate = 130e9;                    % Symbol rate in Baud
cfg.linewidth = 115e3;                      % LO linewidth in Hz
cfg.fiber_length = 2850;                    % Fiber length in km

cfg.oversampling_factor = 2;                % Oversampling factor

cfg.snr = 1300;                             % SNR in dB (effectively noise-free; isolates EEPN)

cfg.D_cd = 23e-12/(1e-9);                   % Chromatic dispersion parameter in s/(km*m)

%% Blocklengths swept, as multiples of cfg.CD_memory
L_multipliers = [0.25 0.5 1 2 4 8 16 32];   % Spans L<CD_memory and L>CD_memory

%% Sequence length + replications: sized so the largest L still gets a
%  decent, smooth block count. Total blocks for the largest L = M *
%  blocksForLargestL (e.g. 8*200 = 1600).
blocksForLargestL = 200;                    % Blocks per replication; more = smoother, longer runtime
M = 32;                                     % Independent replications pooled together (smoothing knob)
seed_offset = 0;                            % Replication r uses rng(seed_offset + r)

%% Fixed CCDF grid
NumGridPoints = 200;
target_ccdf_depth = 1e-9;                   % Grid upper bound reaches at least this deep

% cfg.num_transmission_symbols is only needed to size Rx_phi below; it is
% set once cfg.CD_memory (hence L_list) is known, right after init_parameter.
cfg.num_transmission_symbols = 1;           % Placeholder; init_parameter needs a scalar here
cfg = init_parameter(cfg);
cfg.discard_symbols_analysis = 2*cfg.CD_memory;

L_list = round(L_multipliers*cfg.CD_memory);
L_list = max(L_list, 1);                    % Guard against CD_memory too small for the 0.25x entry

cfg.num_transmission_symbols = max(L_list)*blocksForLargestL;
cfg = init_parameter(cfg);                  % Re-derive cfg.t/cfg.f etc. for the real symbol count
cfg.discard_symbols_analysis = 2*cfg.CD_memory;

fprintf('CD_memory = %d symbols, discard_symbols_analysis = %d symbols\n', ...
    cfg.CD_memory, cfg.discard_symbols_analysis);
fprintf('L_list = %s (multiples of CD_memory: %s)\n', ...
    mat2str(L_list), mat2str(L_multipliers));
fprintf('M = %d independent replications (%d symbols each)\n', M, cfg.num_transmission_symbols);

%% Downsampled block-matrix eigenvalues (theoretical reference, no
%  saddlepoint): n_ds chosen so the *largest* L still gives a B of
%  manageable size for eig() -- see header comment.
%
%  Alignment: the statistic depends on the window *sample count*
%  n = N_CD+1 (CPR: lambda_k = 1/(4n*sin^2(k*pi/(2n))) ~ n/(pi^2*k^2)), so one
%  coarse sample must stand for K fine samples on the n-scale:
%      N_CD+1 = K_ds*(N_CD_ds+1).
%  The earlier choice N_CD = K*N_CD_ds made the coarse window effectively
%  K-1 fine samples too long (n_eff = N_CD+K), i.e. every eigenvalue was
%  ~1+1/N_CD_ds too large -- an O(1/N_CD_ds) scale bias (~+1.7% mean,
%  ~+3.6% variance, +1.6..2.5% on all CCDF quantiles at N_CD_ds=50) that
%  showed up as a constant gap to the simulation for every L. With the
%  alignment above the bias is O(1/N_CD_ds^2) (<0.1%). K_ds only enters as
%  a scale factor on the increment variance/eigenvalues, so it does not
%  have to be an integer.
n_ds = 52;                                  % Window samples at the coarse scale (= N_CD_ds+1);
                                            % multiple of 4 so L_ds = m*n_ds is an exact integer
                                            % for every multiplier >= 0.25
K_ds = (cfg.CD_memory + 1)/n_ds;            % Real-valued scale: N_CD+1 = K_ds*(N_CD_ds+1)
N_CD_ds = n_ds - 1;
L_ds_list = round(L_multipliers*n_ds);      % Exact integers for every multiplier in L_multipliers
numTheorySamples = 2e5;                     % Monte Carlo draws of the eigenvalue-weighted chi-square sum
theoryChunkSize = 2e4;                      % Cap per-chunk memory regardless of numTheorySamples

sigma2_LO_symbol_rate = 2*pi*cfg.linewidth/cfg.symbol_rate;

fprintf('Downsampling: K=%.3f, N_CD_ds=%d (largest B is %dx%d), L_ds_list = %s\n', ...
    K_ds, N_CD_ds, N_CD_ds+max(L_ds_list)-1, N_CD_ds+max(L_ds_list)-1, mat2str(L_ds_list));

%% Theory (mean/variance of the *instantaneous*, unblocked power): used
%  only to size the threshold grid up front, not plotted as a curve.
lambda_CPR = calculate_theoretical_eigenvalues_CPR(cfg);
[mean_theory, var_theory] = calculate_theoretical_moments(lambda_CPR, cfg);

t_min = mean_theory*1e-4;
t_max = mean_theory + 10*sqrt(var_theory);
while calculate_theoretical_ccdf(t_max, lambda_CPR, cfg) > target_ccdf_depth
    t_max = t_max*2;
end
t_grid = logspace(log10(t_min), log10(t_max), NumGridPoints).';

%% Eigenvalues of the downsampled block matrix B, per L (independent of
%  the TGN realizations below, so computed once up front).
A_ds = build_A_CPR(N_CD_ds);   % Same N_CD_ds reused for every L (only L_ds changes)

mu_full_L1 = K_ds * eig(build_B_block(A_ds, N_CD_ds, 1));
mu_full_list = cell(1, numel(L_list));
for i = 1:numel(L_list)
    mu_full_list{i} = K_ds * eig(build_B_block(A_ds, N_CD_ds, L_ds_list(i)));
end

% Regression check of the downsampling alignment (see comment above):
% for L=1 the downsampled mean/variance must reproduce the exact full-N_CD
% closed form (mean_theory/var_theory from the exact CPR eigenvalues).
lambdas_ds_L1 = mu_full_L1*sigma2_LO_symbol_rate;
ratio_mean_ds = sum(lambdas_ds_L1)/mean_theory;
ratio_var_ds = 2*sum(lambdas_ds_L1.^2)/var_theory;
fprintf('Downsampling check (L=1, downsampled/exact): mean %.5f, variance %.5f\n', ...
    ratio_mean_ds, ratio_var_ds);
assert(abs(ratio_mean_ds-1) < 5e-3 && abs(ratio_var_ds-1) < 5e-3, ...
    'Downsampled L=1 mean/variance deviate from the exact theory by more than 0.5%%: check n_ds/K_ds alignment.');

%% M independent TGN realizations, pooled per curve
counts_above_L1_total = zeros(size(t_grid));
n1_total = 0;
sum_L1 = 0; sumsq_L1 = 0;

blockAvg_pooled = cell(1, numel(L_list));
for i = 1:numel(L_list)
    blockAvg_pooled{i} = [];
end

tic;
for r = 1:M
    rep_tic = tic;
    rng(seed_offset + r);

    Rx_delta_phi = sqrt(cfg.sigma2_LO)*randn(cfg.num_transmission_symbols*cfg.oversampling_factor, 1);
    Rx_phi = cumsum(Rx_delta_phi) + 2*pi*rand(1);

    EEPN_power = cfg.system_noise_power + calculate_EEPN_distortion_power_CPR(Rx_phi, cfg);
    EEPN_power = EEPN_power(cfg.discard_symbols_analysis+1:end-cfg.discard_symbols_analysis);
    n_r = numel(EEPN_power);

    counts_above_L1_total = counts_above_L1_total + local_counts_above(EEPN_power, t_grid);
    n1_total = n1_total + n_r;
    sum_L1 = sum_L1 + sum(EEPN_power);
    sumsq_L1 = sumsq_L1 + sum(EEPN_power.^2);

    for i = 1:numel(L_list)
        L = L_list(i);
        nBlocks = floor(n_r/L);
        blocks = reshape(EEPN_power(1:nBlocks*L), L, nBlocks);
        blockAvg_pooled{i} = [blockAvg_pooled{i}; mean(blocks, 1).']; %#ok<AGROW>
    end

    elapsed_so_far = toc;
    avg_per_rep = elapsed_so_far/r;
    eta = avg_per_rep*(M-r);
    fprintf('Replication %d/%d done (%.2f s, avg %.2f s/rep, elapsed %.1f s, ETA %.1f s).\n', ...
        r, M, toc(rep_tic), avg_per_rep, elapsed_so_far, eta);
end
elapsed = toc;
fprintf('Ran M=%d replications in %.2f s (%.2f s/replication). Pooled L=1 samples: %d\n', ...
    M, elapsed, elapsed/M, n1_total);

%% Figure 1: CCDF per blocklength (empirical, pooled over M) vs.
%  eigenvalue theory (Monte Carlo sampled from mu_full, no saddlepoint)
figure(); hold on;
legend_labels = cell(1, 2*(numel(L_list)+1));

mean_emp = sum_L1/n1_total;
var_emp = (sumsq_L1 - sum_L1^2/n1_total)/(n1_total-1);
h1 = semilogy(t_grid, counts_above_L1_total/n1_total, 'LineWidth', 2);
legend_labels{1} = sprintf('TGN model (L=1, N=%d)', n1_total);

theory_counts = local_theory_counts_above(mu_full_L1, sigma2_LO_symbol_rate, cfg.system_noise_power, ...
    numTheorySamples, t_grid, theoryChunkSize);
semilogy(t_grid, theory_counts/numTheorySamples, '--', 'Color', h1.Color, 'LineWidth', 1.5);
legend_labels{2} = 'Theory (eig, L=1)';

lambdas_L1 = mu_full_L1*sigma2_LO_symbol_rate;
mean_eig = sum(lambdas_L1); var_eig = 2*sum(lambdas_L1.^2);
fprintf('L=1: mean/var empirical=%.3e/%.3e, eig-theory=%.3e/%.3e\n', mean_emp, var_emp, mean_eig, var_eig);

for i = 1:numel(L_list)
    L = L_list(i);
    pooled = blockAvg_pooled{i};
    nBlocks = numel(pooled);

    counts_above = local_counts_above(pooled, t_grid);
    h = semilogy(t_grid, counts_above/nBlocks, 'LineWidth', 2);
    legend_labels{2*i+1} = sprintf('L=%d (%.2gxCD, N=%d)', L, L_multipliers(i), nBlocks);

    mu_full = mu_full_list{i};
    theory_counts = local_theory_counts_above(mu_full, sigma2_LO_symbol_rate, cfg.system_noise_power, ...
        numTheorySamples, t_grid, theoryChunkSize);
    semilogy(t_grid, theory_counts/numTheorySamples, '--', 'Color', h.Color, 'LineWidth', 1.5);
    legend_labels{2*i+2} = sprintf('Theory (eig, L=%d)', L);

    mean_emp = mean(pooled); var_emp = var(pooled);
    lambdas = mu_full*sigma2_LO_symbol_rate;
    mean_eig = sum(lambdas); var_eig = 2*sum(lambdas.^2);
    fprintf('L=%d: mean/var empirical=%.3e/%.3e, eig-theory=%.3e/%.3e (L_ds=%d, N=%d)\n', ...
        L, mean_emp, var_emp, mean_eig, var_eig, L_ds_list(i), nBlocks);
end

set(gca, 'YScale', 'log');
ylim([1e-3 1]);
xlabel('Total power (EEPN + noise)'); ylabel('CCDF');
legend(legend_labels, 'Interpreter', 'none');
title(sprintf('Impact of blocklength on EEPN power (TGN model, CD\\_memory=%d, M=%d)', cfg.CD_memory, M));
grid on;

%% Figure 2: eigenvalue spectra (mu_full, rescaled to full scale), per L
figure(); hold on;
eig_legend = cell(1, numel(L_list)+1);

mu_L1_sorted = sort(mu_full_L1, 'descend');
semilogy(1:numel(mu_L1_sorted), mu_L1_sorted, 'LineWidth', 1.5);
eig_legend{1} = sprintf('L=1 (%d modes)', numel(mu_L1_sorted));

for i = 1:numel(L_list)
    mu_sorted = sort(mu_full_list{i}, 'descend');
    semilogy(1:numel(mu_sorted), mu_sorted, 'LineWidth', 1.5);
    eig_legend{i+1} = sprintf('L=%d (%.2gxCD, %d modes)', L_list(i), L_multipliers(i), numel(mu_sorted));
end

set(gca, 'YScale', 'log');
xlabel('Mode index q'); ylabel('\mu_q (rescaled to full scale, K \times downsampled)');
legend(eig_legend, 'Interpreter', 'tex');
title(sprintf('Eigenvalue spectra of B (block-averaging matrix) per blocklength (N\\_CD\\_ds=%d, K=%d)', N_CD_ds, K_ds));
grid on;

%% Local functions
function A = build_A_CPR(N)
%BUILD_A_CPR Gram matrix A = H'*H/(N+1) for the CPR case, eq.
%   app:derivation_CPR. Copied from compare_derived_vs_numerical_
%   eigenvalues.m / compare_downsampled_eigenvalues.m's build_H_CPR
%   (matches calculate_theoretical_eigenvalues_CPR.m to numerical
%   precision, already regression-checked there).
    D = triu(ones(N+1, N));
    E = ones(N+1);
    H = (eye(N+1) - E/(N+1)) * D;
    A = (H.' * H) / (N + 1);
end

function B = build_B_block(A, N, L)
%BUILD_B_BLOCK Gram matrix B for the L-averaged statistic, Tex_Code/
%   tex_files/06_statistial_analysis.tex eq. (sec:statistics:block):
%   B = (1/L) * sum_{r=0}^{L-1} S_r'*A*S_r, i.e. A embedded repeatedly
%   along the diagonal of the (N+L-1)x(N+L-1) matrix B, shifted by one
%   row/column each time.
    B = zeros(N+L-1);
    for r = 0:L-1
        B(r+1:r+N, r+1:r+N) = B(r+1:r+N, r+1:r+N) + A;
    end
    B = B/L;
end

function counts_above = local_theory_counts_above(mu_full, sigma2, noise_power, numSamples, t_grid, chunkSize)
%LOCAL_THEORY_COUNTS_ABOVE Streamed Monte Carlo counts-above-threshold
%   for the generalized chi-square noise_power + sigma2*sum_q mu_full(q)*
%   Y_q^2 (Y_q iid N(0,1)) -- no saddlepoint/analytic CCDF approximation,
%   just sampling the (downsampled, rescaled) eigenvalue-weighted sum
%   directly. Processed in chunks of at most chunkSize samples so peak
%   memory stays bounded (~chunkSize*numel(mu_full) doubles) regardless
%   of numSamples, same streaming idea as compare_CPR_modes_deep_tail.m.
    counts_above = zeros(size(t_grid));
    remaining = numSamples;
    while remaining > 0
        n_chunk = min(chunkSize, remaining);
        Y2 = randn(n_chunk, numel(mu_full)).^2;
        samples = noise_power + sigma2*(Y2*mu_full(:));
        counts_above = counts_above + local_counts_above(samples, t_grid);
        remaining = remaining - n_chunk;
    end
end

function counts_above = local_counts_above(samples, t_grid)
%LOCAL_COUNTS_ABOVE Number of `samples` strictly greater than each
%   threshold in t_grid, i.e. P(X > t)*numel(samples) without dividing.
%   Copied from compare_CPR_modes_deep_tail.m's local function of the
%   same name: a single sort + step-function-interpolation pass, whose
%   output size is fixed by numel(t_grid) regardless of numel(samples) --
%   unlike ecdf, which returns one point per unique sample and becomes
%   slow/memory-heavy once sample counts run into the tens of millions.
    s = sort(samples(:));
    n = numel(s);

    [s_unique, ia] = unique(s, 'last');   % ia(k) = cumulative count of s <= s_unique(k)
    counts_le = interp1(s_unique, ia, t_grid, 'previous', 'extrap');
    counts_le(t_grid < s_unique(1)) = 0;
    counts_le(t_grid >= s_unique(end)) = n;

    counts_above = n - counts_le;
end
