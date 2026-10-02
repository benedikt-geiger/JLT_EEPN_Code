%TEST_ALLPASS_BACKEND_EQUIVALENCE Checks that apply_eepn_allpass_model's
%'fft' backend (overlap-save, batched FFTs) reproduces the 'block' backend
%(conv per block) and reports the speed-up.
%
%   Equality is exact up to floating-point error whenever the filter half
%   length T (taps) does not exceed the guard region of the block scheme
%   (guard = floor(overlap/2)); then the block edges of conv(...,'same')
%   never reach the kept samples. For T > guard the block backend truncates
%   the filter response at the block edges and the two backends differ by
%   design; that case is only reported, not asserted.
%   Console output only; nothing is written to disk.

clear; close all;
addpath('..'); addpath('../configs');

system_name = 'Terrestrial';                % 'ZR' | 'ZRplus' | 'Submarine' | 'Terrestrial', see configs/system_config.m
base = system_config(system_name);          % cfg.snr = 1300 dB (noise-free)
base.mod_order = 16; base.oversampling_factor = 2;
base.RRC_roll_off = 0.01; base.RRC_span = 200;
base.num_transmission_symbols = 2e5;
base.compensation_filter_taps = 60; base.compensation_block_length = 1000;
base.compensation_block_overlap = 0.95;
tol = 1e-10;

cfg = init_parameter(base);
rng(1);
[Rx_symbols, Tx_symbols, Rx_phi] = generate_received_symbols(cfg);
y_classic = LO_phase_cancellation(Rx_symbols, Rx_phi, cfg);
N = numel(Tx_symbols);

fprintf('N_CD = %d, N = %d\n', cfg.CD_memory, N);
fprintf('%5s %6s %6s %6s | %12s | %9s %9s %8s\n', 'taps', 'block', 'hop', 'guard', 'rel. diff', 't_block', 't_fft', 'speedup');
cases = [15 1000 50; 60 1000 50; 60 1000 5; 60 1000 200; 250 1000 50; 250 1000 5; 250 1200 10];
worst = 0;
for k = 1:size(cases, 1)
    c = cfg;
    c.compensation_filter_taps = cases(k, 1);
    c.compensation_block_length = cases(k, 2);
    c.compensation_block_overlap = 1 - cases(k, 3)/cases(k, 2);
    guard = floor(round(c.compensation_block_overlap*c.compensation_block_length)/2);
    discard = max(2*c.CD_memory, c.compensation_block_length);
    interior = (discard+1):(N-discard);

    tic; y_block = apply_eepn_allpass_model(Tx_symbols, Rx_phi, c); t_block = toc;
    tic; y_fft = apply_eepn_allpass_model(Tx_symbols, Rx_phi, c, struct('backend', 'fft')); t_fft = toc;
    rel = max(abs(y_fft(interior) - y_block(interior)))/sqrt(mean(abs(y_block(interior) - Tx_symbols(interior)).^2));
    worst = max(worst, rel);
    assert(rel < tol, 'Backends differ: rel. diff %.2e for taps=%d, block=%d, hop=%d.', rel, cases(k, :));
    fprintf('%5d %6d %6d %6d | %12.2e | %8.2fs %8.2fs %7.1fx\n', cases(k, 1), cases(k, 2), cases(k, 3), guard, rel, t_block, t_fft, t_block/t_fft);
end

% Edge case T > guard: reported only.
c = cfg; c.compensation_filter_taps = 500; c.compensation_block_length = 1000; c.compensation_block_overlap = 0.95;
guard = floor(round(c.compensation_block_overlap*c.compensation_block_length)/2);
discard = max(2*c.CD_memory, c.compensation_block_length);
interior = (discard+1):(N-discard);
y_block = apply_eepn_allpass_model(Tx_symbols, Rx_phi, c);
y_fft = apply_eepn_allpass_model(Tx_symbols, Rx_phi, c, struct('backend', 'fft'));
fprintf('Edge case taps=500 > guard=%d (expected to differ): rel. diff %.2e\n', guard, ...
    max(abs(y_fft(interior) - y_block(interior)))/sqrt(mean(abs(y_block(interior) - Tx_symbols(interior)).^2)));

% Metrics must agree as well.
c = cfg;
discard = max(2*c.CD_memory, c.compensation_block_length);
a_block = evaluate_model_accuracy(y_classic, apply_eepn_allpass_model(Tx_symbols, Rx_phi, c), Tx_symbols, discard, 1000);
a_fft = evaluate_model_accuracy(y_classic, apply_eepn_allpass_model(Tx_symbols, Rx_phi, c, struct('backend', 'fft')), Tx_symbols, discard, 1000);
assert(abs(a_block.MER_dB - a_fft.MER_dB) < 1e-6 && abs(a_block.bias_dB - a_fft.bias_dB) < 1e-6, 'Metrics differ between backends.');
fprintf('Baseline metrics identical: MER %.4f dB / %.4f dB, bias %.4f dB / %.4f dB.\n', ...
    a_block.MER_dB, a_fft.MER_dB, a_block.bias_dB, a_fft.bias_dB);
fprintf('All equivalence checks passed (worst relative difference %.2e, tolerance %.0e).\n', worst, tol);
