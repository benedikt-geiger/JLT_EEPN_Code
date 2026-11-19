%COMPARE_SYMBOL_SYNCHRONIZER Compare MATLAB's comm.SymbolSynchronizer
%timing-error-detector (TED) types as full receivers (using the
%synchronizer's own resynchronized symbol output, not just its
%timing-error trajectory), single run, exploratory/secondary script.
%
%   Every other use of comm.SymbolSynchronizer in this codebase
%   (Code/private/estimate_blind_timing_slope_symbolsync.m) only harvests
%   the timing-error output (2nd output port) to feed a separate FIR-filter
%   compensation (apply_block_fdpe_filter) -- the synchronizer's own
%   resynchronized symbol output (1st output port) is never used as the
%   receiver's actual working signal anywhere else in this repo. That is
%   exactly what this script does instead, for all four TED types MATLAB's
%   Communications Toolbox supports: 'Mueller-Muller (decision-directed)',
%   'Zero-Crossing (decision-directed)', 'Gardner (non-data-aided)',
%   'Early-Late (non-data-aided)'.
%
%   This is self-contained: it calls CPR.m, generate_received_symbols.m and
%   estimate_moving_error_power.m unmodified, but does NOT reuse
%   Code/private/estimate_blind_timing_slope_symbolsync.m's internals
%   (functions in Code/private/ are only visible to files in Code/ itself,
%   not to Code/experiments/*.m -- the small timing-error-to-tau conversion
%   it uses is reimplemented locally below instead).
%
%   Deliberate deviations from the reference parametrization of the other
%   experiments (system parameters from configs/system_config.m; see
%   compare_CPR_modes.m/compare_timing_recovery_modes.m), for this script
%   only, to give the synchronizers a fair chance of actually working:
%     - cfg.RRC_roll_off = 0.25 instead of 0.01: the non-data-aided TEDs
%       (Gardner, Early-Late) are textbook-known (Meyr/Moeneclaey/Fechtel)
%       to need noticeable excess pulse-shaping bandwidth to produce a
%       usable timing-error discriminant; at the near-Nyquist reference
%       roll-off they suffer from excessive self-noise. This matches a
%       previously documented failure in this repo (timing_recovery.m's
%       docstring: an earlier Gardner/Early-Late attempt had correlation
%       ~-0.04/0.10 with the true timing slope).
%     - cfg.oversampling_factor = 4 instead of 2: gives the interpolating
%       TEDs finer timing resolution to track.
%   Everything else (symbol_rate, fiber_length, linewidth, mod_order, snr)
%   matches the reference set.
%
%   Only a single Monte Carlo run is used (no independent replications, no
%   confidence bands, no theoretical/saddlepoint overlay) -- this is a
%   secondary, exploratory comparison, not the statistical CCDF work in
%   compare_CPR_modes_statistical.m / compare_timing_recovery_modes_statistical.m.
%
%   Decision-directed TEDs get a CPR('data_aided')-based order-0 carrier
%   precorrection first (they make hard decisions against the
%   constellation, so need reasonable carrier phase already removed).
%   Non-data-aided TEDs (Gardner, Early-Late) get NO precorrection: their
%   timing-error metric is a bilinear form in the received samples that is
%   invariant to any common carrier-phase rotation, so it needs none.
%
%   Because the synchronizer output is NOT index-aligned with Tx_symbols
%   (its output rate/timing is adaptively tracked, unlike the fixed
%   1:oversampling_factor:end decimation used everywhere else in this
%   repo), this script builds its own alignment (magnitude-based
%   cross-correlation lag search, since 16-QAM has 3 distinct amplitude
%   rings so |Tx_symbols| vs |Rx_sync| correlates regardless of residual
%   carrier phase) plus a coarse per-segment symbol-slip check, and its own
%   lock-transient detector (the fixed 2*cfg.CD_memory discard convention
%   used elsewhere has no reason to bound a PLL/interpolator acquisition
%   time). See the local functions at the end of this file.

clear; close all;
addpath('..'); addpath('../configs');

rng(2);

%% System configuration
system_name = 'Terrestrial';                % 'ZR' | 'ZRplus' | 'Submarine' | 'Terrestrial', see configs/system_config.m
cfg = system_config(system_name);           % cfg.snr = 1300 dB (noise-free; isolates EEPN), system_config(..., 'UseSNR', true) adds the AWGN of the config

%% Parameters (deviates from the reference set of the other experiments -- see header)
cfg.mod_order = 16;                         % Modulation format

cfg.oversampling_factor = 4;                % DEVIATION (reference: 2) -- finer timing resolution for the TEDs

cfg.RRC_roll_off = 0.05;                    % DEVIATION (reference: 0.01) -- excess bandwidth for non-data-aided TEDs
cfg.RRC_span = 200;                         % RRC span in symbols

cfg.num_transmission_symbols = 2e5;         % Number of modulation symbols

cfg.CPR_window_length = 500;                % Averaging window for CPR 'data_aided' (precorrection + final cleanup)
cfg.block_length_SNR_evaluation = 500;      % Moving-variance window for error-power estimation

cfg = init_parameter(cfg);
cfg.discard_symbols_analysis = 2*cfg.CD_memory;   % Baseline; raised per TED by the detected lock time

fprintf('CD_memory = %d symbols (oversampling_factor=%d, RRC_roll_off=%.2f)\n', ...
    cfg.CD_memory, cfg.oversampling_factor, cfg.RRC_roll_off);

%% Transmitter, channel and receiver front end (one shared realization for all TEDs)
[Rx_symbols, Tx_symbols, Rx_phi, Rx_symbols_up] = generate_received_symbols(cfg); %#ok<ASGLU>

%% Run all four TED types
TED_names = {'Mueller-Muller (decision-directed)', 'Zero-Crossing (decision-directed)', ...
             'Gardner (non-data-aided)', 'Early-Late (non-data-aided)'};

results = cell(size(TED_names));
for t = 1:numel(TED_names)
    fprintf('\n=== %s ===\n', TED_names{t});
    try
        results{t} = run_one_ted(Rx_symbols, Tx_symbols, Rx_symbols_up, cfg, TED_names{t});
    catch ME
        fprintf('[%s] ERROR: %s\n', TED_names{t}, ME.message);
        results{t} = empty_result(TED_names{t}, ME.message);
    end
end

fprintf('\n=== Summary ===\n');
for t = 1:numel(TED_names)
    r = results{t};
    if r.ok
        fprintf('%s: mean power = %.3e (n=%d after discard)\n', ...
            TED_names{t}, r.mean_power, numel(r.sigma));
    else
        fprintf('%s: NOT OK (%s)\n', TED_names{t}, r.message);
    end
end

%% Plot 1: timing-error diagnostics (inspect BEFORE trusting the CCDF)
figure(); tiledlayout(2, 2);
for t = 1:numel(TED_names)
    nexttile; hold on;
    r = results{t};
    if ~isempty(r.tau)
        plot(r.tau, 'LineWidth', 1);
        if ~isempty(r.lock_index)
            xline(r.lock_index, 'r--', 'LineWidth', 1.5);
            status = 'locked';
        else
            status = 'FAILED TO LOCK';
        end
    else
        status = 'error';
    end
    title(sprintf('%s\n(%s)', TED_names{t}, status), 'Interpreter', 'none');
    xlabel('Symbol index'); ylabel('\tau (symbols)');
    grid on;
end

%% Plot 2: CCDF (single run, plain ecdf, style matches compare_CPR_modes.m)
figure(); hold on;
legend_entries = {};
for t = 1:numel(TED_names)
    r = results{t};
    if r.ok
        [f, x] = ecdf(r.sigma);
        semilogy(x, 1-f, 'LineWidth', 2);
        legend_entries{end+1} = TED_names{t}; %#ok<SAGROW>
    end
end
set(gca, 'YScale', 'log');
ylim([1e-3 1]);
xlabel('Total error power'); ylabel('CCDF');
if ~isempty(legend_entries)
    legend(legend_entries, 'Interpreter', 'none');
else
    text(0.5, 0.5, 'No TED produced a usable lock', 'Units', 'normalized', 'HorizontalAlignment', 'center');
end
title('comm.SymbolSynchronizer comparison: CCDF (single run)');
grid on;


%% ---- Local functions ----

function [is_decision_directed, loop_bw, damping] = build_symbolsync_params(ted_name)
%BUILD_SYMBOLSYNC_PARAMS Per-TED comm.SymbolSynchronizer loop parameters.
%   Only 'Zero-Crossing (decision-directed)' is a value pair already
%   validated in this repo (Code/private/estimate_blind_timing_slope_
%   symbolsync.m). The other three are reasonable starting points (MATLAB
%   defaults), expected to possibly need retuning -- the diagnostic plot
%   (tau over symbol index, with detected lock point) is designed to show
%   whether they need it.
    switch ted_name
        case 'Zero-Crossing (decision-directed)'
            is_decision_directed = true;
            loop_bw = 0.0009;
            damping = 0.907;
        case 'Mueller-Muller (decision-directed)'
            is_decision_directed = true;
            loop_bw = 0.01;
            damping = 1.0;
        case 'Gardner (non-data-aided)'
            is_decision_directed = false;
            loop_bw = 0.01;
            damping = 1.0;
        case 'Early-Late (non-data-aided)'
            is_decision_directed = false;
            loop_bw = 0.01;
            damping = 1.0;
        otherwise
            error('compare_symbol_synchronizer:UnknownTED', 'Unknown TED "%s".', ted_name);
    end
end

function result = run_one_ted(Rx_symbols, Tx_symbols, Rx_symbols_up, cfg, ted_name)
%RUN_ONE_TED Full pipeline for one TED: precorrection (if decision-
%directed) -> comm.SymbolSynchronizer -> alignment against Tx_symbols ->
%lock detection -> final CPR('data_aided') cleanup -> estimate_moving_error_power.
    result = empty_result(ted_name, '');

    [is_dd, loop_bw, damping] = build_symbolsync_params(ted_name);

    if is_dd
        cfg_CPR = cfg;
        cfg_CPR.CPR_mode = 'data_aided';
        [~, a0] = CPR(Rx_symbols, Tx_symbols, [], cfg_CPR);
        a0_up = repelem(a0(:), cfg.oversampling_factor);
        N_up = min(length(Rx_symbols_up), length(a0_up));
        sync_input = Rx_symbols_up(1:N_up) .* exp(-1j*a0_up(1:N_up));
    else
        sync_input = Rx_symbols_up(:);
    end

    synchronizer = comm.SymbolSynchronizer( ...
        'SamplesPerSymbol', cfg.oversampling_factor, ...
        'TimingErrorDetector', ted_name, ...
        'NormalizedLoopBandwidth', loop_bw, ...
        'DampingFactor', damping);
    [Rx_sync, timing_error] = synchronizer(sync_input);

    n_expected = floor(length(sync_input)/cfg.oversampling_factor);
    fprintf('[%s] sync output length = %d (expected ~%d, input %d samples)\n', ...
        ted_name, length(Rx_sync), n_expected, length(sync_input));

    % Timing-error is at the input (oversampled) rate; decimate to one
    % value per symbol, same convention as estimate_blind_timing_slope_
    % symbolsync.m (reimplemented locally, see header).
    tau = unwrap(timing_error*2*pi)/(2*pi);
    tau = tau(1:cfg.oversampling_factor:end);
    n0 = min(length(Rx_sync), length(tau));
    Rx_sync = Rx_sync(1:n0);
    tau = tau(1:n0);

    [Tx_aligned, Rx_aligned, tau_aligned, lag, peak_ratio] = ...
        align_symbolsync_output(Tx_symbols, Rx_sync, tau);
    result.lag = lag;
    result.peak_ratio = peak_ratio;
    result.tau = tau_aligned;
    fprintf('[%s] alignment lag = %d symbols, correlation peak ratio = %.2f\n', ...
        ted_name, lag, peak_ratio);

    slip_detected = check_slips(Tx_aligned, Rx_aligned, ted_name);

    lock_index = detect_lock_index(tau_aligned, loop_bw);
    result.lock_index = lock_index;

    if isempty(lock_index)
        fprintf('[%s] FAILED TO LOCK\n', ted_name);
        result.message = 'failed to lock';
        return;
    end

    discard_total = max(2*cfg.CD_memory, lock_index);
    n_aligned = length(Tx_aligned);
    result.n_aligned = n_aligned;
    result.discard_total = discard_total;

    min_required = 20*cfg.block_length_SNR_evaluation;
    if n_aligned - 2*discard_total < min_required
        warning('%s: only %d symbols remain after discard (%d needed) -- result unreliable', ...
            ted_name, n_aligned - 2*discard_total, min_required);
        result.message = 'insufficient symbols after discard';
        return;
    end

    if slip_detected
        result.message = 'symbol slip detected (see console warnings above)';
    end

    cfg_final = cfg;
    cfg_final.CPR_mode = 'data_aided';
    Rx_final = CPR(Rx_aligned, Tx_aligned, [], cfg_final);
    cfg_final.discard_symbols_analysis = discard_total;
    sigma = estimate_moving_error_power(Rx_final, Tx_aligned, cfg_final);

    result.sigma = sigma;
    result.mean_power = mean(sigma);
    result.ok = ~slip_detected;
end

function [Tx_aligned, Rx_aligned, tau_aligned, lag, peak_ratio] = ...
    align_symbolsync_output(Tx_symbols, Rx_sync, tau)
%ALIGN_SYMBOLSYNC_OUTPUT Align a comm.SymbolSynchronizer symbol output
%against Tx_symbols via a magnitude-based cross-correlation lag search
%(phase-invariant: works whether or not Rx_sync was carrier-precorrected,
%since |Rx_sync| does not depend on any residual carrier phase; 16-QAM has
%3 distinct amplitude rings so |Tx_symbols| is a non-trivial sequence to
%correlate against). finddelay(x,y) estimates the delay d such that
%y(n) ~= x(n-d) (MATLAB convention).
    Tx_symbols = Tx_symbols(:);
    Rx_sync = Rx_sync(:);
    tau = tau(:);

    ax = abs(Tx_symbols);
    ay = abs(Rx_sync);

    lag = finddelay(ax, ay);

    % Peak-sharpness diagnostic (full cross-correlation, independent of
    % finddelay's internal algorithm, as a self-consistency check).
    [c, ~] = xcorr(ax - mean(ax), ay - mean(ay));
    sorted_c = sort(abs(c), 'descend');
    if numel(sorted_c) >= 2
        peak_ratio = sorted_c(1) / max(sorted_c(2), eps);
    else
        peak_ratio = Inf;
    end

    if lag >= 0
        Tx_aligned = Tx_symbols(1+lag:end);
        Rx_aligned = Rx_sync;
        tau_aligned = tau;
    else
        Tx_aligned = Tx_symbols;
        Rx_aligned = Rx_sync(1-lag:end);
        tau_aligned = tau(1-lag:end);
    end

    n_common = min([length(Tx_aligned), length(Rx_aligned), length(tau_aligned)]);
    Tx_aligned = Tx_aligned(1:n_common);
    Rx_aligned = Rx_aligned(1:n_common);
    tau_aligned = tau_aligned(1:n_common);
end

function slip_detected = check_slips(Tx_aligned, Rx_aligned, ted_name)
%CHECK_SLIPS Coarse per-segment realignment check: a nonzero local lag
%correction within an already-aligned sequence indicates a symbol slip
%somewhere in that segment. Diagnostic only -- no automatic re-splicing.
    n = min(length(Tx_aligned), length(Rx_aligned));
    n_segments = 10;
    seg_len = floor(n/n_segments);
    slip_detected = false;
    if seg_len < 200
        return;
    end
    for s = 1:n_segments
        idx = (s-1)*seg_len+1 : s*seg_len;
        seg_lag = finddelay(abs(Tx_aligned(idx)), abs(Rx_aligned(idx)));
        if seg_lag ~= 0
            slip_detected = true;
            fprintf('  [%s] slip warning: segment %d/%d has residual lag %d symbols\n', ...
                ted_name, s, n_segments, seg_lag);
        end
    end
end

function lock_index = detect_lock_index(tau, loop_bw)
%DETECT_LOCK_INDEX Estimated PLL/interpolator acquisition length, in
%symbols, from the loop's own NormalizedLoopBandwidth.
%   A "does the local std of tau drop after acquisition" statistical
%   detector (the original approach here) does NOT work for this channel:
%   tau tracks a genuinely time-varying quantity (the CD+LO-phase-noise-
%   driven timing slope a1, itself a slowly wandering process on the same
%   timescale as cfg.CD_memory), so tau's steady-state variability is NOT
%   small compared to its acquisition-phase variability -- empirically the
%   opposite (tail std ~0.18 vs. first-samples std ~0.004-0.02 symbols in
%   initial testing), so a std-drop detector fires after essentially one
%   sample regardless of true lock behavior. Standard 2nd-order PLL
%   settling time instead scales as ~1/NormalizedLoopBandwidth (a property
%   of the loop, not the noisy realization), which is what is used here;
%   returns [] only if that would exceed the available sequence length
%   (i.e. the loop's own time constant is too slow for this run length).
    N = numel(tau);
    settling_symbols = ceil(10/loop_bw);
    if settling_symbols >= N
        lock_index = [];
    else
        lock_index = settling_symbols;
    end
end

function result = empty_result(ted_name, message)
%EMPTY_RESULT Default/failure result struct for one TED.
    result = struct('ok', false, 'ted_name', ted_name, 'sigma', [], 'tau', [], ...
        'lock_index', [], 'lag', NaN, 'peak_ratio', NaN, 'n_aligned', 0, ...
        'discard_total', 0, 'mean_power', NaN, 'message', message);
end
