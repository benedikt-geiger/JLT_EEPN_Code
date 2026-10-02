%COMPARE_SYMBOL_SYNCHRONIZER_SWEEP Sweep RRC_roll_off and oversampling_factor
%to find where each comm.SymbolSynchronizer TED stops locking, down to the
%ECOC26 reference parametrization (RRC_roll_off=0.01, oversampling_factor=2
%used by compare_CPR_modes.m/compare_timing_recovery_modes.m).
%
%   compare_symbol_synchronizer.m established that all four TEDs lock
%   cleanly at RRC_roll_off=0.25, oversampling_factor=4. This script sweeps
%   both parameters down toward the reference values to find the actual
%   boundary of "works" vs. "fails", instead of guessing.
%
%   To keep the sweep fast, only the lock/alignment-confidence diagnostics
%   are computed at each grid point (correlation-peak sharpness between
%   |Tx_symbols| and |Rx_sync|, plus a per-segment slip check) -- not the
%   full final CPR('data_aided') cleanup + estimate_moving_error_power
%   stage from compare_symbol_synchronizer.m, since that is not needed to
%   answer "does it work here". A shorter sequence (1e5 symbols instead of
%   2e5) is used for the same reason.
%
%   Self-contained: does not modify CPR.m, generate_received_symbols.m, or
%   any private/ helper; reimplements the small pieces it needs locally,
%   same as compare_symbol_synchronizer.m (Code/private/* is not visible
%   to Code/experiments/*.m files).

clear; close all;
addpath('..'); addpath('../configs');

system_name = 'Terrestrial';     % 'ZR' | 'ZRplus' | 'Submarine' | 'Terrestrial', see configs/system_config.m

TED_names = {'Mueller-Muller (decision-directed)', 'Zero-Crossing (decision-directed)', ...
             'Gardner (non-data-aided)', 'Early-Late (non-data-aided)'};

roll_off_grid = [0.01 0.02 0.05 0.10 0.15 0.20 0.25];
oversampling_grid = [2 4];
num_symbols_sweep = 1e5;
lock_peak_ratio_threshold = 3;   % correlation peak vs. next-highest sidelobe; well below the
                                  % ~100+ seen for confirmed-working configurations in
                                  % compare_symbol_synchronizer.m, well above ~1 (no real peak)

results = struct('roll_off', {}, 'oversampling_factor', {}, 'ted', {}, ...
    'locked', {}, 'slip', {}, 'peak_ratio', {}, 'lag', {});
idx = 0;

for os = oversampling_grid
    for ro = roll_off_grid
        cfg = build_base_cfg(system_name, os, ro, num_symbols_sweep);
        rng(2);
        [Rx_symbols, Tx_symbols, ~, Rx_symbols_up] = generate_received_symbols(cfg);
        fprintf('\n--- oversampling_factor=%d, RRC_roll_off=%.3f (CD_memory=%d) ---\n', ...
            os, ro, cfg.CD_memory);

        for t = 1:numel(TED_names)
            ted_name = TED_names{t};
            try
                r = check_one_ted(Rx_symbols, Tx_symbols, Rx_symbols_up, cfg, ted_name, ...
                    lock_peak_ratio_threshold);
            catch ME
                r = struct('locked', false, 'slip', true, 'peak_ratio', NaN, 'lag', NaN);
                fprintf('  [%s] ERROR: %s\n', ted_name, ME.message);
            end

            idx = idx + 1;
            results(idx).roll_off = ro;
            results(idx).oversampling_factor = os;
            results(idx).ted = ted_name;
            results(idx).locked = r.locked;
            results(idx).slip = r.slip;
            results(idx).peak_ratio = r.peak_ratio;
            results(idx).lag = r.lag;

            if r.locked && ~r.slip
                status = 'OK';
            elseif r.locked
                status = 'LOCK+SLIP';
            else
                status = 'FAIL';
            end
            fprintf('  [%s] %-10s (peak_ratio=%.2f, lag=%d)\n', ted_name, status, r.peak_ratio, r.lag);
        end
    end
end

%% Summary table
fprintf('\n=== Sweep summary ===\n');
fprintf('%-38s %4s %10s %8s %6s %10s\n', 'TED', 'os', 'roll_off', 'locked', 'slip', 'peak_ratio');
for i = 1:numel(results)
    fprintf('%-38s %4d %10.3f %8d %6d %10.2f\n', results(i).ted, results(i).oversampling_factor, ...
        results(i).roll_off, results(i).locked, results(i).slip, results(i).peak_ratio);
end

%% Heatmap-style status plot, one subplot per oversampling_factor
figure();
for k = 1:numel(oversampling_grid)
    os = oversampling_grid(k);
    subplot(1, numel(oversampling_grid), k);
    status_matrix = zeros(numel(TED_names), numel(roll_off_grid));
    for i = 1:numel(results)
        if results(i).oversampling_factor ~= os
            continue;
        end
        ti = find(strcmp(TED_names, results(i).ted));
        ri = find(roll_off_grid == results(i).roll_off);
        if results(i).locked && ~results(i).slip
            status_matrix(ti, ri) = 2;     % OK
        elseif results(i).locked
            status_matrix(ti, ri) = 1;     % locked but slipping
        else
            status_matrix(ti, ri) = 0;     % failed
        end
    end
    imagesc(status_matrix, [0 2]);
    colormap(gca, [0.80 0.20 0.20; 0.90 0.70 0.20; 0.20 0.70 0.30]);
    set(gca, 'XTick', 1:numel(roll_off_grid), 'XTickLabel', string(roll_off_grid));
    set(gca, 'YTick', 1:numel(TED_names), 'YTickLabel', TED_names, 'TickLabelInterpreter', 'none');
    xlabel('RRC roll-off');
    title(sprintf('oversampling\\_factor = %d', os));
end
sgtitle('Symbol synchronizer lock status (red=fail, yellow=lock+slip, green=OK)');


%% ---- Local functions ----

function cfg = build_base_cfg(system_name, oversampling_factor, roll_off, num_symbols)
%BUILD_BASE_CFG Same physical parameters as compare_CPR_modes.m (from
%configs/system_config.m), with oversampling_factor/RRC_roll_off/
%num_transmission_symbols as the swept/reduced quantities.
    cfg = system_config(system_name);
    cfg.mod_order = 16;

    cfg.oversampling_factor = oversampling_factor;
    cfg.RRC_roll_off = roll_off;
    cfg.RRC_span = 200;

    cfg.num_transmission_symbols = num_symbols;

    cfg.CPR_window_length = 500;
    cfg.block_length_SNR_evaluation = 500;

    cfg = init_parameter(cfg);
    cfg.discard_symbols_analysis = 2*cfg.CD_memory;
end

function [is_decision_directed, loop_bw, damping] = build_symbolsync_params(ted_name)
%BUILD_SYMBOLSYNC_PARAMS Same per-TED loop parameters as
%compare_symbol_synchronizer.m (see that file for the rationale).
    switch ted_name
        case 'Zero-Crossing (decision-directed)'
            is_decision_directed = true; loop_bw = 0.0009; damping = 0.907;
        case 'Mueller-Muller (decision-directed)'
            is_decision_directed = true; loop_bw = 0.01; damping = 1.0;
        case 'Gardner (non-data-aided)'
            is_decision_directed = false; loop_bw = 0.01; damping = 1.0;
        case 'Early-Late (non-data-aided)'
            is_decision_directed = false; loop_bw = 0.01; damping = 1.0;
        otherwise
            error('compare_symbol_synchronizer_sweep:UnknownTED', 'Unknown TED "%s".', ted_name);
    end
end

function result = check_one_ted(Rx_symbols, Tx_symbols, Rx_symbols_up, cfg, ted_name, peak_ratio_threshold)
%CHECK_ONE_TED Lightweight lock/alignment-confidence check for one TED at
%one grid point (precorrection if decision-directed -> synchronizer ->
%magnitude-based alignment -> slip check). No final CPR cleanup or error
%power (see file header for why that is skipped here).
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
    [Rx_sync, ~] = synchronizer(sync_input);

    [Tx_aligned, Rx_aligned, lag, peak_ratio] = align_lite(Tx_symbols, Rx_sync);
    slip = check_slips_lite(Tx_aligned, Rx_aligned);

    locked = peak_ratio > peak_ratio_threshold;
    result = struct('locked', locked, 'slip', slip, 'peak_ratio', peak_ratio, 'lag', lag);
end

function [Tx_aligned, Rx_aligned, lag, peak_ratio] = align_lite(Tx_symbols, Rx_sync)
%ALIGN_LITE Magnitude-based cross-correlation alignment, same approach as
%align_symbolsync_output in compare_symbol_synchronizer.m, without the
%tau bookkeeping (not needed here).
    Tx_symbols = Tx_symbols(:);
    Rx_sync = Rx_sync(:);

    ax = abs(Tx_symbols);
    ay = abs(Rx_sync);

    lag = finddelay(ax, ay);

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
    else
        Tx_aligned = Tx_symbols;
        Rx_aligned = Rx_sync(1-lag:end);
    end
    n_common = min(length(Tx_aligned), length(Rx_aligned));
    Tx_aligned = Tx_aligned(1:n_common);
    Rx_aligned = Rx_aligned(1:n_common);
end

function slip = check_slips_lite(Tx_aligned, Rx_aligned)
%CHECK_SLIPS_LITE Same per-segment realignment check as check_slips in
%compare_symbol_synchronizer.m.
    n = min(length(Tx_aligned), length(Rx_aligned));
    n_segments = 10;
    seg_len = floor(n/n_segments);
    slip = false;
    if seg_len < 200
        return;
    end
    for s = 1:n_segments
        idx = (s-1)*seg_len+1 : s*seg_len;
        seg_lag = finddelay(abs(Tx_aligned(idx)), abs(Rx_aligned(idx)));
        if seg_lag ~= 0
            slip = true;
        end
    end
end
