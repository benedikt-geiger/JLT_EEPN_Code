function acc = evaluate_model_accuracy(y_classic, y_model, Tx_symbols, discard, block_length, tgn_power)
%EVALUATE_MODEL_ACCURACY Pathwise accuracy metrics of a model output
%against the classical simulation, both aligned to the same symbols.
%   acc = EVALUATE_MODEL_ACCURACY(y_classic, y_model, Tx_symbols, discard,
%   block_length, tgn_power) compares, on the interior samples
%   discard+1 : N-discard (further trimmed to a whole number of blocks),
%       d_c = y_classic - Tx_symbols   (classical distortion)
%       d_m = y_model   - Tx_symbols   (model distortion)
%       e   = y_model - y_classic      (model error)
%   All powers are plain mean(abs(.)^2), without mean removal (README:
%   errorPower/blockErrorPower). tgn_power is an optional symbol-rate
%   vector of the TGN model power (e.g. calculate_EEPN_distortion_power_
%   LO_phase_cancellation) on the full sequence length; it is block-
%   averaged over exactly the same blocks.
%
%   acc = EVALUATE_MODEL_ACCURACY(acc_cell) pools a cell array of results
%   from independent realizations by adding the energy sums and
%   concatenating the block vectors (never by averaging dB values).
%
%   Fields of acc:
%     sum_dc2, sum_dm2, sum_e2, sum_dmdc, n - energy sums (pooling basis)
%     Pc_b, Pm_b, E_b, Pt_b - block powers of d_c, d_m, e and the TGN model
%     P_c          - mean classical distortion power
%     bias_dB      - 10*log10(sum|d_m|^2 / sum|d_c|^2): SNR error of the model
%     MER_dB       - 10*log10(sum|e|^2 / sum|d_c|^2): model error ratio, the
%                    share of the classical distortion that the model does
%                    not reproduce pathwise
%     err_power_dB - 10*log10(mean|e|^2): absolute model error power relative
%                    to the unit-power symbols, i.e. the SNR-equivalent
%                    uncertainty the model adds (MER is only the relative view)
%     r_wave      - Re sum(d_m*conj(d_c)) / sqrt(sum|d_m|^2 * sum|d_c|^2)
%     r_block      - Pearson correlation of Pm_b and Pc_b (burst tracking)
%     nrmse_block  - sqrt(mean((Pm_b-Pc_b)^2)) / mean(Pc_b)
%     MER_burst_dB - MER over the 10 % of blocks with the largest Pc_b
%     tail_bias_dB - 10*log10(q99(Pm_b)/q99(Pc_b)), NaN below 100 blocks
%     bias_TGN_dB, r_block_TGN - same bias/correlation for the TGN power
%                    (NaN if tgn_power was not given)
%     MER_rep_dB   - per-realization MER_dB (pooled results only)

    if nargin == 1 && iscell(y_classic)
        acc = pool_results(y_classic);
        return
    end
    if nargin < 6
        tgn_power = [];
    end

    x = Tx_symbols(:);
    idx = (discard+1):(numel(x)-discard);
    num_blocks = floor(numel(idx)/block_length);
    idx = idx(1:num_blocks*block_length);

    x = x(idx);
    d_c = y_classic(idx) - x;
    d_m = y_model(idx) - x;
    e = y_model(idx) - y_classic(idx);
    d_c = d_c(:); d_m = d_m(:); e = e(:);

    block_mean = @(v) mean(reshape(v, block_length, num_blocks), 1).';

    acc.sum_dc2 = sum(abs(d_c).^2);
    acc.sum_dm2 = sum(abs(d_m).^2);
    acc.sum_e2 = sum(abs(e).^2);
    acc.sum_dmdc = sum(real(d_m .* conj(d_c)));
    acc.n = numel(idx);
    acc.Pc_b = block_mean(abs(d_c).^2);
    acc.Pm_b = block_mean(abs(d_m).^2);
    acc.E_b = block_mean(abs(e).^2);
    if isempty(tgn_power)
        acc.Pt_b = [];
    else
        tgn_power = tgn_power(:);
        acc.Pt_b = block_mean(tgn_power(idx));
    end
    acc.MER_rep_dB = [];

    acc = summarize(acc);
end

function acc = pool_results(acc_cell)
    acc_cell = acc_cell(:);
    pooled.sum_dc2 = sum(cellfun(@(a) a.sum_dc2, acc_cell));
    pooled.sum_dm2 = sum(cellfun(@(a) a.sum_dm2, acc_cell));
    pooled.sum_e2 = sum(cellfun(@(a) a.sum_e2, acc_cell));
    pooled.sum_dmdc = sum(cellfun(@(a) a.sum_dmdc, acc_cell));
    pooled.n = sum(cellfun(@(a) a.n, acc_cell));
    pooled.Pc_b = concatenate_field(acc_cell, 'Pc_b');
    pooled.Pm_b = concatenate_field(acc_cell, 'Pm_b');
    pooled.E_b = concatenate_field(acc_cell, 'E_b');
    pooled.Pt_b = concatenate_field(acc_cell, 'Pt_b');
    pooled.MER_rep_dB = cellfun(@(a) a.MER_dB, acc_cell);
    acc = summarize(pooled);
end

function v = concatenate_field(acc_cell, name)
    parts = cellfun(@(a) a.(name), acc_cell, 'UniformOutput', false);
    v = vertcat(parts{:});
end

function acc = summarize(acc)
    acc.P_c = acc.sum_dc2/acc.n;
    acc.bias_dB = 10*log10(acc.sum_dm2/acc.sum_dc2);
    acc.MER_dB = 10*log10(acc.sum_e2/acc.sum_dc2);
    acc.err_power_dB = 10*log10(acc.sum_e2/acc.n);
    acc.r_wave = acc.sum_dmdc/sqrt(acc.sum_dm2*acc.sum_dc2);

    acc.r_block = pearson(acc.Pm_b, acc.Pc_b);
    acc.nrmse_block = sqrt(mean((acc.Pm_b - acc.Pc_b).^2))/mean(acc.Pc_b);

    burst = acc.Pc_b >= quantile_sorted(acc.Pc_b, 0.9);
    acc.MER_burst_dB = 10*log10(sum(acc.E_b(burst))/sum(acc.Pc_b(burst)));

    if numel(acc.Pc_b) >= 100
        acc.tail_bias_dB = 10*log10(quantile_sorted(acc.Pm_b, 0.99)/quantile_sorted(acc.Pc_b, 0.99));
    else
        acc.tail_bias_dB = NaN;
    end

    if isempty(acc.Pt_b)
        acc.bias_TGN_dB = NaN;
        acc.r_block_TGN = NaN;
    else
        acc.bias_TGN_dB = 10*log10(mean(acc.Pt_b)/mean(acc.Pc_b));
        acc.r_block_TGN = pearson(acc.Pt_b, acc.Pc_b);
    end
end

function r = pearson(a, b)
    if numel(a) < 2
        r = NaN;
        return
    end
    c = corrcoef(a, b);
    r = c(1, 2);
end

function q = quantile_sorted(v, p)
    v = sort(v(:));
    q = v(min(numel(v), max(1, ceil(p*numel(v)))));
end
