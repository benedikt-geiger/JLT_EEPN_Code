function result = run_timing_bandwidth_comparison(cfg, options)
%RUN_TIMING_BANDWIDTH_COMPARISON Paired comparisons of old and iterative TR.
% options optionally supplies seeds, cutoffs (Hz), blocks (symbols),
% loop_bandwidths (normalized) and make_plots. Default: five full-length seeds.
% Powers use the existing moving-variance metric. Confidence intervals use
% independent seeds, never overlapping per-symbol estimates as replicates.
    if nargin < 2
        options = struct();
    end
    seeds = option(options, 'seeds', 101:105);
    cutoffs = option(options, 'cutoffs', cfg.symbol_rate/cfg.CD_memory*logspace(-2.2,0.8,15));
    blocks = option(options, 'blocks', unique([round(logspace(2,log10(max(1e4,1.1*cfg.CD_memory)),8)),450,1000]));
    loops = option(options, 'loop_bandwidths', logspace(-4,-2.5,8));
    validateattributes(blocks, {'numeric'}, {'vector','integer','positive','nonempty'});
    % Allow repeated decision feedback to propagate boundary effects; use
    % the same conservative interior for all methods in this sweep.
    cfg.discard_symbols_analysis = max(cfg.discard_symbols_analysis,3*(max(blocks)+1000));
    if cfg.num_transmission_symbols <= 2*cfg.discard_symbols_analysis+1
        error('timing_recovery:AnalysisInterior', 'Increase record length or reduce the maximum observation block.');
    end
    validateattributes(seeds, {'numeric'}, {'vector','integer','nonnegative','nonempty'});
    if numel(unique(seeds)) ~= numel(seeds)
        error('timing_recovery:DuplicateSeeds', 'Use distinct seeds for independent-replication intervals.');
    end
    previousRng = rng;
    cleanup = onCleanup(@() rng(previousRng));
    theory = timing_bandwidth_theory(cfg, cutoffs);
    modes = [make_modes('brickwall', cutoffs), make_modes('symbolsync', loops), ...
        make_modes('symbolsync_mm', loops), make_modes('xcorr_fft', blocks), ...
        make_modes('blind_xcorr', blocks), make_modes('centered_da', blocks), ...
        make_modes('iterative', blocks), make_modes('block_oracle', blocks), ...
        {{'full_tr',0},{'fine_oracle',0},{'cpr_only',0}}];
    power = zeros(numel(seeds), numel(modes));
    model = nan(size(power));
    zeroTimingError = zeros(numel(seeds),1);
    for r = 1:numel(seeds)
        rng(seeds(r));
        [rx, tx, phi, rxup] = generate_received_symbols(cfg);
        c = cfg;
        c.timing_recovery_mode = 'phase_based';
        [~, modelTR, fit] = timing_recovery(rx, rxup, tx, phi, c);
        modelCPR = calculate_EEPN_distortion_power_CPR(phi, cfg);
        valid = cfg.discard_symbols_analysis+1:numel(rx)-cfg.discard_symbols_analysis-1;
        c.CPR_mode = 'phase_based';
        cprReference = CPR(rx, tx, phi, c);
        noTiming = apply_a1_correction(rx, fit.phase_estimate, zeros(size(rx)), fit.half_window, c);
        zeroTimingError(r) = max(abs(noTiming(valid)-cprReference(valid)));
        frequency = (-floor(numel(rx)/2):ceil(numel(rx)/2)-1).'*cfg.symbol_rate/numel(rx);
        for m = 1:numel(modes)
            family = modes{m}{1};
            value = modes{m}{2};
            c = cfg;
            c.timing_recovery_mode = 'blind';
            switch family
                case 'brickwall'
                    spectrum = fftshift(fft(fit.slope));
                    spectrum(abs(frequency)>value) = 0;
                    slope = real(ifft(ifftshift(spectrum)));
                    y = apply_a1_correction(rx, fit.phase_estimate, slope, fit.half_window, c);
                    paired = modelTR + theory.projection_gain*(fit.slope-slope).^2;
                    model(r,m) = mean(paired(valid)) + cfg.system_noise_power;
                case {'symbolsync','symbolsync_mm'}
                    c.timing_recovery_blind_algorithm = 'symbolsync';
                    c.timing_recovery_blind_symbolsync_loop_bandwidth = value;
                    c.timing_recovery_blind_symbolsync_ted = 'Zero-Crossing (decision-directed)';
                    if strcmp(family, 'symbolsync_mm')
                        c.timing_recovery_blind_symbolsync_ted = 'Mueller-Muller (decision-directed)';
                    end
                    y = timing_recovery(rx, rxup, tx, phi, c);
                case 'xcorr_fft'
                    c.timing_recovery_mode = 'data_aided';
                    c.timing_recovery_data_aided_algorithm = 'xcorr_fft';
                    c.timing_recovery_xcorr_block_length = value;
                    y = timing_recovery(rx, rxup, tx, phi, c);
                case 'blind_xcorr'
                    c.timing_recovery_blind_algorithm = 'xcorr';
                    c.timing_recovery_blind_xcorr_block_length = value;
                    y = timing_recovery(rx, rxup, tx, phi, c);
                case {'centered_da','iterative','block_oracle'}
                    c = timing_recovery_preset(cfg, 'terrestrial_iterative');
                    c.timing_recovery_blind_xcorr_block_length = value;
                    if strcmp(family, 'centered_da')
                        c.timing_recovery_mode = 'data_aided';
                        c.timing_recovery_data_aided_algorithm = 'xcorr_fft';
                        c.timing_recovery_xcorr_block_length = value;
                        c.timing_recovery_xcorr_alignment = 'center';
                    end
                    if strcmp(family, 'block_oracle')
                        slope = block_average(fit.slope, value, c.compensation_block_overlap);
                        y = apply_a1_correction(rx, fit.phase_estimate, slope, fit.half_window, c);
                        paired = modelTR + theory.projection_gain*(fit.slope-slope).^2;
                        model(r,m) = mean(paired(valid)) + cfg.system_noise_power;
                    else
                        y = timing_recovery(rx, rxup, tx, phi, c);
                    end
                case {'full_tr','fine_oracle'}
                    if strcmp(family, 'fine_oracle')
                        c = timing_recovery_preset(cfg, 'terrestrial_iterative');
                    end
                    y = apply_a1_correction(rx, fit.phase_estimate, fit.slope, fit.half_window, c);
                    model(r,m) = mean(modelTR(valid)) + cfg.system_noise_power;
                case 'cpr_only'
                    c.CPR_mode = 'phase_based';
                    y = CPR(rx, tx, phi, c);
                    model(r,m) = mean(modelCPR(valid)) + cfg.system_noise_power;
                otherwise
                    error('timing_recovery:UnknownFamily', 'Unknown comparison family.');
            end
            power(r,m) = mean(estimate_moving_error_power(y, tx, cfg));
        end
        if r == 1
            [welch, welchFrequency] = pwelch(fit.slope(valid), [], [], [], cfg.symbol_rate, 'centered');
        end
        fprintf('Bandwidth comparison: seed %d complete.\n', seeds(r));
    end
    result = struct('cfg', cfg, 'seeds', seeds, 'modes', {modes}, 'power', power, ...
        'model_power', model, 'theory', theory, 'welch', welch, 'welch_frequency', welchFrequency);
    result.snr_db = -10*log10(mean(power,1));
    result.zero_timing_max_error = zeroTimingError;
    result.snr_ci95 = snr_interval(power);
    if option(options, 'make_plots', true)
        plot_timing_bandwidth_comparison(result);
    end
end

function value = option(options, name, fallback)
    value = fallback;
    if isfield(options, name)
        value = options.(name);
    end
end

function modes = make_modes(family, values)
    modes = arrayfun(@(v) {family,v}, values(:).', 'UniformOutput', false);
end

function slope = block_average(input, block, overlap)
    hop = block-round(overlap*block);
    starts = (1:hop:numel(input)-block+1).';
    centers = starts + (block-1)/2;
    averages = arrayfun(@(s) mean(input(s:s+block-1)), starts);
    if isempty(starts)
        error('timing_recovery:ShortRecord', 'Block oracle requires a complete observation block.');
    elseif isscalar(starts)
        slope = repmat(averages, numel(input), 1);
    else
        position = min(max((1:numel(input)).',centers(1)),centers(end));
        slope = interp1(centers, averages, position, 'linear');
    end
end

function interval = snr_interval(power)
    if size(power,1) < 2
        interval = nan(2,size(power,2));
        return
    end
    margin = tinv(0.975,size(power,1)-1)*std(power,0,1)/sqrt(size(power,1));
    average = mean(power,1);
    % If the power interval reaches zero, the upper SNR bound is unbounded.
    interval = [-10*log10(average+margin); -10*log10(max(0,average-margin))];
end
