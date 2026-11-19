function result = run_common_timing_bandwidth(cfg,cutoffs,seeds)
%RUN_COMMON_TIMING_BANDWIDTH Compare estimators under the identical ideal mask.
% Iterations count feedback rounds after the initial timing estimate; both
% blind variants use two initial continuous phase-refinement passes after BPS.
    previousRng = rng;
    cleanup = onCleanup(@() rng(previousRng));
    theory = timing_bandwidth_theory(cfg,cutoffs);
    power = zeros(numel(seeds),numel(cutoffs),4);
    reference = zeros(numel(seeds),2);
    for r = 1:numel(seeds)
        rng(seeds(r));
        [rx,tx,phi,rxup] = generate_received_symbols(cfg);
        c = cfg;
        c.CPR_mode = 'phase_based';
        reference(r,1) = measure(CPR(rx,tx,phi,c),tx,c);
        c.timing_recovery_mode = 'phase_based';
        reference(r,2) = measure(timing_recovery(rx,rxup,tx,phi,c),tx,c);
        for k = 1:numel(cutoffs)
            c.timing_recovery_cutoff_hz = cutoffs(k);
            c.timing_recovery_mode = 'phase_based';
            power(r,k,1) = measure(timing_recovery(rx,rxup,tx,phi,c),tx,c);
            c.timing_recovery_mode = 'data_aided';
            power(r,k,2) = measure(timing_recovery(rx,rxup,tx,phi,c),tx,c);
            c.timing_recovery_mode = 'blind';
            c.timing_recovery_blind_algorithm = 'xcorr_iterative';
            c.timing_recovery_iterations = 1;
            power(r,k,3) = measure(timing_recovery(rx,rxup,tx,phi,c),tx,c);
            c.timing_recovery_iterations = 2;
            power(r,k,4) = measure(timing_recovery(rx,rxup,tx,phi,c),tx,c);
        end
        fprintf('Common-bandwidth comparison: seed %d complete.\n',seeds(r));
    end
    % HIWI.pdf pp.24-26, Eq.(7) and Fig.8: full-TR simulated baseline plus
    % the theoretical untracked timing-spectrum penalty. HIWI uses the
    % continuous-window projection factor; our PSD is evaluated by its
    % equivalent discrete increment kernel, without endpoint calibration.
    hiwiPenalty = (theory.continuous_power-theory.mean_TR)* ...
        cfg.CD_memory^2/((cfg.CD_memory+1)^2-1);
    hiwiPower = mean(reference(:,2)) + hiwiPenalty;
    result = struct('cfg',cfg,'cutoffs',cutoffs,'seeds',seeds,'power',power, ...
        'reference_power',reference,'theory',theory,'hiwi_power',hiwiPower, ...
        'hiwi_penalty',hiwiPenalty,'hiwi_baseline','simulated full TR, including AWGN');
    result.snr_db = reshape(-10*log10(mean(power,1)),numel(cutoffs),4);
    result.reference_snr_db = -10*log10(mean(reference,1));
end

function power = measure(output,tx,cfg)
    power = mean(estimate_moving_error_power(output,tx,cfg));
end
