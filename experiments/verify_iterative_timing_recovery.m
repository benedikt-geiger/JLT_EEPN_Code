function report = verify_iterative_timing_recovery(studyFolder)
%VERIFY_ITERATIVE_TIMING_RECOVERY Compare the public API with saved study seeds.
% report = verify_iterative_timing_recovery('/absolute/path/timing_gap_study')
% The study folder is read-only. Results are returned, not written into it.
    root = fileparts(fileparts(mfilename('fullpath')));
    previousPath = path;
    previousFolder = pwd;
    previousRng = rng;
    cleanup = onCleanup(@() restore(previousPath, previousFolder, previousRng));
    addpath(root, fullfile(root, 'configs'));
    cd(root);
    saved = load(fullfile(studyFolder, 'results', 'iterative_blind.mat'), 'out');
    golden = saved.out.metrics;
    selected = strcmp(golden.Method, 'Iterative blind') & golden.Block == 450 & ...
        golden.Lags == 15 & golden.Iteration == 2;
    golden = golden(selected, :);
    cfg = saved.out.cfg;
    receiver = timing_recovery_preset(cfg, 'terrestrial_iterative');
    power = zeros(height(golden), 1);
    mse = power;
    for k = 1:height(golden)
        rng(golden.Seed(k));
        [rx, tx, phi, rxup] = generate_received_symbols(cfg);
        output = timing_recovery(rx, rxup, tx, phi, receiver);
        power(k) = mean(estimate_moving_error_power(output, tx, cfg));
        valid = cfg.discard_symbols_analysis+1:numel(rx)-cfg.discard_symbols_analysis-1;
        mse(k) = mean(abs(output(valid)-tx(valid)).^2);
        fprintf('Seed %d: integrated %.15g, study %.15g\n', golden.Seed(k), power(k), golden.Power(k));
    end
    report = table(golden.Seed, golden.Power, power, power-golden.Power, mse-golden.MSE, ...
        'VariableNames', {'Seed','StudyPower','IntegratedPower','PowerDifference','MSEDifference'});
    assert(max(abs(report.PowerDifference)) < 1e-12, 'Study power was not reproduced.');
    assert(max(abs(report.MSEDifference)) < 1e-12, 'Study MSE was not reproduced.');
    disp(report);
end

function restore(previousPath, previousFolder, previousRng)
    path(previousPath);
    cd(previousFolder);
    rng(previousRng);
end
