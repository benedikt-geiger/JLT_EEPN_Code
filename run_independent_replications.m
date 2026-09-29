function rep = run_independent_replications(cfg, M, modes, cfg_builder, sim_fn, model_power_fn, seed_offset)
%RUN_INDEPENDENT_REPLICATIONS Repeat the signal chain and model M times
%with independent seeds, for statistically safe CCDF tail estimates.
%   A single realization's CCDF is built from overlapping sliding-window
%   samples (movvar/movmean), which are autocorrelated and must not be
%   counted as independent samples for uncertainty statements (see
%   Code/README.md). This function instead runs the existing, unmodified
%   pipeline M times with independent rng seeds, so run-to-run spread can
%   be used as a genuine confidence band (see plot_ccdf_with_ci.m).
%
%   rep = RUN_INDEPENDENT_REPLICATIONS(cfg, M, modes, cfg_builder, sim_fn,
%   model_power_fn, seed_offset) runs, for r = 1:M, rng(seed_offset+r):
%     [Rx_symbols, Tx_symbols, Rx_phi, Rx_symbols_up] = generate_received_symbols(cfg);
%     EEPN_power = model_power_fn(Rx_phi, cfg);
%     rep.sigma_model{r} = discard(cfg.system_noise_power + EEPN_power);
%     for m = 1:numel(modes)
%         cfg_m = cfg_builder(cfg, modes{m});
%         rep.sigma_sim{r,m} = sim_fn(Rx_symbols, Tx_symbols, Rx_phi, Rx_symbols_up, cfg_m);
%     end
%   where discard trims cfg.discard_symbols_analysis samples from each end
%   (cfg.discard_symbols_analysis must already be set by the caller, as in
%   the existing compare_*_modes experiments).
%
%   modes is a cell array of mode labels (used for rep.modes and any
%   caller-side legends/diagnostics; this function does not interpret
%   them itself).
%
%   cfg_builder is a function handle cfg_builder(cfg, mode_label) -> cfg_m
%   that returns cfg with whichever field(s) that mode needs set (e.g.
%   @(cfg,mode) setfield(cfg,'CPR_mode',mode) for CPR modes; a mode family
%   needing more than one field, such as timing_recovery's 'data_aided'
%   modes, can use a local function instead of a one-line anonymous one).
%   This keeps the function agnostic to which cfg field(s) select a mode,
%   so it can be reused by other compare_*_modes experiments.
%
%   sim_fn is a function handle sim_fn(Rx_symbols, Tx_symbols, Rx_phi,
%   Rx_symbols_up, cfg_m) -> error-power column vector for one mode (e.g.
%   @(Rx,Tx,phi,Rx_up,c) estimate_moving_error_power(CPR(Rx,Tx,phi,c), Tx, c),
%   ignoring Rx_up when the mode family does not need it). sim_fn is
%   responsible for its own sample trimming convention (matching
%   estimate_moving_error_power's discard behavior).
%
%   model_power_fn is a function handle model_power_fn(Rx_phi, cfg) ->
%   EEPN power column vector (e.g. @calculate_EEPN_distortion_power_CPR or
%   @calculate_EEPN_distortion_power_timing_recovery), matching whichever
%   mode family sim_fn implements.
%
%   seed_offset is optional (default 0); replication r uses rng(seed_offset+r).
%
%   rep is a struct with fields:
%     sigma_model - 1xM cell array, one discard-trimmed model-power vector
%                   per replication
%     sigma_sim   - MxnumModes cell array, one error-power vector per
%                   replication per mode
%     modes       - the modes cell array, echoed back for convenience

    if nargin < 7
        seed_offset = 0;
    end

    numModes = numel(modes);
    rep.sigma_model = cell(1, M);
    rep.sigma_sim = cell(M, numModes);
    rep.modes = modes;

    discard = @(x) x(cfg.discard_symbols_analysis+1:end-cfg.discard_symbols_analysis);

    for r = 1:M
        rng(seed_offset + r);

        [Rx_symbols, Tx_symbols, Rx_phi, Rx_symbols_up] = generate_received_symbols(cfg);

        EEPN_power = model_power_fn(Rx_phi, cfg);
        rep.sigma_model{r} = discard(cfg.system_noise_power + EEPN_power);

        for m = 1:numModes
            cfg_m = cfg_builder(cfg, modes{m});
            try
                rep.sigma_sim{r, m} = sim_fn(Rx_symbols, Tx_symbols, Rx_phi, Rx_symbols_up, cfg_m);
            catch ME
                error('run_independent_replications:SimFnFailed', ...
                    'sim_fn failed for replication %d, mode "%s": %s', ...
                    r, modes{m}, ME.message);
            end
        end
    end
end
