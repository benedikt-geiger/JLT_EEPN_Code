%EXPORT_PHASE_EXAMPLES_FOR_PAPER Characteristic FDPE examples with estimate and polynomial approximation
%(fig:phase_examples, Sec. IV-A; tikz/phase_examples.tex).
%
%   Terrestrial, 16-QAM, no AWGN. For three symbol indices t_1, t_2, t_3 the figure shows
%     green    LO phase walk-off phi_{l+k} - phi_l over the CD-induced memory (time axis; the FDPE after LO-PC, since
%              theta^FDPE_l(f) = phi_{l - tau_CD f/R_sym} - phi_l, eq. FDPE; left end = f = +R_sym/2),
%     magenta  FDPE estimated from the received and transmitted symbols on 2Q+1 frequencies (data-aided system
%              identification, eepn.rx.fdpe_phase_estimate, N_est symbols around l, derotated by the genie LO phase),
%     orange   least-squares fit of the estimate by the orthonormal polynomials psi_0..psi_P, with the estimated
%              components b_{l,0}..b_{l,P} (hat = estimate).
%   Each panel is one symbol index (instant) of one chain realization (seed, number of symbols). The instants were
%   found by a search of the genie components b_{l,p}, p = 0..10, over all symbol indices of the chain among the 30 %
%   with the largest total power: i) timing offset, P = 1: share of order 1 = 98 %; ii) dispersive with phase offset,
%   P = 2: share of orders 0 and 2 = 98 % (60 % / 38 %, at least 38 % in order 2); iii) superposition of orders 0..5,
%   P = 5 (share of orders 3..5 large, small estimation error). A Brownian phase does not reach higher shares.
%
%   Export: green.csv (panel,x,phase), estimate.csv (panel,x,phase), fit.csv (panel,x,phase),
%   coefficients.csv (panel,p,b), run_info_<script>.json. x = -2f/R_sym = k/M in [-1, 1] (time axis and reversed
%   frequency axis of the figure).

clear; close all;
addpath('..'); addpath('../configs');

save_results = false;   % set to true only to overwrite the exported data, then back to false

%% Parameters
seeds = [21 21 7];                    % chain realization of panel i), ii), iii)
num_symbols = [2^22 2^22 2^18];       % symbols of that chain
instants = [966728 4018333 90522];    % symbol index l (t_1, t_2, t_3) in that chain
panel_orders = [1 2 5];               % order P of the polynomial approximation in panel i), ii), iii)
N_est = 512;                          % estimation window in symbols
Q = 15;                               % one-sided correlation lags, 2Q+1 estimated frequencies
export_step = 4;                      % export every fourth sample of the LO phase walk-off
out_dir = eepn.io.export_folder('phase_examples');

cfg = system_config('Terrestrial');
cfg = paper_receiver_config(cfg);
cfg = realization_receiver_config(cfg);
cfg.mod_order = 16;
cfg.num_transmission_symbols = num_symbols(1);
cfg = init_parameter(cfg);
N_CD = cfg.CD_memory + 1;
M = (N_CD - 1)/2;
u_estimate = (-Q:Q).'/(2*Q+1);
u_fit = linspace(-1/2, 1/2, 401).';

%% Simulation
walk_off = zeros(N_CD, 3);
estimated_phase = zeros(2*Q+1, 3);
fit_phase = zeros(numel(u_fit), 3);
coefficients = cell(1, 3);
for panel = 1:3
    if panel == 1 || seeds(panel) ~= seeds(panel-1) || num_symbols(panel) ~= num_symbols(panel-1)
        cfg.num_transmission_symbols = num_symbols(panel);
        cfg = init_parameter(cfg);
        rng(seeds(panel));
        [Rx_symbols, Tx_symbols, Rx_phi] = generate_received_symbols(cfg);
        phi = Rx_phi(1:cfg.oversampling_factor:end);
        derotated_symbols = Rx_symbols.*exp(-1j*phi);   % LO-PC with the genie LO phase
    end
    l = instants(panel);
    walk_off(:, panel) = phi(l + (-M:M).') - phi(l);
    estimated_phase(:, panel) = eepn.rx.fdpe_phase_estimate(derotated_symbols, Tx_symbols, l - N_est/2, N_est, Q);
    P = panel_orders(panel);
    basis_estimate = sqrt(N_CD)*eepn.theory.orthonormal_polynomial_basis(N_CD, P, 2*u_estimate);
    basis_fit = sqrt(N_CD)*eepn.theory.orthonormal_polynomial_basis(N_CD, P, 2*u_fit);
    coefficients{panel} = basis_estimate\estimated_phase(:, panel);
    fit_phase(:, panel) = basis_fit*coefficients{panel};
end

%% Quick look
tau_CD_ns = 1e9*N_CD/cfg.symbol_rate;
figure;
for panel = 1:3
    subplot(1, 3, panel); hold on;
    plot((-M:M)/M*tau_CD_ns/2, walk_off(:, panel), 'Color', [0 0.6 0.5]);
    plot(-2*u_estimate*tau_CD_ns/2, estimated_phase(:, panel), 'Color', [0.63 0 0.5]);
    plot(-2*u_fit*tau_CD_ns/2, fit_phase(:, panel), 'Color', [0.9 0.6 0]);
    xlabel('Time t - t_i (ns)'); ylabel('Phase deviation (rad)'); grid on;
    title(sprintf('P = %d, l = %d', panel_orders(panel), instants(panel)));
end

%% Export
if save_results
    if ~isfolder(out_dir), mkdir(out_dir); end
    green = [];
    estimate = [];
    fit = [];
    coefficient_table = [];
    for panel = 1:3
        walk_off_panel = walk_off(1:export_step:end, panel);
        green = [green; panel*ones(size(walk_off_panel)), (-M:export_step:M).'/M, walk_off_panel]; %#ok<AGROW>
        estimate = [estimate; panel*ones(2*Q+1, 1), -2*u_estimate, estimated_phase(:, panel)]; %#ok<AGROW>
        fit = [fit; panel*ones(numel(u_fit), 1), -2*u_fit, fit_phase(:, panel)]; %#ok<AGROW>
        coefficient_table = [coefficient_table; panel*ones(numel(coefficients{panel}), 1), ...
            (0:panel_orders(panel)).', coefficients{panel}]; %#ok<AGROW>
    end
    eepn.io.write_csv(fullfile(out_dir, 'green.csv'), 'panel,x,phase', green);
    eepn.io.write_csv(fullfile(out_dir, 'estimate.csv'), 'panel,x,phase', estimate);
    eepn.io.write_csv(fullfile(out_dir, 'fit.csv'), 'panel,x,phase', fit);
    eepn.io.write_csv(fullfile(out_dir, 'coefficients.csv'), 'panel,p,b', coefficient_table);
    parameters = struct('seeds', seeds, 'num_symbols', num_symbols, 'instants', instants, ...
        'panel_orders', panel_orders, 'N_est', N_est, 'Q', Q, ...
        'tau_CD_ns', tau_CD_ns, 'R_sym_GHz', cfg.symbol_rate/1e9, ...
        'normalization', 'x = -2f/R_sym = k/M; phase in rad; estimated components b_{l,p} in the basis psi_p(u), u = f/R_sym');
    eepn.io.write_run_info(out_dir, mfilename('fullpath'), parameters, cfg, ...
        {'green.csv', 'estimate.csv', 'fit.csv', 'coefficients.csv'});
end
