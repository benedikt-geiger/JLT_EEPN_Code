clear all;
% close all;

loops_sigma_model_LO_phase_cancellation = [];
loops_sigma_model_CPR = [];
loops_sigma_model_timing_recovery = [];
loops_sigma_model_full_compensation = [];
loops_sigma_simulation_LO_phase_cancellation = [];
loops_sigma_simulation_CPR = [];
loops_sigma_simulation_timing_recovery = [];
loops_sigma_simulation_full_compensation = [];

cfg.symbol_rate = 130e9;                    % Symbol Rate in Baud
cfg.linewidth = 115e3;                      % Linewidth of the local oscillator (LO) in Hertz
cfg.fiber_length = 6600;                    % Fiber length in km

cfg.mod_order = 16;                         % Modulation format
cfg.oversampling_factor = 2;                % Oversampling factor

cfg.RRC_roll_off = 0.01;                    % RRC Roll-off factor (Pulse shaping & matched filter)
cfg.RRC_span = 200;                         % RRC span (Pulse shaping & matched filter)

cfg.snr = 1300;                               % Signal-to-noise ratio in dB

cfg.num_transmission_symbols = 1e6; % 5e6; % 1e5, 5e6         % Number of modulation symbols to transmit

cfg.D_cd = 23e-12/(1e-9);               % Chromatic Dispersiopn Parameter in s/(km*m)

cfg.CPR_window_length = 500;                 % Window length of the carrier phase recovery (CPR): here ideal data-remodulation in symbols

cfg.block_length_SNR_evaluation = 1000;      % Number of symbols which are used to estimate the SNR after the transmission


% Init parameter
cfg = init_parameter(cfg);
cfg.discard_symbols_analysis = 2*cfg.CD_memory;   % Number of symobls which are discarded in the analysis at the start and end of a sequence

% Init systems
% Create the pulse shaping filter
rrcFilter = rcosdesign(cfg.RRC_roll_off, cfg.RRC_span, cfg.oversampling_factor).';
% Initialze CD filter
H_cd = exp(1j*pi*cfg.lambda^2/cfg.c_0*cfg.D_cd*cfg.fiber_length*cfg.f.^2).';     % Frequency response of the fiber

%% Full System Simulation
% Generate transmit symbols
Tx_symbols = qammod(randi(cfg.mod_order,cfg.num_transmission_symbols,1)-1, cfg.mod_order,"UnitAveragePower",true);
% Upsample the transmit symbols by a factor of n
Tx_symbols_up = upsample(Tx_symbols, cfg.oversampling_factor);
% Apply the pulse shaping filter
Tx_signal = conv(Tx_symbols_up, rrcFilter,'same');
% Apply CD filter (model dispersive fiber)
dispersed_signal = ifft(fftshift(H_cd.*fftshift(fft(Tx_signal))));
% Add noise
noise = sqrt(cfg.system_noise_power/2)*randn(size(Tx_signal))+1j*sqrt(cfg.system_noise_power/2)*randn(size(Tx_signal));
Rx_signal = dispersed_signal + noise;

for loops = 1:1
disp(['Number: ',num2str(loops)]);
rng(loops);
% Sample increments
Rx_delta_phi = sqrt(cfg.sigma2_LO)*randn(cfg.num_transmission_symbols*cfg.oversampling_factor,1);
% Calculate LO phase realization
Rx_phi = cumsum(Rx_delta_phi)+2*pi*rand(1);
% Apply LO noise (due to finite linewidth of the LO)
Rx_signal_with_phase_noise = Rx_signal.*exp(1j*Rx_phi);
% CD compensation
Rx_signal_cdc = ifft(fftshift(fftshift(fft(Rx_signal_with_phase_noise)).*conj(H_cd)));
% Apply matched filter
Rx_symbols_up = conv(Rx_signal_cdc, rrcFilter,'same');
% Downsample
Rx_symbols = Rx_symbols_up(1:cfg.oversampling_factor:end);

% Estimate the phase offset using ideal data remodulation
phase_est = angle(movmean(conj(Tx_symbols).*Rx_symbols, cfg.CPR_window_length));

% Correct the estimated phase error using the CPR
Rx_symbols_CPR = Rx_symbols.*exp(-1j*phase_est);

% Correct the phase using LO phase cancellation
Rx_signal_LO_phase_cancellation = Rx_symbols_up.*exp(-1j*Rx_phi);
Rx_symbols_LO_phase_cancellation = Rx_signal_LO_phase_cancellation(1:cfg.oversampling_factor:end);

%% Evaluate the simulation performance
% CPR
sigma_simulation_CPR = estimate_moving_error_power(Rx_symbols_CPR, Tx_symbols, cfg);

% LO phase cancellation
sigma_simulation_LO_phase_cancellation = estimate_moving_error_power(Rx_symbols_LO_phase_cancellation, Tx_symbols, cfg);

% Timing recovery + CPR
[EEPN_power_timing_recovery, timing_phase_fit] = calculate_EEPN_distortion_power_timing_recovery(Rx_phi, cfg);


y = timing_phase_fit.phase_symbols;
y_hat = timing_phase_fit.phase_estimate;
half = timing_phase_fit.half_window;

onesided_symbol_length_filter = 15;
a1_corrected = timing_phase_fit.slope*half/onesided_symbol_length_filter;

timing_only = true;
AKF_length_1sps = 3;
estimate_timinge_from_data = false;

overlap = round(0.95*cfg.block_length_SNR_evaluation);          % <<<< CHANGE overlap ratio here
hop     = cfg.block_length_SNR_evaluation - overlap;          % <<<< NEW
starts  = 1:hop:(length(Rx_symbols_CPR) - cfg.block_length_SNR_evaluation + 1);  % <<<< NEW
guard   = floor(overlap/2);                                    % <<<< NEW  (for 50%: L/4)
iterations = numel(starts);                               % <<<< REPLACE your iterations line



Rx_symbols_perfect_CPR = Rx_symbols.*exp(-1j*y_hat);

% iterations = floor(length(Rx_symbols_CPR)*sps_comp/cfg.block_length_SNR_evaluation);
Rx_symbols_timing_recovery = zeros(size(Tx_symbols));
Rx_symbols_fully_equalised = zeros(size(Tx_symbols));
Tx_filtered_twice = conv(Tx_signal, rrcFilter,'same');
sigma_model_full_compensation = zeros(iterations-50,1);

for iter = 1:iterations-50
    start_idx = starts(iter);                                  % <<<< NEW
    end_idx   = start_idx + cfg.block_length_SNR_evaluation - 1;   % <<<< NEW
    center_idx = (start_idx+end_idx+1)/2;

    write_start = start_idx + guard;                               % <<<< NEW
    write_end   = write_start + hop - 1;                           % <<<< NEW
    if timing_only == true
        if estimate_timinge_from_data == true
            [r, lags] = xcorr(Rx_symbols_CPR(start_idx:end_idx), Tx_symbols(start_idx:end_idx),AKF_length_1sps); 
            [r, lags] = xcorr(Rx_symbols_LO_phase_cancellation(start_idx:end_idx), Tx_symbols(start_idx:end_idx),AKF_length_1sps); 
            angle_func = fftshift(angle(fft(ifftshift(r))));

            x_data = (-AKF_length_1sps : AKF_length_1sps)';
            p1_data = polyfit(x_data, angle_func, 1);   % [a1 a0]
            angle_fit_1st_data = polyval(p1_data, x_data);
            CD_filter = fftshift(ifft(ifftshift(exp(-1j*angle_fit_1st_data))));
            % Rx_symbols_equalised(start_idx:end_idx) = conv(Rx_symbols_CPR(start_idx:end_idx), CD_filter,"same");

            tmp = conv(Rx_symbols_CPR(start_idx:end_idx), CD_filter, "same");   % <<<< NEW (or reuse y_filtered)
            tmp = conv(Rx_symbols_LO_phase_cancellation(start_idx:end_idx), CD_filter, "same");   % <<<< NEW (or reuse y_filtered)
            Rx_symbols_timing_recovery(write_start:write_end) = tmp((guard+1):(guard+hop));   % <<<< CHANGED
        else
            % Only timing compensation (and CPR)
            angle_fit_1st_phase = 1*flip([-onesided_symbol_length_filter:onesided_symbol_length_filter]*a1_corrected(center_idx));
            CD_filter = fftshift(ifft(ifftshift(exp(-1j*angle_fit_1st_phase))));
            tmp = conv(Rx_symbols_perfect_CPR(start_idx:end_idx), CD_filter, "same");   % <<<< NEW (or reuse y_filtered)
            Rx_symbols_timing_recovery(write_start:write_end) = tmp((guard+1):(guard+hop));   % <<<< CHANGED

            % Full copensation (higher-order phase errors)
            phase_time_domain = y(timing_phase_fit.window_start(center_idx):timing_phase_fit.window_end(center_idx))-y_hat(center_idx);
            try
                % center_idx
                p = polyfit([-half:half], phase_time_domain, onesided_symbol_length_filter);
                phase_approximation = flip(polyval(p, half/onesided_symbol_length_filter*[-onesided_symbol_length_filter:onesided_symbol_length_filter]));
                CD_filter = fftshift(ifft(ifftshift(exp(-1j*phase_approximation))));
                tmp = conv(Rx_symbols_perfect_CPR(start_idx:end_idx), CD_filter, "same");   % <<<< NEW (or reuse y_filtered)
                Rx_symbols_fully_equalised(write_start:write_end) = tmp((guard+1):(guard+hop));   % <<<< CHANGED
                phase_approximation_time = polyval(p, [-half:half]);
                sigma_model_full_compensation(iter) = 1/length(phase_time_domain)*sum((phase_time_domain-phase_approximation_time.').^2);
            catch
                continue
            end


        end

    else
        CD_filter = fftshift(ifft(ifftshift(exp(-1j*angle_func))));
        Rx_symbols_equalised(start_idx:end_idx) = conv(Rx_symbols_CPR(start_idx:end_idx), CD_filter,"same");
    end
end

sigma_simulation_full_compensation = estimate_moving_error_power(Rx_symbols_fully_equalised, Tx_symbols, cfg);

sigma_model_full_compensation(1:200) = [];
sigma_model_full_compensation(end-200:end) = [];

sigma_simulation_timing_recovery = estimate_moving_error_power(Rx_symbols_timing_recovery, Tx_symbols, cfg);

% AWGN only
sigma_model_noise_only = movvar(noise(1:cfg.oversampling_factor:end), cfg.block_length_SNR_evaluation);
sigma_model_noise_only(1:cfg.discard_symbols_analysis) = [];
sigma_model_noise_only(end-cfg.discard_symbols_analysis:end) = [];

sigma_model_CPR = cfg.system_noise_power + movvar(Rx_phi(1:cfg.oversampling_factor:end), cfg.CD_memory+1);
sigma_model_CPR(1:cfg.discard_symbols_analysis) = [];
sigma_model_CPR(end-cfg.discard_symbols_analysis:end) = [];

% EEPN power after LO phase compensation, plus background noise.
sigma_model_LO_phase_cancellation = cfg.system_noise_power + ...
    calculate_EEPN_distortion_power_LO_phase_compensation(Rx_phi, cfg);
sigma_model_LO_phase_cancellation(1:cfg.discard_symbols_analysis) = [];
sigma_model_LO_phase_cancellation(end-cfg.discard_symbols_analysis:end) = [];

sigma_model_timing_recovery = cfg.system_noise_power + EEPN_power_timing_recovery;
sigma_model_timing_recovery(1:cfg.discard_symbols_analysis) = [];
sigma_model_timing_recovery(end-cfg.discard_symbols_analysis:end) = [];

loops_sigma_model_LO_phase_cancellation = [loops_sigma_model_LO_phase_cancellation,sigma_model_LO_phase_cancellation];
loops_sigma_model_CPR = [loops_sigma_model_CPR,sigma_model_CPR];
loops_sigma_model_timing_recovery = [loops_sigma_model_timing_recovery,sigma_model_timing_recovery];
loops_sigma_model_full_compensation = [loops_sigma_model_full_compensation,sigma_model_full_compensation];
loops_sigma_simulation_LO_phase_cancellation = [loops_sigma_simulation_LO_phase_cancellation,sigma_simulation_LO_phase_cancellation];
loops_sigma_simulation_CPR = [loops_sigma_simulation_CPR,sigma_simulation_CPR];
loops_sigma_simulation_timing_recovery = [loops_sigma_simulation_timing_recovery,sigma_simulation_timing_recovery];
loops_sigma_simulation_full_compensation = [loops_sigma_simulation_full_compensation,sigma_simulation_full_compensation];

end

sigma_model_LO_phase_cancellation = reshape(loops_sigma_model_LO_phase_cancellation,[],1);
sigma_model_CPR = reshape(loops_sigma_model_CPR,[],1);
sigma_model_timing_recovery = reshape(loops_sigma_model_timing_recovery,[],1);
sigma_model_full_compensation= reshape(loops_sigma_model_full_compensation,[],1);
sigma_simulation_LO_phase_cancellation= reshape(loops_sigma_simulation_LO_phase_cancellation,[],1);
sigma_simulation_CPR = reshape(loops_sigma_simulation_CPR,[],1);
sigma_simulation_timing_recovery = reshape(loops_sigma_simulation_timing_recovery,[],1);
sigma_simulation_full_compensation = reshape(loops_sigma_simulation_full_compensation,[],1);

% Simulation results
[f_sim_CPR, t_sim_CPR] = ecdf(sigma_simulation_CPR(1:length(sigma_simulation_CPR)/2));
ccdf_simulation_CPR = 1 - f_sim_CPR;
[f_sim_LO_PC, t_sim_LO_PC] = ecdf(sigma_simulation_LO_phase_cancellation(1:length(sigma_simulation_LO_phase_cancellation)/2));
ccdf_simulation_LO_PC = 1 - f_sim_LO_PC;
[f_sim_timing_CPR, t_sim_timing_CPR] = ecdf(sigma_simulation_timing_recovery(1:length(sigma_simulation_timing_recovery)/2));
ccdf_simulation_timing = 1 - f_sim_timing_CPR;
[f_sim_full_comp, t_sim_full_comp] = ecdf(sigma_simulation_full_compensation(1:length(sigma_simulation_full_compensation)/2));
ccdf_simulation_full_comp = 1 - f_sim_full_comp;

% Model (Temporal Gaussian Noise)
[f_mod_noise, t_mod_noise] = ecdf(sigma_model_noise_only);
ccdf_mod_noise = 1 - f_mod_noise;
[f_mod_CPR, t_mod_CPR] = ecdf(sigma_model_CPR);
ccdf_mod_CPR = 1 - f_mod_CPR;
[f_mod_LO_PC, t_mod_LO_PC] = ecdf(sigma_model_LO_phase_cancellation);
ccdf_mod_LO_PC = 1 - f_mod_LO_PC;
[f_mod_timing_CPR, t_mod_timing_CPR] = ecdf(sigma_model_timing_recovery);
ccdf_mod_timing_CPR = 1 - f_mod_timing_CPR;
[f_mod_full, t_mod_full] = ecdf(sigma_model_full_compensation);
ccdf_mod_full = 1 - f_mod_full;

figure();
title("Statistical analysis")
semilogy(t_sim_LO_PC, ccdf_simulation_LO_PC,"LineWidth",2); hold on;
semilogy(t_sim_CPR, ccdf_simulation_CPR,"LineWidth",2);
semilogy(t_sim_timing_CPR, ccdf_simulation_timing,"LineWidth",2);
semilogy(t_sim_full_comp, ccdf_simulation_full_comp,"LineWidth",2);
semilogy(t_mod_LO_PC, ccdf_mod_LO_PC,"LineWidth",2);
semilogy(t_mod_CPR, ccdf_mod_CPR,"LineWidth",2);
semilogy(t_mod_timing_CPR, ccdf_mod_timing_CPR,"LineWidth",2);
% semilogy(t_mod_noise, ccdf_mod_noise,"LineWidth",2);
semilogy(t_mod_full, ccdf_mod_full,"LineWidth",2);
legend(["Sim: LO PC","Sim: CPR", "Sim: Timing", "Sim: Full comp.","Model: LO PC", "Model: CPR", "Model: Timing", "Model: Full"]);
xlabel("Noise power"); ylabel("CCDF"); ylim([1e-3 1]); fontsize(15,"points");

figure();
title("Statistical analysis")
semilogy(10*log10(1./t_sim_LO_PC), ccdf_simulation_LO_PC,"LineWidth",2); hold on;
semilogy(10*log10(1./t_sim_CPR), ccdf_simulation_CPR,"LineWidth",2);
semilogy(10*log10(1./t_sim_timing_CPR), ccdf_simulation_timing,"LineWidth",2);
semilogy(10*log10(1./t_sim_full_comp), ccdf_simulation_full_comp,"LineWidth",2);
semilogy(10*log10(1./t_mod_LO_PC), ccdf_mod_LO_PC,"LineWidth",2);
semilogy(10*log10(1./t_mod_CPR), ccdf_mod_CPR,"LineWidth",2);
semilogy(10*log10(1./t_mod_timing_CPR), ccdf_mod_timing_CPR,"LineWidth",2);
semilogy(10*log10(1./t_mod_full), ccdf_mod_full,"LineWidth",2);
legend(["Sim: LO PC","Sim: CPR", "Sim: Timing", "Sim: Full comp.","Model: LO PC", "Model: CPR", "Model: Timing", "Model: Full comp."]);
xlabel("SNR (dB)"); ylabel("CCDF"); ylim([1e-3 1]); fontsize(15,"points");


down_sampling = 10;

figure();
title("SNR over time")
plot(sigma_simulation_LO_phase_cancellation(1:cfg.block_length_SNR_evaluation/down_sampling:end));
hold on;
plot(sigma_simulation_CPR(1:cfg.block_length_SNR_evaluation/down_sampling:end));
plot(sigma_simulation_timing_recovery(1:cfg.block_length_SNR_evaluation/down_sampling:end));
plot(sigma_simulation_full_compensation(1:cfg.block_length_SNR_evaluation/down_sampling:end));
plot(sigma_model_LO_phase_cancellation(1:cfg.block_length_SNR_evaluation/down_sampling:end));
plot(sigma_model_CPR(1:cfg.block_length_SNR_evaluation/down_sampling:end));
plot(sigma_model_timing_recovery(1:cfg.block_length_SNR_evaluation/down_sampling:end));
plot(sigma_model_noise_only(1:cfg.block_length_SNR_evaluation/down_sampling:end));
legend(["Sim: LO PC","Sim: CPR", "Sim: Timing", "Sim: Full comp.","Model: LO PC", "Model: CPR", "Model: Timing", "Model: Noise only"]);

down_sigma_simulation_LO_phase_cancellation = sigma_simulation_LO_phase_cancellation(1:cfg.block_length_SNR_evaluation/down_sampling:end);
down_sigma_simulation_CPR = sigma_simulation_CPR(1:cfg.block_length_SNR_evaluation/down_sampling:end);
down_sigma_simulation_timing_recovery = sigma_simulation_timing_recovery(1:cfg.block_length_SNR_evaluation/down_sampling:end);
down_sigma_simulation_full_compensation = sigma_simulation_full_compensation(1:cfg.block_length_SNR_evaluation/down_sampling:end);
down_sigma_model_LO_phase_cancellation = sigma_model_LO_phase_cancellation(1:cfg.block_length_SNR_evaluation/down_sampling:end);
down_sigma_model_CPR = sigma_model_CPR(1:cfg.block_length_SNR_evaluation/down_sampling:end);
down_sigma_model_timing_recovery = sigma_model_timing_recovery(1:cfg.block_length_SNR_evaluation/down_sampling:end);
down_sigma_model_noise_only = sigma_model_noise_only(1:cfg.block_length_SNR_evaluation/down_sampling:end);


index_array = [0:3e-2:35e-1];
index_array = [0:3e-3:3e-2];
idx_sim_LO_PC = return_indices(t_sim_LO_PC, index_array);
idx_sim_CPR = return_indices(t_sim_CPR, index_array);
idx_sim_timing = return_indices(t_sim_timing_CPR, index_array);
idx_sim_full = return_indices(t_sim_full_comp, index_array);
idx_mod_LO_PC = return_indices(t_mod_LO_PC, index_array);
idx_mod_CPR = return_indices(t_mod_CPR, index_array);
idx_mod_timing = return_indices(t_mod_timing_CPR, index_array);
idx_noise = return_indices(t_mod_noise, index_array);
idx_mod_full = return_indices(t_mod_full, index_array);

return

% For the linear phase error: rng(2), center_idx = 395460;


T = table(x_data/AKF_length_1sps, angle_func, 'VariableNames', {'Frequency','Phase Error'});
writetable(T, 'Results_ECOC_2026_Invited/Phase_Examples/FDPE_Quadratic.txt');
T = table([-half:half].'/half, y(center_idx-half+cfg.discard_symbols_analysis:center_idx+half+cfg.discard_symbols_analysis)-y(center_idx+cfg.discard_symbols_analysis).', 'VariableNames', {'Time','Phase WalkOff'});
writetable(T, 'Results_ECOC_2026_Invited/Phase_Examples/Phase_Quadratic.txt');
T = table([-half:half].'/half, phase_approximation.', 'VariableNames', {'Time','Approximation'});
writetable(T, 'Results_ECOC_2026_Invited/Phase_Examples/Approximation_Quadratic.txt');


T = table([0:2*plot_bin_width_one_sided].', down_sigma_simulation_LO_phase_cancellation(center_plot_bin-plot_bin_width_one_sided:center_plot_bin+plot_bin_width_one_sided), 'VariableNames', {'Idx','EEPN_Power'});
writetable(T, 'Results_ECOC_2026_Invited/Power_over_Time/simulation_LO_PC.txt');
T = table([0:2*plot_bin_width_one_sided].', down_sigma_simulation_CPR(center_plot_bin-plot_bin_width_one_sided:center_plot_bin+plot_bin_width_one_sided), 'VariableNames', {'Idx','EEPN_Power'});
writetable(T, 'Results_ECOC_2026_Invited/Power_over_Time/simulation_CPR.txt');
T = table([0:2*plot_bin_width_one_sided].', down_sigma_simulation_timing_recovery(center_plot_bin-plot_bin_width_one_sided:center_plot_bin+plot_bin_width_one_sided), 'VariableNames', {'Idx','EEPN_Power'});
writetable(T, 'Results_ECOC_2026_Invited/Power_over_Time/simulation_timing.txt');
T = table([0:2*plot_bin_width_one_sided].', down_sigma_simulation_full_compensation(center_plot_bin-plot_bin_width_one_sided:center_plot_bin+plot_bin_width_one_sided), 'VariableNames', {'Idx','EEPN_Power'});
writetable(T, 'Results_ECOC_2026_Invited/Power_over_Time/simulation_full.txt');
T = table([0:2*plot_bin_width_one_sided].', down_sigma_model_LO_phase_cancellation(center_plot_bin-plot_bin_width_one_sided:center_plot_bin+plot_bin_width_one_sided), 'VariableNames', {'Idx','EEPN_Power'});
writetable(T, 'Results_ECOC_2026_Invited/Power_over_Time/model_LO_PC.txt');
T = table([0:2*plot_bin_width_one_sided].', down_sigma_model_CPR(center_plot_bin-plot_bin_width_one_sided:center_plot_bin+plot_bin_width_one_sided), 'VariableNames', {'Idx','EEPN_Power'});
writetable(T, 'Results_ECOC_2026_Invited/Power_over_Time/model_CPR.txt');
T = table([0:2*plot_bin_width_one_sided].', down_sigma_model_timing_recovery(center_plot_bin-plot_bin_width_one_sided:center_plot_bin+plot_bin_width_one_sided), 'VariableNames', {'Idx','EEPN_Power'});
writetable(T, 'Results_ECOC_2026_Invited/Power_over_Time/model_timing.txt');
T = table([0:2*plot_bin_width_one_sided].', down_sigma_model_noise_only(center_plot_bin-plot_bin_width_one_sided:center_plot_bin+plot_bin_width_one_sided), 'VariableNames', {'Idx','EEPN_Power'});
writetable(T, 'Results_ECOC_2026_Invited/Power_over_Time/model_noise.txt');

T = table(t_sim_LO_PC(idx_sim_LO_PC), ccdf_simulation_LO_PC(idx_sim_LO_PC), 'VariableNames', {'EEPN_Power','CCDF'});
writetable(T, 'Results_ECOC_2026_Invited/Distribution/simulation_LO_PC.txt');
T = table(t_sim_CPR(idx_sim_CPR), ccdf_simulation_CPR(idx_sim_CPR), 'VariableNames', {'EEPN_Power','CCDF'});
writetable(T, 'Results_ECOC_2026_Invited/Distribution/simulation_CPR.txt');
T = table(t_sim_timing_CPR(idx_sim_timing), ccdf_simulation_timing(idx_sim_timing), 'VariableNames', {'EEPN_Power','CCDF'});
writetable(T, 'Results_ECOC_2026_Invited/Distribution/simulation_timing.txt');
T = table(t_mod_full(idx_mod_full), ccdf_mod_full(idx_mod_full), 'VariableNames', {'EEPN_Power','CCDF'});
writetable(T, 'Results_ECOC_2026_Invited/Distribution/simulation_full.txt');
T = table(t_mod_LO_PC(idx_mod_LO_PC), ccdf_mod_LO_PC(idx_mod_LO_PC), 'VariableNames', {'EEPN_Power','CCDF'});
writetable(T, 'Results_ECOC_2026_Invited/Distribution/model_LO_PC.txt');
T = table(t_mod_CPR(idx_mod_CPR), ccdf_mod_CPR(idx_mod_CPR), 'VariableNames', {'EEPN_Power','CCDF'});
writetable(T, 'Results_ECOC_2026_Invited/Distribution/model_CPR.txt');
T = table(t_mod_timing_CPR(idx_mod_timing), ccdf_mod_timing_CPR(idx_mod_timing), 'VariableNames', {'EEPN_Power','CCDF'});
writetable(T, 'Results_ECOC_2026_Invited/Distribution/model_timing.txt');
T = table(t_mod_noise(idx_noise), ccdf_mod_noise(idx_noise), 'VariableNames', {'EEPN_Power','CCDF'});
writetable(T, 'Results_ECOC_2026_Invited/Distribution/model_noise.txt');

figure();
title("SNR over time")
plot(sigma_simulation(1:cfg.block_length_SNR_evaluation:end));
hold on;


% return

index_array = [0:1e-3:35e-1];
idx_sim_LO_PC = return_indices(t_sim_LO_PC, index_array);
idx_sim_CPR = return_indices(t_sim_CPR, index_array);
idx_sim_timing = return_indices(t_sim_timing_CPR, index_array);
idx_mod_full = return_indices(t_sim_full_comp, index_array);
idx_mod_LO_PC = return_indices(t_mod_LO_PC, index_array);
idx_mod_CPR = return_indices(t_mod_CPR, index_array);
idx_mod_timing = return_indices(t_mod_timing_CPR, index_array);
idx_noise = return_indices(t_mod_noise, index_array);

T = table(t_sim_LO_PC(idx_sim_LO_PC), ccdf_simulation_LO_PC(idx_sim_LO_PC), 'VariableNames', {'EEPN_Power','CCDF'});
writetable(T, 'Results_ECOC_2026_Invited/simulation_LO_PC.txt');
T = table(t_sim_CPR(idx_sim_CPR), ccdf_simulation_CPR(idx_sim_CPR), 'VariableNames', {'EEPN_Power','CCDF'});
writetable(T, 'Results_ECOC_2026_Invited/simulation_CPR.txt');
T = table(t_sim_timing_CPR(idx_sim_timing), ccdf_simulation_timing(idx_sim_timing), 'VariableNames', {'EEPN_Power','CCDF'});
writetable(T, 'Results_ECOC_2026_Invited/simulation_timing.txt');
T = table(t_sim_full_comp(idx_sim_full), ccdf_simulation_full_comp(idx_sim_full), 'VariableNames', {'EEPN_Power','CCDF'});
writetable(T, 'Results_ECOC_2026_Invited/simulation_full.txt');
T = table(t_mod_LO_PC(idx_mod_LO_PC), ccdf_mod_LO_PC(idx_mod_LO_PC), 'VariableNames', {'EEPN_Power','CCDF'});
writetable(T, 'Results_ECOC_2026_Invited/model_LO_PC.txt');
T = table(t_mod_CPR(idx_mod_CPR), ccdf_mod_CPR(idx_mod_CPR), 'VariableNames', {'EEPN_Power','CCDF'});
writetable(T, 'Results_ECOC_2026_Invited/model_CPR.txt');
T = table(t_mod_timing_CPR(idx_mod_timing), ccdf_mod_timing_CPR(idx_mod_timing), 'VariableNames', {'EEPN_Power','CCDF'});
writetable(T, 'Results_ECOC_2026_Invited/model_timing.txt');
T = table(t_mod_noise(idx_noise), ccdf_mod_noise(idx_noise), 'VariableNames', {'EEPN_Power','CCDF'});
writetable(T, 'Results_ECOC_2026_Invited/model_noise.txt');

writetable(T, 'Results_ECOC_2026_Invited/model_full.txt');

% figure();
% semilogy(t_sim_LO_PC, ccdf_simulation_LO_PC,"LineWidth",2); hold on;
% semilogy(t_sim_LO_PC(idx_LO_PC), ccdf_simulation_LO_PC(idx_LO_PC),"LineWidth",2);

