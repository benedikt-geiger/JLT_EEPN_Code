%EXPORT_WEIGHT_POWER_FOR_PAPER Mean power of the ISI weights Theta_l(q) of the EEPN-induced error
%(e_l = j sum_q x_{l-q} Theta_l(q)) for LO-PC, CPR, TR and AF10 (fig:TGN:weight_power, commented out
%in the paper; tikz/weight_power.tex).
%
%   Simulation  Monte Carlo over independent CD windows of the LO phase (model level),
%               eepn.sim.isi_weight_power; normalized by 2 pi Delta_nu tau_CD = sigma_ph^2 N_CD.
%               Theta_l(-q) = conj(Theta_l(q)), so only q >= 0 is exported.
%
%   Export: weight_power_simulation.csv (q,<scheme>...) and run_info_<script>.json.

clear; close all;
addpath('..'); addpath('../configs');

save_results = false;   % set to true only to overwrite the exported data, then back to false

%% Parameters
out_dir = eepn.io.export_folder('weight_power');

schemes = {'LOPC', 'CPR', 'TR', 'AF10'};    % paper Tab. II; AF<P> = compensation of order P
q_max = 30;                                 % exported weight indices q = 0..q_max
num_windows = 2e4;                          % independent CD windows (about 20 s)
batch_size = 1000;
seed = 1;

cfg = system_config('Terrestrial');         % normalized results do not depend on it up to O(q^2/N_CD^2)
cfg.oversampling_factor = 2;
cfg.num_transmission_symbols = 1e3;         % only sizes cfg in init_parameter
cfg = init_parameter(cfg);
N_CD = cfg.CD_memory + 1;
sigma2_ph = 2*pi*cfg.linewidth/cfg.symbol_rate;

%% Simulation
rng(seed);
[weight_power, total_power] = eepn.sim.isi_weight_power(sigma2_ph, N_CD, schemes, q_max, num_windows, batch_size);
fprintf('Mean EEPN distortion power / (2 pi Delta_nu tau_CD) (%s): %s\n', strjoin(schemes, ', '), mat2str(total_power, 4));

%% Quick look (paper figure: tikz/weight_power.tex)
q = (0:q_max).';
figure;
plot(q, weight_power, 'o');
set(gca, 'YScale', 'log'); grid on;
xlabel('q'); ylabel('E\{|\Theta_l(q)|^2\} / (2\pi\Delta\nu\tau_{CD})');
legend(schemes);

%% Export
if save_results
    if ~isfolder(out_dir), mkdir(out_dir); end
    eepn.io.write_csv(fullfile(out_dir, 'weight_power_simulation.csv'), ['q,' strjoin(schemes, ',')], [q, weight_power]);
    parameters = struct('schemes', {schemes}, 'q_max', q_max, 'num_windows', num_windows, 'seed', seed, ...
        'normalization', 'E{|Theta_l(q)|^2}/(2 pi linewidth tau_CD), tau_CD = N_CD T_sym, genie-aided LS fit');
    summary = struct('total_power', total_power);
    eepn.io.write_run_info(out_dir, mfilename('fullpath'), parameters, cfg, {'weight_power_simulation.csv'}, summary);
end
