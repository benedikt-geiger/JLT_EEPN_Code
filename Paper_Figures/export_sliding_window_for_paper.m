%EXPORT_SLIDING_WINDOW_FOR_PAPER EEPN distortion power as a sliding least-squares fit to the LO phase
%(eq:TGN:distortion_power_delay; tikz/sliding_window.tex).
%   One realization of the LO phase on the symbol grid. For every symbol index l, the window of N_CD phase
%   samples around l is fitted by a polynomial of order P; the mean squared residual over the window is the
%   EEPN distortion power sigma2_EEPN,l (CPR: P = 0, TR: P = 1). Normalization: time by tau_CD = N_CD T_sym,
%   phase by sqrt(sigma_ph^2 N_CD), power by the mean EEPN distortion power of LO-PC (sigma_ph^2 cancels).
%   Export: phase.csv (t,phi), power.csv (t,CPR,TR), fit_CPR.csv and fit_TR.csv (t,phi,fit) of the two
%   highlighted windows, marks.csv (P,t,power) of their centres.

clear; close all;
addpath('..');

save_results = false;   % set to true only to overwrite the exported data, then back to false

%% Parameters
out_dir = eepn.io.export_folder('sliding_window');

N_CD = 201;                 % phase samples per window (odd); schematic, normalized curves hardly depend on it
M = (N_CD - 1)/2;
t_end = 7;                  % length of the phase realization in units of tau_CD
seed = 4;
export_step = 2;            % export every second sample

%% LO phase (normalized increments N(0, 1/N_CD), i.e. phi/sqrt(sigma_ph^2 N_CD))
rng(seed);
num_samples = round(t_end*N_CD) + 1;
phi = cumsum(randn(num_samples, 1)/sqrt(N_CD));
phi = phi - mean(phi);
t = ((0:num_samples-1).' + 0.5)/N_CD;

%% Sliding least-squares fit of order P = 0 (CPR) and P = 1 (TR)
centres = (M+1:num_samples-M);
window_phases = phi(centres + (-M:M).');                 % N_CD x number of windows
basis = eepn.theory.orthonormal_polynomial_basis(N_CD, 1);
mean_distortion_power_LO = (N_CD^2 - 1)/(4*N_CD^2);      % E{sigma2_EEPN,l}_LO/(sigma_ph^2 N_CD)
power = zeros(numel(centres), 2);
for P = 0:1
    residual = eepn.theory.residual_phase(window_phases, [], P, basis);
    power(:, P+1) = mean(residual.^2, 1).'/mean_distortion_power_LO;
end
t_centres = t(centres);

%% Highlighted windows: CPR where the phase drifts (CPR large, TR small), TR at the largest TR power
inner = t_centres >= 1 & t_centres <= t_end - 1;
drift_score = power(:, 1)./power(:, 2);
drift_score(~inner | power(:, 1) < median(power(inner, 1))) = 0;
[~, window_CPR] = max(drift_score);
TR_power = power(:, 2);
TR_power(~inner | abs(t_centres - t_centres(window_CPR)) < 2) = 0;
[~, window_TR] = max(TR_power);
highlighted = [window_CPR, window_TR];
fprintf('Highlighted windows at t/tau_CD = %s, normalized EEPN distortion power CPR %s, TR %s\n', ...
    mat2str(t_centres(highlighted).', 3), mat2str(power(highlighted, 1).', 3), mat2str(power(highlighted, 2).', 3));

fits = cell(1, 2);
for P = 0:1
    window_index = highlighted(P+1);
    window_phase = window_phases(:, window_index);
    fit = window_phase - eepn.theory.residual_phase(window_phase, [], P, basis);
    fits{P+1} = [t(centres(window_index) + (-M:M).'), window_phase, fit];
end

%% Quick look
figure;
subplot(2, 1, 1); plot(t, phi, 'k'); hold on;
plot(fits{1}(:, 1), fits{1}(:, 3), 'g', fits{2}(:, 1), fits{2}(:, 3), 'r', 'LineWidth', 2);
subplot(2, 1, 2); plot(t_centres, power); xlim([0 t_end]); legend('CPR', 'TR');

%% Export
if save_results
    if ~isfolder(out_dir), mkdir(out_dir); end
    eepn.io.write_csv(fullfile(out_dir, 'phase.csv'), 't,phi', [t(1:export_step:end), phi(1:export_step:end)]);
    eepn.io.write_csv(fullfile(out_dir, 'power.csv'), 't,CPR,TR', [t_centres(1:export_step:end), power(1:export_step:end, :)]);
    eepn.io.write_csv(fullfile(out_dir, 'fit_CPR.csv'), 't,phi,fit', fits{1});
    eepn.io.write_csv(fullfile(out_dir, 'fit_TR.csv'), 't,phi,fit', fits{2});
    eepn.io.write_csv(fullfile(out_dir, 'marks.csv'), 'P,t,power', ...
        [0, t_centres(window_CPR), power(window_CPR, 1); 1, t_centres(window_TR), power(window_TR, 2)]);
    parameters = struct('N_CD', N_CD, 't_end', t_end, 'seed', seed, 'export_step', export_step, ...
        'normalization', 't/tau_CD, phi/sqrt(sigma_ph^2 N_CD), sigma2_EEPN,l/E{sigma2_EEPN,l}_LO');
    eepn.io.write_run_info(out_dir, mfilename('fullpath'), parameters, struct(), ...
        {'phase.csv', 'power.csv', 'fit_CPR.csv', 'fit_TR.csv', 'marks.csv'});
end
