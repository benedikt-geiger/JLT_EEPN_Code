%EXPORT_SLIDING_WINDOW_FOR_PAPER EEPN distortion power as a sliding least-squares fit to the LO phase
%(fig:TGN:sliding_window, eq:TGN:distortion_power_delay; tikz/sliding_window.tex).
%   One realization of the LO phase on the symbol grid. For every symbol index l, the window of N_CD phase
%   samples around l is fitted by a polynomial of order P; the mean squared residual over the window is the
%   EEPN distortion power sigma2_EEPN,l (CPR: P = 0, constant fit; TR: P = 1, linear fit). Normalization: time by
%   tau_CD = N_CD T_sym, phase by sqrt(sigma_ph^2 N_CD), power by the mean EEPN distortion power of LO-PC.
%   The distortion power covers 0 <= t <= t_end, so the LO phase covers -tau_CD/2 <= t <= t_end + tau_CD/2.
%   Highlighted are three windows at characteristic points, each with both fits: smallest EEPN distortion power
%   of CPR (flat phase), largest difference between CPR and TR (linear phase), largest EEPN distortion power of
%   TR (curved phase).
%   Export: phase.csv (t,phi), power.csv (t,CPR,TR), fits.csv (window,t,phi,CPR,TR), residual.csv (window,P,t,phi;
%   closed outline between LO phase and fit of order P), marks.csv (window,t,CPR,TR,CPR_left,CPR_right,TR_left,
%   TR_right: EEPN distortion powers at the window centre and compensated phases at the window edges).

clear; close all;
addpath('..');

save_results = false;   % set to true only to overwrite the exported data, then back to false

%% Parameters
out_dir = eepn.io.export_folder('sliding_window');

N_CD = 201;                 % phase samples per window (odd); schematic, normalized curves hardly depend on it
M = (N_CD - 1)/2;
t_end = 10;                 % length of the distortion power trace in units of tau_CD
seed = 4;
export_step = 2;            % export every second sample of the long traces

%% LO phase (normalized increments N(0, 1/N_CD), i.e. phi/sqrt(sigma_ph^2 N_CD))
rng(seed);
num_samples = t_end*N_CD + 2*M + 1;
phi = cumsum(randn(num_samples, 1)/sqrt(N_CD));
phi = phi - mean(phi);
t = ((1:num_samples).' - 0.5)/N_CD - 0.5;       % first window centred at t = 0; each window spans t -/+ 1/2

%% Sliding least-squares fit of order P = 0 (CPR) and P = 1 (TR)
centres = (M+1:num_samples-M);
window_phases = phi(centres + (-M:M).');                 % N_CD x number of windows
basis = eepn.theory.orthonormal_polynomial_basis(N_CD, 1);
mean_distortion_power_LO = (N_CD^2 - 1)/(4*N_CD^2);      % E{sigma2_EEPN,l}_LO/(sigma_ph^2 N_CD)
power = zeros(numel(centres), 2);
fitted_phases = cell(1, 2);
for P = 0:1
    residual = eepn.theory.residual_phase(window_phases, [], P, basis);
    power(:, P+1) = mean(residual.^2, 1).'/mean_distortion_power_LO;
    fitted_phases{P+1} = window_phases - residual;
end
t_centres = t(centres);

%% Characteristic windows: flat, linear and curved LO phase; fully visible, at least min_distance apart
min_distance = 2;           % in units of tau_CD, leaves room for the labels above the windows
criteria = [-power(:, 1), power(:, 1) - power(:, 2), power(:, 2)];   % flat, linear, curved
visible = t_centres >= 0.5 & t_centres <= t_end - 0.5;
highlighted = zeros(1, 3);
for n = 1:3
    allowed = visible;
    for chosen = highlighted(1:n-1)
        allowed = allowed & abs(t_centres - t_centres(chosen)) >= min_distance;
    end
    criterion = criteria(:, n);
    criterion(~allowed) = -inf;
    [~, highlighted(n)] = max(criterion);
end
highlighted = sort(highlighted);

fits = zeros(0, 5);
residual = zeros(0, 4);
marks = zeros(3, 8);
for n = 1:3
    window_index = highlighted(n);
    window_t = t(centres(window_index) + (-M:M).');
    window_phase = window_phases(:, window_index);
    fit = [fitted_phases{1}(:, window_index), fitted_phases{2}(:, window_index)];
    window_column = (n-1)*ones(N_CD, 1);
    fits = [fits; window_column, window_t, window_phase, fit]; %#ok<AGROW>
    for P = 0:1
        residual = [residual; (n-1)*ones(2*N_CD, 1), P*ones(2*N_CD, 1), [window_t, window_phase; flipud([window_t, fit(:, P+1)])]]; %#ok<AGROW>
    end
    marks(n, :) = [n-1, t_centres(window_index), power(window_index, :), fit(1, 1), fit(end, 1), fit(1, 2), fit(end, 2)];
end
fprintf('Highlighted windows (t/tau_CD, normalized EEPN distortion power CPR, TR):\n'); disp(marks(:, 2:4));

%% Quick look
figure;
subplot(2, 1, 1); plot(t, phi, 'k'); hold on;
plot(fits(:, 2), fits(:, 4:5), '.'); xlim([0 t_end]);
subplot(2, 1, 2); plot(t_centres, power); hold on; plot(marks(:, 2), marks(:, 3:4), 'o');
xlim([0 t_end]); legend('CPR', 'TR');

%% Export
if save_results
    if ~isfolder(out_dir), mkdir(out_dir); end
    eepn.io.write_csv(fullfile(out_dir, 'phase.csv'), 't,phi', [t(1:export_step:end), phi(1:export_step:end)]);
    eepn.io.write_csv(fullfile(out_dir, 'power.csv'), 't,CPR,TR', [t_centres(1:export_step:end), power(1:export_step:end, :)]);
    eepn.io.write_csv(fullfile(out_dir, 'fits.csv'), 'window,t,phi,CPR,TR', fits);
    eepn.io.write_csv(fullfile(out_dir, 'residual.csv'), 'window,P,t,phi', residual);
    eepn.io.write_csv(fullfile(out_dir, 'marks.csv'), 'window,t,CPR,TR,CPR_left,CPR_right,TR_left,TR_right', marks);
    parameters = struct('N_CD', N_CD, 't_end', t_end, 'seed', seed, 'export_step', export_step, 'min_distance', min_distance, ...
        'normalization', 't/tau_CD, phi/sqrt(sigma_ph^2 N_CD), sigma2_EEPN,l/E{sigma2_EEPN,l}_LO');
    eepn.io.write_run_info(out_dir, mfilename('fullpath'), parameters, struct(), ...
        {'phase.csv', 'power.csv', 'fits.csv', 'residual.csv', 'marks.csv'});
end
