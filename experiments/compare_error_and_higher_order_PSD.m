%COMPARE_ERROR_AND_HIGHER_ORDER_PSD Distinguish error, error power and phase.
%   Run this script from any folder. Outputs are saved in Code/results/error_psd.
%   Optional overrides, set BEFORE running (no workspace clear is performed):
%     error_psd_options = struct('mode','smoke');
%     error_psd_options = struct('mode','full','system_name','Terrestrial', ...
%         'num_symbols',2e6,'repetitions',4,'chain_repetitions',1, ...
%         'physical_higher_order',true,'include_order10',false);
%   Full is the default; smoke uses 2^18 symbols and one realization. A smoke
%   run tests the pipeline but has fewer independent CD windows and coarser
%   spectral resolution. Set chain_repetitions=0 for a phase-model-only run.
%
%   Three different processes are deliberately kept separate:
%     1. Complex symbol error epsilon = y-x (normalized symbol units).
%     2. Unaveraged measured error power v = abs(y-x).^2.
%     3. Instantaneous model distortion power sigma^2_EEPN, obtained by
%        averaging squared residual PHASE over the CD window.
%   The third process is a conditional-power approximation to the second;
%   it is not the measured squared error. No moving average is applied to v.
%
%   Exact discrete theory for process 3: Fourier transform of the covariance
%   returned by calculate_theoretical_akf after subtracting its mean squared.
%   Signed orthogonal polynomial coefficients of orders 1, 2 and 3 have
%   exact increment-filter PSDs. Their squared coefficients instead have
%   covariance twice the square of their coefficient autocovariance.
%   Higher order here means polynomial dependence of phase on frequency,
%   not a higher power in the Taylor expansion of exp(1j*phase).
%
%   A separate synthetic TGN experiment explicitly ASSUMES conditional iid
%   proper complex Gaussian symbols: epsilon=sqrt(sigma^2_EEPN)*g,
%   E(abs(g)^2)=1. Only under this assumption is the error PSD flat and the
%   centered squared-error PSD equal to the model-power PSD plus the white
%   floor E{(sigma^2_EEPN)^2}/R_sym. Physical-chain comparisons are labeled
%   as approximations, not as exact consequences of the TGN model.
%
%   All PSDs are two-sided, per Hz, and centered: sample means are removed
%   before Welch estimation. The omitted DC line has weight mean^2 and is
%   saved separately in the summary. Theory uses the ensemble mean. Finite
%   record demeaning and Welch smoothing affect the very lowest bins/nulls.
%   See Code/Derivations/error_psd_derivations.tex for the derivation.

%% Paths and reproducible controls
experiment_dir = fileparts(mfilename('fullpath'));
code_dir = fileparts(experiment_dir);
addpath(code_dir, fullfile(code_dir, 'configs'));
if ~exist('error_psd_options', 'var')
    error_psd_options = struct();
end
opts = local_options(error_psd_options, code_dir);
rng(opts.seed, 'twister');
if ~isfolder(opts.output_dir), mkdir(opts.output_dir); end

cfg = system_config(opts.system_name);
cfg.mod_order = 16;
cfg.oversampling_factor = 2;
cfg.RRC_roll_off = 0.01;
cfg.RRC_span = 200;
cfg.num_transmission_symbols = opts.num_symbols;
cfg.CPR_mode = 'phase_based';
cfg.timing_recovery_mode = 'phase_based';
cfg.full_compensation_mode = 'phase_based';
cfg.compensation_order = 3;
cfg.compensation_filter_taps = 60;
cfg.compensation_block_length = 1000;
cfg.compensation_block_overlap = 0.95;
cfg = init_parameter(cfg);
cfg.system_noise_power = 0; % Exactly noise-free physical chain.
cfg.discard_symbols_analysis = max([2*cfg.CD_memory, ...
    cfg.compensation_block_length, 2*cfg.RRC_span]);
cfg_phase = cfg;
cfg_phase.oversampling_factor = 1;
phase_sample_count = cfg.CD_memory + 1; % Paper N_CD; cfg.CD_memory is N.
half_window = cfg.CD_memory/2;
increment_variance = 2*pi*cfg.linewidth/cfg.symbol_rate;
interior = (cfg.discard_symbols_analysis+1 : ...
    opts.num_symbols-cfg.discard_symbols_analysis).';
assert(numel(interior) >= 4096, 'Increase num_symbols for this CD memory.');

% Window main lobe must be narrower than the spacing R_sym/N_CD.
% Zero padding is interpolation, not additional resolving power.
segment_length = min(30*phase_sample_count, floor(numel(interior)/4));
segment_length = 2*floor(segment_length/2);
psd_window = kaiser(segment_length, 12);
overlap = floor(segment_length/2);
nfft = 2^nextpow2(segment_length);
[~, frequency_hz] = pwelch(zeros(segment_length,1), psd_window, ...
    overlap, nfft, cfg.symbol_rate, 'centered');
frequency_hz = frequency_hz(:);
% Map actual pwelch bins to freqz(...,'whole'); handles MATLAB's even-NFFT
% convention at +/- Nyquist without assuming a particular centered endpoint.
frequency_bins = mod(round(frequency_hz/cfg.symbol_rate*nfft), nfft)+1;
bin_width_hz = cfg.symbol_rate/nfft;
fprintf('Preset %s: N_CD=%d, %d symbols x %d runs, %d physical-chain runs.\n', ...
    cfg.system_name, phase_sample_count, opts.num_symbols, ...
    opts.repetitions, opts.chain_repetitions);
fprintf('Welch: Kaiser(12), %d samples (%.1f CD windows), RBW %.3g Hz.\n', ...
    segment_length, segment_length/phase_sample_count, ...
    enbw(psd_window)*cfg.symbol_rate/segment_length);
if segment_length < 20*phase_sample_count
    warning('error_psd:ShortRecord', ...
        'Short run: fine null structure is smoothed; use full mode for shapes.');
end

%% Exact model-power covariance and exact orthogonal-mode filters
stage_names = {'LO-PC','CPR (P=0)','TR (P=1)','Residual (P=3)'};
stage_orders = [NaN,0,1,3];
if opts.include_order10
    stage_names{end+1} = 'Residual (P=10)';
    stage_orders(end+1) = 10;
end
stage_count = numel(stage_names);
model_mean_theory = zeros(1,stage_count);
model_variance_theory = zeros(1,stage_count);
model_psd_theory = zeros(nfft,stage_count);
model_covariance = zeros(cfg.CD_memory,stage_count);
fprintf('Evaluating exact finite-window covariances...\n');
for stage_index = 1:stage_count
    stage_cfg = cfg_phase;
    if isnan(stage_orders(stage_index))
        scheme = 'LO_phase_cancellation';
    elseif stage_orders(stage_index) == 0
        scheme = 'CPR';
    else
        scheme = 'full_compensation';
        stage_cfg.compensation_order = stage_orders(stage_index);
    end
    [raw_acf, model_mean_theory(stage_index)] = calculate_theoretical_akf( ...
        (0:cfg.CD_memory-1).', stage_cfg, scheme);
    covariance = raw_acf-model_mean_theory(stage_index)^2;
    model_covariance(:,stage_index) = covariance;
    model_variance_theory(stage_index) = covariance(1);
    model_psd_theory(:,stage_index) = local_covariance_psd(covariance, ...
        nfft, frequency_bins, cfg.symbol_rate);
end

[polynomial_basis, mode_increment_taps] = local_modes(phase_sample_count,3);
mode_psd_theory = zeros(nfft,3);
mode_power_psd_theory = zeros(nfft,3);
mode_variance_theory = zeros(1,3);
for mode_index = 1:3
    taps = mode_increment_taps(:,mode_index);
    response = freqz(taps,1,nfft,'whole');
    mode_psd_theory(:,mode_index) = increment_variance/cfg.symbol_rate ...
        *abs(response(frequency_bins)).^2;
    if mode_index >= 2
        mode_psd_theory(frequency_hz==0,mode_index) = 0; % Exact polynomial orthogonality.
    end
    mode_acf = increment_variance*xcorr(taps);
    mode_acf = mode_acf(numel(taps):end);
    mode_variance_theory(mode_index) = mode_acf(1);
    mode_power_psd_theory(:,mode_index) = local_covariance_psd( ...
        2*mode_acf.^2,nfft,frequency_bins,cfg.symbol_rate);
end
% Phase offset is phi(center)-window mean, the stationary residual used by
% compare_phase_offset_PSD. Its sign does not change its PSD.
phase_weights = -ones(phase_sample_count,1)/phase_sample_count;
phase_weights(half_window+1) = phase_weights(half_window+1)+1;
tail_sums = flipud(cumsum(flipud(phase_weights)));
phase_increment_taps = tail_sums(2:end);
phase_response = freqz(phase_increment_taps,1,nfft,'whole');
phase_psd_theory = increment_variance/cfg.symbol_rate ...
    *abs(phase_response(frequency_bins)).^2;
phase_psd_theory(frequency_hz==0) = 0; % Exact symmetric phase-offset residual DC zero.
offsets = (-half_window:half_window).';
slope_to_mode = sqrt(sum(offsets.^2)/phase_sample_count);
slope_psd_theory = mode_psd_theory(:,1)/slope_to_mode^2;

% Exact identities are checked with small dense matrices only, never at the
% Terrestrial memory. Also independently check FFT-filter sample alignment.
deterministic_checks = local_deterministic_checks();
theory_parseval_error = abs(sum(model_psd_theory,1)*bin_width_hz ...
    -model_variance_theory)./model_variance_theory;
assert(max(theory_parseval_error) < 1e-8, 'Theory PSD Parseval check failed.');

%% Monte Carlo: actual chain, phase model and explicitly iid TGN draws
model_psd_sim = zeros(nfft,stage_count);
tgn_error_psd_sim = zeros(nfft,stage_count);
tgn_power_psd_sim = zeros(nfft,stage_count);
physical_error_psd_sim = zeros(nfft,stage_count);
physical_power_psd_sim = zeros(nfft,stage_count);
mode_psd_sim = zeros(nfft,3);
mode_power_psd_sim = zeros(nfft,3);
phase_psd_sim = zeros(nfft,1);
slope_psd_sim = zeros(nfft,1);
physical_counts = zeros(1,stage_count);
summary_rows = cell(0,9);
for run_index = 1:opts.repetitions
    fprintf('Run %d/%d: ',run_index,opts.repetitions);
    if run_index <= opts.chain_repetitions
        fprintf('physical chain and phase model...\n');
        [rx_symbols, tx_symbols, rx_phase] = generate_received_symbols(cfg);
        phase_symbols = rx_phase(1:cfg.oversampling_factor:end);
    else
        fprintf('phase model...\n');
        phase_symbols = cumsum(sqrt(increment_variance)*randn(opts.num_symbols,1));
    end
    % A constant phase does not affect any residual; subtracting it improves
    % precision of the existing cumulative-moment power implementations.
    phase_symbols = phase_symbols(:)-phase_symbols(1);
    phase_increments = diff(phase_symbols);
    mode_coefficients = zeros(numel(interior),3);
    for mode_index = 1:3
        filtered = fftfilt(flipud(mode_increment_taps(:,mode_index)),phase_increments);
        coefficient = filtered(interior+half_window-1);
        mode_coefficients(:,mode_index) = coefficient;
        [estimate, stats] = local_welch(coefficient,psd_window,overlap,nfft,cfg.symbol_rate);
        mode_psd_sim(:,mode_index) = mode_psd_sim(:,mode_index)+estimate;
        summary_rows(end+1,:) = local_row(run_index,sprintf('Mode p=%d',mode_index), ...
            'signed phase coefficient',stats,0,mode_variance_theory(mode_index)); %#ok<SAGROW>
        [estimate, stats] = local_welch(coefficient.^2,psd_window,overlap,nfft,cfg.symbol_rate);
        mode_power_psd_sim(:,mode_index) = mode_power_psd_sim(:,mode_index)+estimate;
        summary_rows(end+1,:) = local_row(run_index,sprintf('Mode p=%d',mode_index), ...
            'squared phase coefficient',stats,mode_variance_theory(mode_index), ...
            2*mode_variance_theory(mode_index)^2); %#ok<SAGROW>
    end
    phase_residual = phase_symbols-movmean(phase_symbols,phase_sample_count);
    [estimate,~] = local_welch(phase_residual(interior),psd_window,overlap,nfft,cfg.symbol_rate);
    phase_psd_sim = phase_psd_sim+estimate;
    [power_tr, fit_tr] = calculate_EEPN_distortion_power_timing_recovery(phase_symbols,cfg_phase);
    [estimate,~] = local_welch(fit_tr.slope(interior),psd_window,overlap,nfft,cfg.symbol_rate);
    slope_psd_sim = slope_psd_sim+estimate;
    slope_mode_error = max(abs(fit_tr.slope(interior)*slope_to_mode-mode_coefficients(:,1)));
    assert(slope_mode_error < 1e-6*max(1,max(abs(mode_coefficients(:,1)))), ...
        'Mode-1/filter alignment disagrees with the independent linear fit.');
    clear fit_tr filtered coefficient phase_residual

    for stage_index = 1:stage_count
        stage_cfg = cfg_phase;
        if isnan(stage_orders(stage_index))
            power_model = calculate_EEPN_distortion_power_LO_phase_cancellation(phase_symbols,cfg_phase);
        elseif stage_orders(stage_index) == 0
            power_model = calculate_EEPN_distortion_power_CPR(phase_symbols,cfg_phase);
            power_cpr_interior = power_model(interior);
        elseif stage_orders(stage_index) == 1
            power_model = power_tr;
        else
            stage_cfg.compensation_order = stage_orders(stage_index);
            power_model = calculate_EEPN_distortion_power_full_compensation(phase_symbols,stage_cfg);
        end
        power_model = power_model(interior);
        negative_tolerance = 1e-7*model_mean_theory(stage_index);
        assert(min(power_model) >= -negative_tolerance, ...
            'Material negative power: numerical cancellation or model implementation failure.');
        % Only floating-point negatives within the explicitly checked bound.
        power_model = max(power_model,0);
        if stage_orders(stage_index) == 3
            identity_error = max(abs(power_cpr_interior-sum(mode_coefficients.^2,2)-power_model));
            assert(identity_error < 1e-5*model_mean_theory(2), ...
                'Orthogonal-mode energy does not match the independent polynomial fit.');
        end
        [estimate,stats] = local_welch(power_model,psd_window,overlap,nfft,cfg.symbol_rate);
        model_psd_sim(:,stage_index) = model_psd_sim(:,stage_index)+estimate;
        summary_rows(end+1,:) = local_row(run_index,stage_names{stage_index}, ...
            'model power',stats,model_mean_theory(stage_index),model_variance_theory(stage_index)); %#ok<SAGROW>

        % Conditional iid complex Gaussian assumption: this is an additional
        % synthetic model experiment, not the actual received-symbol error.
        tgn_error = sqrt(power_model/2).*(randn(size(power_model))+1j*randn(size(power_model)));
        [estimate,stats] = local_welch(tgn_error,psd_window,overlap,nfft,cfg.symbol_rate);
        tgn_error_psd_sim(:,stage_index) = tgn_error_psd_sim(:,stage_index)+estimate;
        summary_rows(end+1,:) = local_row(run_index,stage_names{stage_index}, ...
            'iid TGN complex error',stats,0,model_mean_theory(stage_index)); %#ok<SAGROW>
        [estimate,stats] = local_welch(abs(tgn_error).^2,psd_window,overlap,nfft,cfg.symbol_rate);
        tgn_power_psd_sim(:,stage_index) = tgn_power_psd_sim(:,stage_index)+estimate;
        summary_rows(end+1,:) = local_row(run_index,stage_names{stage_index}, ...
            'iid TGN raw error power',stats,model_mean_theory(stage_index), ...
            2*model_variance_theory(stage_index)+model_mean_theory(stage_index)^2); %#ok<SAGROW>

        physical_enabled = run_index <= opts.chain_repetitions && ...
            (stage_index <= 3 || opts.physical_higher_order);
        if physical_enabled
            if stage_index == 1
                corrected = LO_phase_cancellation(rx_symbols,rx_phase,cfg);
            elseif stage_index == 2
                corrected = CPR(rx_symbols,tx_symbols,rx_phase,cfg);
            elseif stage_index == 3
                corrected = timing_recovery(rx_symbols,[],tx_symbols,rx_phase,cfg);
            else
                stage_cfg = cfg;
                stage_cfg.compensation_order = stage_orders(stage_index);
                corrected = full_compensation(rx_symbols,tx_symbols,rx_phase,stage_cfg);
            end
            physical_error = corrected(interior)-tx_symbols(interior);
            [estimate,stats] = local_welch(physical_error,psd_window,overlap,nfft,cfg.symbol_rate);
            physical_error_psd_sim(:,stage_index) = physical_error_psd_sim(:,stage_index)+estimate;
            summary_rows(end+1,:) = local_row(run_index,stage_names{stage_index}, ...
                'physical complex error',stats,NaN,NaN); %#ok<SAGROW>
            [estimate,stats] = local_welch(abs(physical_error).^2,psd_window,overlap,nfft,cfg.symbol_rate);
            physical_power_psd_sim(:,stage_index) = physical_power_psd_sim(:,stage_index)+estimate;
            summary_rows(end+1,:) = local_row(run_index,stage_names{stage_index}, ...
                'physical raw error power',stats,NaN,NaN); %#ok<SAGROW>
            physical_counts(stage_index) = physical_counts(stage_index)+1;
            clear corrected physical_error
        end
    end
    clear rx_symbols tx_symbols rx_phase phase_symbols phase_increments
    clear power_model power_tr power_cpr_interior mode_coefficients tgn_error
end
model_psd_sim = model_psd_sim/opts.repetitions;
tgn_error_psd_sim = tgn_error_psd_sim/opts.repetitions;
tgn_power_psd_sim = tgn_power_psd_sim/opts.repetitions;
mode_psd_sim = mode_psd_sim/opts.repetitions;
mode_power_psd_sim = mode_power_psd_sim/opts.repetitions;
phase_psd_sim = phase_psd_sim/opts.repetitions;
slope_psd_sim = slope_psd_sim/opts.repetitions;
for stage_index = 1:stage_count
    if physical_counts(stage_index)>0
        physical_error_psd_sim(:,stage_index) = physical_error_psd_sim(:,stage_index)/physical_counts(stage_index);
        physical_power_psd_sim(:,stage_index) = physical_power_psd_sim(:,stage_index)/physical_counts(stage_index);
    else
        physical_error_psd_sim(:,stage_index) = NaN;
        physical_power_psd_sim(:,stage_index) = NaN;
    end
end
tgn_error_psd_theory = repmat(model_mean_theory/cfg.symbol_rate,nfft,1);
tgn_power_psd_theory = model_psd_theory ...
    +(model_variance_theory+model_mean_theory.^2)/cfg.symbol_rate;
summary = cell2table(summary_rows,'VariableNames', ...
    {'Run','Stage','Process','Mean','Variance','IntegratedPSD', ...
    'ParsevalRelativeError','TheoryMean','TheoryVariance'});
summary.DCLineWeight = abs(summary.Mean).^2;
% Welch weighting need not reproduce the unweighted sample variance exactly.
% Report a deliberately loose stochastic tolerance; do not confuse this with
% the deterministic, near-machine-precision theory Parseval assertion above.
summary.ParsevalWithin20Percent = summary.ParsevalRelativeError < 0.20;
if any(~summary.ParsevalWithin20Percent)
    warning('error_psd:WelchVariance', ...
        'Some Welch integrals differ from record variance by >20%%; inspect summary.csv.');
end

%% Figures: physical units first, unit-area shapes in a separate figure
colors = lines(stage_count);
zoom_hz = min(cfg.symbol_rate/2,6*cfg.symbol_rate/phase_sample_count);
near = abs(frequency_hz)<=zoom_hz;
figure_paths = cell(4,1);
fig = figure('Color','w','Name','Model power PSD','Position',[100 100 1150 700]);
tiledlayout(2,1);
nexttile; hold on;
for stage_index = 1:stage_count
    plot(frequency_hz(near)/1e6,pow2db(model_psd_sim(near,stage_index)), ...
        'Color',colors(stage_index,:),'DisplayName',[stage_names{stage_index},' Welch']);
    plot(frequency_hz(near)/1e6,pow2db(model_psd_theory(near,stage_index)), ...
        '--','Color',colors(stage_index,:),'HandleVisibility','off');
end
xlabel('Temporal frequency (MHz)'); ylabel('PSD of model power (dB/Hz)');
title('Instantaneous model power: solid Welch, dashed exact covariance transform');
grid on; legend('Location','eastoutside');
nexttile; hold on;
for stage_index = 1:stage_count
    plot(frequency_hz(near)/1e6,model_psd_theory(near,stage_index) ...
        /model_variance_theory(stage_index),'Color',colors(stage_index,:), ...
        'DisplayName',stage_names{stage_index});
end
xlabel('Temporal frequency (MHz)'); ylabel('Unit-area shape (1/Hz)');
title('Power PSD shapes differ across compensation orders'); grid on;
legend('Location','eastoutside');
figure_paths{1} = fullfile(opts.output_dir,'model_power_psd.png');
exportgraphics(fig,figure_paths{1},'Resolution',160);

fig = figure('Color','w','Name','Error versus error power','Position',[100 50 1400 760]);
tiledlayout(2,stage_count);
for stage_index = 1:stage_count
    nexttile(stage_index); hold on;
    plot(frequency_hz/cfg.symbol_rate,pow2db(tgn_error_psd_sim(:,stage_index)),'Color',[.5 .65 .85]);
    plot(frequency_hz/cfg.symbol_rate,pow2db(tgn_error_psd_theory(:,stage_index)),'k--','LineWidth',1.2);
    plot(frequency_hz/cfg.symbol_rate,pow2db(physical_error_psd_sim(:,stage_index)),'Color',[.85 .3 .15]);
    title(stage_names{stage_index}); xlabel('Temporal frequency / symbol rate');
    ylabel('Complex-error PSD (dB/Hz)'); grid on;
    if stage_index==1
        legend('iid TGN Welch','iid TGN theory','Physical chain','Location','southoutside');
    end
    nexttile(stage_count+stage_index); hold on;
    plot(frequency_hz(near)/1e6,pow2db(tgn_power_psd_sim(near,stage_index)),'Color',[.5 .65 .85]);
    plot(frequency_hz(near)/1e6,pow2db(tgn_power_psd_theory(near,stage_index)),'k--','LineWidth',1.2);
    plot(frequency_hz(near)/1e6,pow2db(physical_power_psd_sim(near,stage_index)),'Color',[.85 .3 .15]);
    plot(frequency_hz(near)/1e6,pow2db(model_psd_theory(near,stage_index)),':','Color',[.25 .55 .25]);
    xlabel('Temporal frequency (MHz)'); ylabel('Raw error-power PSD (dB/Hz)'); grid on;
    if stage_index==1
        legend('iid TGN Welch','iid TGN theory','Physical chain','Conditional-power model','Location','southoutside');
    end
end
sgtitle('Actual error vs raw squared error: iid TGN predictions are assumptions for the physical chain');
figure_paths{2} = fullfile(opts.output_dir,'error_and_raw_power_psd.png');
exportgraphics(fig,figure_paths{2},'Resolution',160);

fig = figure('Color','w','Name','Signed and squared higher modes','Position',[120 80 1250 760]);
tiledlayout(2,3);
for mode_index = 1:3
    nexttile(mode_index); hold on;
    plot(frequency_hz(near)/1e6,pow2db(mode_psd_sim(near,mode_index)));
    plot(frequency_hz(near)/1e6,pow2db(mode_psd_theory(near,mode_index)),'k--');
    title(sprintf('Signed orthogonal phase mode p=%d',mode_index));
    xlabel('Temporal frequency (MHz)'); ylabel('Phase PSD (dB rad^2/Hz)'); grid on;
    if mode_index==1, legend('Welch','Exact increment-filter theory','Location','southoutside'); end
    nexttile(3+mode_index); hold on;
    plot(frequency_hz(near)/1e6,pow2db(mode_power_psd_sim(near,mode_index)));
    plot(frequency_hz(near)/1e6,pow2db(mode_power_psd_theory(near,mode_index)),'k--');
    title(sprintf('Squared coefficient p=%d (energy contribution)',mode_index));
    xlabel('Temporal frequency (MHz)'); ylabel('Power PSD (dB rad^4/Hz)'); grid on;
end
sgtitle('Higher-order phase coefficients and their powers have different spectra');
figure_paths{3} = fullfile(opts.output_dir,'higher_order_modes_psd.png');
exportgraphics(fig,figure_paths{3},'Resolution',160);

fig = figure('Color','w','Name','Compare spectral shapes','Position',[140 100 1150 650]);
tiledlayout(2,1); nexttile; hold on;
shape_curves = [phase_psd_theory,slope_psd_theory,mode_psd_theory(:,2:3),model_psd_theory(:,1)];
shape_labels = {'Phase-offset residual','Timing slope','Signed mode p=2','Signed mode p=3','LO-PC model power'};
for curve_index = 1:size(shape_curves,2)
    plot(frequency_hz(near)/1e6,shape_curves(near,curve_index) ...
        /(sum(shape_curves(:,curve_index))*bin_width_hz),'LineWidth',1.2,'DisplayName',shape_labels{curve_index});
end
xlabel('Temporal frequency (MHz)'); ylabel('Unit-area shape (1/Hz)');
title('Exact normalized spectra: a common CD scale does not imply a common shape');
grid on; legend('Location','eastoutside');
nexttile; hold on;
plot(frequency_hz(near)/1e6,pow2db(phase_psd_sim(near)),'DisplayName','Phase-offset residual Welch');
plot(frequency_hz(near)/1e6,pow2db(phase_psd_theory(near)),'k--','DisplayName','Phase-offset exact');
plot(frequency_hz(near)/1e6,pow2db(slope_psd_sim(near)*slope_to_mode^2),'DisplayName','Timing slope, energy normalized');
plot(frequency_hz(near)/1e6,pow2db(mode_psd_theory(near,1)),':k','DisplayName','Timing exact, energy normalized');
xlabel('Temporal frequency (MHz)'); ylabel('Phase PSD (dB rad^2/Hz)');
title('References to the existing phase-offset and timing-jitter experiments');
grid on; legend('Location','eastoutside');
figure_paths{4} = fullfile(opts.output_dir,'normalized_shape_comparison.png');
exportgraphics(fig,figure_paths{4},'Resolution',160);

%% Persist complete spectra and evidence, excluding long waveforms
results = struct();
results.options = opts;
results.cfg = rmfield(cfg,{'t','f'});
results.frequency_hz = frequency_hz;
results.stage_names = stage_names;
results.stage_orders = stage_orders;
results.physical_counts = physical_counts;
results.welch = struct('segment_length',segment_length,'overlap',overlap, ...
    'nfft',nfft,'kaiser_beta',12,'bin_width_hz',bin_width_hz);
results.model = struct('mean_theory',model_mean_theory,'variance_theory',model_variance_theory, ...
    'covariance',model_covariance,'psd_theory',model_psd_theory,'psd_sim',model_psd_sim);
results.tgn = struct('error_psd_theory',tgn_error_psd_theory,'error_psd_sim',tgn_error_psd_sim, ...
    'power_psd_theory',tgn_power_psd_theory,'power_psd_sim',tgn_power_psd_sim);
results.physical = struct('error_psd',physical_error_psd_sim,'power_psd',physical_power_psd_sim);
results.modes = struct('psd_theory',mode_psd_theory,'psd_sim',mode_psd_sim, ...
    'power_psd_theory',mode_power_psd_theory,'power_psd_sim',mode_power_psd_sim, ...
    'variance_theory',mode_variance_theory,'increment_taps',mode_increment_taps, ...
    'polynomial_basis',polynomial_basis);
results.reference = struct('phase_psd_theory',phase_psd_theory,'phase_psd_sim',phase_psd_sim, ...
    'slope_psd_theory',slope_psd_theory,'slope_psd_sim',slope_psd_sim);
results.summary = summary;
results.deterministic_checks = deterministic_checks;
results.theory_parseval_relative_error = theory_parseval_error;
results.figure_paths = figure_paths;
results.assumptions = ['Physical symbols use the existing noise-free QAM chain. ', ...
    'Model powers and modes use the discrete Wiener, rectangular-window, small-phase model. ', ...
    'TGN PSD formulas additionally assume independent proper Gaussian draws conditioned on model power. ', ...
    'All powers are unaveraged in time; all displayed PSDs have their DC line removed.'];
save(fullfile(opts.output_dir,'error_psd_results.mat'),'results','-v7.3');
writetable(summary,fullfile(opts.output_dir,'summary.csv'));
fprintf('Saved spectra, summary.csv and four figures in %s\n',opts.output_dir);
disp(summary(contains(summary.Process,'power'),:));

function opts = local_options(overrides,code_dir)
    opts = struct('mode','full','system_name','Terrestrial','num_symbols',2e6, ...
        'repetitions',4,'chain_repetitions',1,'physical_higher_order',true, ...
        'include_order10',false,'seed',71,'output_dir',fullfile(code_dir,'results','error_psd'));
    assert(isstruct(overrides)&&isscalar(overrides),'error_psd_options must be a scalar struct.');
    if isfield(overrides,'mode') && strcmpi(overrides.mode,'smoke')
        opts.num_symbols = 2^18;
        opts.repetitions = 1;
    end
    names = fieldnames(overrides);
    for index = 1:numel(names)
        assert(isfield(opts,names{index}),'Unknown option: %s',names{index});
        opts.(names{index}) = overrides.(names{index});
    end
    assert(any(strcmpi(opts.mode,{'full','smoke'})),'mode must be full or smoke.');
    validateattributes(opts.num_symbols,{'numeric'},{'scalar','integer','positive'});
    validateattributes(opts.repetitions,{'numeric'},{'scalar','integer','positive'});
    validateattributes(opts.chain_repetitions,{'numeric'},{'scalar','integer','nonnegative','<=',opts.repetitions});
end

function spectrum = local_covariance_psd(covariance,nfft,bins,symbol_rate)
    response = freqz(covariance(:),1,nfft,'whole');
    spectrum = (2*real(response(bins))-covariance(1))/symbol_rate;
    assert(min(spectrum)>=-1e-8*max(spectrum), ...
        'Materially negative theoretical PSD: covariance evaluation failed.');
    spectrum = max(spectrum,0); % Remove roundoff only, after the check.
end

function [basis,taps] = local_modes(sample_count,max_order)
    coordinate = linspace(-1,1,sample_count).';
    design = ones(sample_count,max_order+1);
    design(:,2) = coordinate;
    for order = 2:max_order
        design(:,order+1) = ((2*order-1)*coordinate.*design(:,order) ...
            -(order-1)*design(:,order-1))/order;
    end
    [basis,~] = qr(design,0);
    basis = basis.*sign(basis(end,:)); % Fix signs: positive at right edge.
    tails = flipud(cumsum(flipud(basis(:,2:end)/sqrt(sample_count)),1));
    taps = tails(2:end,:);
end

function [estimate,stats] = local_welch(sequence,window,overlap,nfft,symbol_rate)
    sequence = sequence(:);
    assert(all(isfinite(sequence)),'Nonfinite analysis samples.');
    sample_mean = mean(sequence);
    centered = sequence-sample_mean;
    estimate = pwelch(centered,window,overlap,nfft,symbol_rate,'centered');
    sample_variance = mean(abs(centered).^2);
    integrated = sum(estimate)*symbol_rate/nfft;
    stats = [sample_mean,sample_variance,integrated, ...
        abs(integrated-sample_variance)/max(sample_variance,realmin)];
end

function row = local_row(run_index,stage,process,stats,theory_mean,theory_variance)
    row = {run_index,stage,process,stats(1),real(stats(2)),real(stats(3)), ...
        real(stats(4)),theory_mean,theory_variance};
end

function checks = local_deterministic_checks()
    small_cfg = struct('CD_memory',12,'linewidth',0.17,'symbol_rate',1, ...
        'oversampling_factor',1,'compensation_order',3);
    sample_count = small_cfg.CD_memory+1;
    increment_count = small_cfg.CD_memory;
    [basis,taps] = local_modes(sample_count,3);
    cumulative_map = tril(ones(sample_count,increment_count),-1);
    sigma2 = 2*pi*small_cfg.linewidth/small_cfg.symbol_rate;
    covariance_relative_error = zeros(1,4);
    for stage_index = 1:4
        if stage_index == 1
            residual_map = cumulative_map-cumulative_map(increment_count/2+1,:);
            scheme = 'LO_phase_cancellation';
        else
            orders = [0,1,3];
            order = orders(stage_index-1);
            residual_map = cumulative_map-basis(:,1:order+1)*(basis(:,1:order+1).'*cumulative_map);
            small_cfg.compensation_order = order;
            scheme = 'full_compensation';
        end
        gram = residual_map.'*residual_map/sample_count;
        [raw,average] = calculate_theoretical_akf((0:increment_count).',small_cfg,scheme);
        dense_covariance = zeros(increment_count+1,1);
        for lag = 0:increment_count-1
            overlap_count = increment_count-lag;
            dense_covariance(lag+1) = 2*sigma2^2*sum( ...
                gram(1:overlap_count,1:overlap_count).*gram(lag+1:end,lag+1:end),'all');
        end
        covariance_relative_error(stage_index) = max(abs(raw-average^2-dense_covariance))/dense_covariance(1);
    end
    assert(max(covariance_relative_error)<1e-10,'Dense covariance identity failed.');
    sequence = cumsum(sin((1:80).')); centers = (8:73).';
    filter_alignment_error = 0;
    for order = 1:3
        filtered = fftfilt(flipud(taps(:,order)),diff(sequence));
        explicit = zeros(size(centers));
        for index = 1:numel(centers)
            explicit(index) = basis(:,order+1).'*sequence(centers(index)+(-6:6))/sqrt(sample_count);
        end
        filter_alignment_error = max(filter_alignment_error, ...
            max(abs(filtered(centers+5)-explicit)));
    end
    assert(filter_alignment_error<1e-12,'Increment FIR/window-center alignment failed.');
    assert(abs(sum(taps(:,1)))>0.1 && max(abs(sum(taps(:,2:3),1)))<1e-12, ...
        'Expected finite timing DC and zero higher-mode DC.');
    checks = struct('dense_covariance_relative_error',covariance_relative_error, ...
        'filter_alignment_absolute_error',filter_alignment_error);
end
