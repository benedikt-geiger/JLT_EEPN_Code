%SMOKE_REALIZATION_BLOCK_SNR Block SNR of realized EEPN compensation (smoke test).
%   Cases: CPR (P=0), timing recovery (P=1), adaptive filter (P=8); modes
%   genie ('phase_based'), 'data_aided', 'blind'. Terrestrial preset with AWGN
%   at 13.3 dB, non-overlapping blocks of B symbols, same received signal for
%   the three modes of one case. Block SNR = -10*log10(mean |y_l-x_l|^2).
%   Writes nothing unless EEPN_REAL_SNR_SAVE=1 (folder: EEPN_REAL_SNR_DIR).
%   Optional env: EEPN_REAL_SNR_NSYM (symbols per case), EEPN_REAL_SNR_CASES.

clear; close all;
addpath('..'); addpath('../configs');

save_results = strcmp(getenv('EEPN_REAL_SNR_SAVE'),'1');
out_dir = getenv('EEPN_REAL_SNR_DIR');
nsym = 1e5;
if ~isempty(getenv('EEPN_REAL_SNR_NSYM')), nsym = str2double(getenv('EEPN_REAL_SNR_NSYM')); end
case_list = {'CPR','TR','AF4','AF8','AF16'};
if ~isempty(getenv('EEPN_REAL_SNR_CASES')), case_list = strsplit(getenv('EEPN_REAL_SNR_CASES'),','); end
mode_names = {'genie','data_aided','blind'};
cfg_modes  = {'phase_based','data_aided','blind'};
seed = 1;
B = 50000;
snr_db = 13.3;

cfg = system_config('Terrestrial','UseSNR',true);
cfg.snr = snr_db;
cfg.mod_order = 16;
cfg.oversampling_factor = 2;
cfg.RRC_roll_off = 0.01;
cfg.RRC_span = 200;
cfg.num_transmission_symbols = nsym;
cfg.block_length_SNR_evaluation = 1;          % instantaneous |y-x|^2

% Sec. IX parameters
cfg.CPR_window_length = 500;                  % IDR/BPS window
cfg.CPR_BPS_num_test_phases = 8;
cfg.timing_recovery_blind_bps_num_test_phases = 8;
cfg.timing_recovery_xcorr_block_length = 450; % estimation window P=1 (data-aided)
cfg.timing_recovery_data_aided_algorithm = 'xcorr_fft';
cfg.timing_recovery_akf_length = 15;          % Q
cfg.timing_recovery_blind_xcorr_block_length = 450;
cfg.timing_recovery_blind_xcorr_akf_length = 15;
cfg.timing_recovery_initial_phase_passes = 2;
cfg.timing_recovery_iterations = 2;
cfg.timing_recovery_blind_algorithm = 'xcorr_iterative';
cfg.compensation_filter_taps = 120;           % one-sided -> 241 taps
cfg.compensation_block_length = 500;          % with overlap 0.5: update interval 250
cfg.compensation_block_overlap = 0.5;
cfg.full_compensation_data_aided_algorithm = 'xcorr_fft';
cfg.full_compensation_akf_length = 15;        % Q for P>1
cfg.full_compensation_blind_gn_iterations = 8;
cfg.full_compensation_blind_lm_damping = 1e-5;

cfg = init_parameter(cfg);
cfg.discard_symbols_analysis = 2*cfg.CD_memory;
NCD = cfg.CD_memory + 1;
sigma2_ph = 2*pi*cfg.linewidth/cfg.symbol_rate;
sigma2_awgn = 10^(-snr_db/10);
fprintf('N_CD = %d, sigma2_ph = %.3e, discard = %d, nsym = %g\n', NCD, sigma2_ph, cfg.discard_symbols_analysis, nsym);

if save_results
    if isempty(out_dir), error('Set EEPN_REAL_SNR_DIR.'); end
    if ~exist(out_dir,'dir'), mkdir(out_dir); end
end

summary = {};
t_all = tic;
for ic = 1:numel(case_list)
    cs = case_list{ic};
    switch cs
        case 'CPR', P = 0;
        case 'TR',  P = 1;
        otherwise
            P = str2double(cs(3:end));   % 'AF<P>'
    end
    cfg.compensation_order = P;
    rng(seed);
    [rx,tx,phi,rxup] = generate_received_symbols(cfg);
    E = sigma2_ph*NCD*(P+1)/(2*(2*P+1)*(2*P+3));
    theory = sigma2_awgn + E;
    for im = 1:3
        c = cfg; t0 = tic;
        switch cs
            case 'CPR'
                c.CPR_mode = cfg_modes{im};
                if im == 3
                    y = blind_cpr_chain(rx,tx,c);
                else
                    y = CPR(rx,tx,phi,c);
                end
            case 'TR'
                c.timing_recovery_mode = cfg_modes{im};
                y = timing_recovery(rx,rxup,tx,phi,c);
            otherwise
                if im == 3
                    y = blind_af_chain(rx,tx,c);
                else
                    c.full_compensation_mode = cfg_modes{im};
                    y = full_compensation(rx,tx,phi,c);
                end
        end
        e2 = estimate_moving_error_power(y(:),tx(:),c);
        nb = floor(numel(e2)/B);
        blocks = mean(reshape(e2(1:nb*B),B,nb),1).';
        snr_blk = -10*log10(blocks);
        mp = mean(e2);
        fprintf('%-4s %-11s blocks=%d meanSNR=%.3f dB meanErr=%.4e theory=%.4e excess=%.3e (%.1fs)\n', ...
            cs, mode_names{im}, nb, -10*log10(mean(blocks)), mp, theory, mp-theory, toc(t0));
        if im == 1, e2_genie = e2; end
        pexc = mean(e2 - e2_genie);
        srt = sort(snr_blk); n = numel(srt);
        q05 = interp1(((1:n)-0.5)/n, srt, 0.05, 'linear', srt(1));
        q50 = median(srt);
        fprintf('     paired excess over genie = %.3e, q05 = %.3f dB, q50 = %.3f dB\n', pexc, q05, q50);
        summary(end+1,:) = {cs, mode_names{im}, nb, mp, -10*log10(mean(blocks)), theory, mp-theory, pexc, q05, q50}; %#ok<SAGROW>
        if save_results
            f = fopen(fullfile(out_dir,sprintf('ecdf_%s_%s.csv',cs,mode_names{im})),'w');
            fprintf(f,'SNRdB,CDF\n'); fprintf(f,'%.6f,%.6f\n',[srt.'; (((1:n)-0.5)/n)]); fclose(f);
            f = fopen(fullfile(out_dir,sprintf('block_snr_%s_%s.csv',cs,mode_names{im})),'w');
            fprintf(f,'BlockSNRdB\n'); fprintf(f,'%.6f\n',snr_blk); fclose(f);
        end
    end
end
fprintf('Total runtime %.1f s\n', toc(t_all));

if save_results
    f = fopen(fullfile(out_dir,'summary.csv'),'w');
    fprintf(f,'case,mode,num_blocks,mean_error_power,mean_SNRdB,theory_mean_error_power,excess_error_power,paired_excess_over_genie,SNR_q05_dB,SNR_q50_dB\n');
    for k = 1:size(summary,1)
        fprintf(f,'%s,%s,%d,%.6e,%.6f,%.6e,%.6e,%.6e,%.6f,%.6f\n',summary{k,:});
    end
    fclose(f);
    f = fopen(fullfile(out_dir,'run_parameters.txt'),'w');
    fprintf(f,'script: experiments/smoke_realization_block_snr.m\nsymbols per case: %g\nseed: %d\nblock length B: %d\nsystem: Terrestrial, UseSNR, snr=%.1f dB\nN_CD=%d\ndiscard_symbols_analysis=%d\n', nsym, seed, B, snr_db, NCD, cfg.discard_symbols_analysis);
    fprintf(f,'mod_order 16, oversampling 2, roll-off 0.01, RRC span 200, block_length_SNR_evaluation=1\n');
    fprintf(f,'CPR_window_length=500, BPS test phases=8, xcorr block 450, akf Q=15 (timing and full_compensation), initial_phase_passes=2, iterations=2 (xcorr_iterative)\n');
    fprintf(f,'filter taps one-sided 120, compensation_block_length=500, overlap=0.5; AF data_aided xcorr_fft; AF blind: BPS + 2x DD-IDR, then 2 feedback rounds of full_compensation data_aided xcorr_fft with decisions (x_hat in place of Tx); AF P=4,8,16 (Q=15); CPR blind: BPS + 2x DD-IDR; TR blind: xcorr_iterative\n');
    fclose(f);
end

function y = blind_cpr_chain(rx, tx, c)
% BPS (ambiguity resolved with known symbols), then twice DD-IDR refinement.
    [~, ph] = bps_phase(rx, tx, c);
    c.CPR_mode = 'data_aided';
    for k = 1:2
        xh = decide(rx.*exp(-1j*ph), c.mod_order);
        [~, ph] = CPR(rx, xh, [], c);
    end
    y = rx(:).*exp(-1j*ph);
end

function y = blind_af_chain(rx, tx, c)
% Blind CPR chain gives x_hat; then twice: DA full compensation with x_hat
% in place of Tx (includes DD-IDR phase), new decisions from the output.
    [~, ph] = bps_phase(rx, tx, c);
    cd_ = c; cd_.CPR_mode = 'data_aided';
    for k = 1:2
        xh = decide(rx(:).*exp(-1j*ph), c.mod_order);
        [~, ph] = CPR(rx, xh, [], cd_);
    end
    xh = decide(rx(:).*exp(-1j*ph), c.mod_order);
    c.full_compensation_mode = 'data_aided';
    c.full_compensation_data_aided_algorithm = 'xcorr_fft';
    for k = 1:2
        y = full_compensation(rx, xh, [], c);
        xh = decide(y(:), c.mod_order);
    end
end

function [y, ph] = bps_phase(rx, tx, c)
    cb = c; cb.CPR_mode = 'blind';
    [y, ph] = CPR(rx, tx, [], cb);
end

function d = decide(signal, order)
    d = qammod(qamdemod(signal, order, 'UnitAveragePower', true), order, 'UnitAveragePower', true);
end
