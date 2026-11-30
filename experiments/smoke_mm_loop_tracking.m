%SMOKE_MM_LOOP_TRACKING Mueller-Muller (MM) timing loop vs. closed-form theory (eq. 77).
%
%   EEPN after the receiver is a time-varying timing offset b_{l,1} (the
%   slope a1 of the frequency-dependent phase error). A feedback timing
%   recovery that follows b_{l,1} through a linear transfer function G_1(nu)
%   leaves the mean EEPN distortion power (CPR ideal)
%       E = 2*pi*dnu*tau_CD/15 + int |1-G_1(nu)|^2 S_b1(nu) dnu,   (eq. 77)
%       S_b1(nu) = 3*j_1(pi*nu*tau_CD)^2 * dnu/(2*pi*nu^2).
%   This script sweeps the loop bandwidth of comm.SymbolSynchronizer
%   (Mueller-Muller, decision-directed), measures the error power after the
%   chain and the PSD of the residual timing offset, and compares both with
%   eq. 77 using (a) the analytic closed-loop G_1 of the PI loop and (b) an
%   empirical G_1 = cross-spectrum(estimated, true slope)/PSD(true slope).
%
%   Chain (one shared noise-free 16-QAM realization for all bandwidths):
%     genie order-0 phase a0 (CD-window mean of the true LO phase, = CPR
%     'phase_based') -> derotate the oversampled signal -> MM synchronizer
%     -> tau(l) -> a1_est = kappa*2*pi/N_CD*(tau - mean) -> block FDPE
%     filter (local copy of private/apply_block_fdpe_filter.m).
%   Genie a0 isolates the timing loop from the BPS carrier estimate. kappa
%   (tau in samples -> symbols) is 1/oversampling_factor; the empirical
%   G_1(0) shows whether the slope units are right.
%
%   Units: slopes in rad/symbol; the timing offset b_1 = N_CD*a1/sqrt(12)
%   in rad (orthonormal-basis component of the paper). PSDs are two-sided,
%   in rad^2/Hz, of b_1 (theory) and of b_1,true - b_1,est (simulation).
%
%   Writes nothing unless env EEPN_MM_SAVE=1 (then to env EEPN_MM_DIR).

clear; close all;
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here,'..')); addpath(fullfile(here,'..','configs'));

save_results = strcmp(getenv('EEPN_MM_SAVE'),'1');
out_dir = getenv('EEPN_MM_DIR');
if save_results && isempty(out_dir), error('Set EEPN_MM_DIR when EEPN_MM_SAVE=1.'); end
num_symbols = 8e6;                         % total symbols per run (shared realization)
env_n = getenv('EEPN_MM_NSYM'); if ~isempty(env_n), num_symbols = str2double(env_n); end
Bn_grid = [0.65e6 2e6 6.5e6 20e6 65e6 200e6 650e6 1e9];   % loop noise bandwidth in Hz
damping = 0.907;                             % comm.SymbolSynchronizer DampingFactor
ted = 'Mueller-Muller (decision-directed)';
psd_bn_idx = [2 5 7];                        % low / middle / high bandwidth for the residual PSD
nfft_welch = 2^17;
rng(3);

%% System (Terrestrial, noise-free 16-QAM)
cfg = system_config('Terrestrial');
cfg.mod_order = 16; cfg.oversampling_factor = 2;
cfg.RRC_roll_off = 0.01; cfg.RRC_span = 200;
cfg.num_transmission_symbols = num_symbols;
cfg.block_length_SNR_evaluation = 500;
cfg.compensation_filter_taps = 20; cfg.compensation_block_length = 1000; cfg.compensation_block_overlap = 0.5;
cfg = init_parameter(cfg);
Rs = cfg.symbol_rate; sps = cfg.oversampling_factor; Ncd = cfg.CD_memory + 1; half = ceil(cfg.CD_memory/2);
tau_cd = Ncd/Rs; dnu = cfg.linewidth;
norm_pow = 2*pi*dnu*tau_cd;                  % normalization 2*pi*dnu*tau_CD
% lock transient of the loop (the loop first has to find the static sampling offset): ~8/Bn, per bandwidth
discard_k = min(max(ceil(8*Rs./Bn_grid), 2*Ncd), floor(num_symbols/4));
discard = 2*Ncd; cfg.discard_symbols_analysis = discard;   % references
kappa = 1/sps;
fprintf('N_CD=%d, tau_CD=%.3g s, symbols=%g, discard(min Bn)=%g, Bn*tau_CD from %.3g to %.3g\n', ...
    Ncd, tau_cd, num_symbols, max(discard_k), min(Bn_grid)*tau_cd, max(Bn_grid)*tau_cd);

%% Realization, references
tic;
[rx, tx, phi, rxup] = generate_received_symbols(cfg);
ph = phi(1:sps:end); ph = ph(:);
a0 = movmean(ph, Ncd);                       % genie CPR (CD-window mean)
a1_true = window_slope(ph, half);            % true slope (windowed LS fit, rad/symbol)
pw = @(y, c) mean(estimate_moving_error_power(y, tx, c));
P_cpr = pw(rx(:).*exp(-1j*a0), cfg);
P_tr  = pw(apply_filter(rx(:).*exp(-1j*a0), a1_true.', half, cfg), cfg);
fprintf('References: CPR only %.4f (E=%.2f dB... SNR %.2f dB), genie TR %.4f (SNR %.2f dB)  [%.1fs]\n', ...
    P_cpr/norm_pow, 0, -10*log10(P_cpr), P_tr/norm_pow, -10*log10(P_tr), toc);

%% Calibrate kappa (tau -> slope units) once at 65 MHz: empirical G_1 below 2 MHz set to 1 (genie slope, like the 0.54 of the repo)
sync = comm.SymbolSynchronizer('SamplesPerSymbol', sps, 'TimingErrorDetector', ted, ...
    'NormalizedLoopBandwidth', 65e6/Rs, 'DampingFactor', damping);
[~, te] = sync(rxup(:).*exp(-1j*repelem(a0, sps)));
tau = unwrap(te*2*pi)/(2*pi); tau = tau(1:sps:end);
vc = (2e6+1):(num_symbols-2e6);
[Gc, fc] = tfestimate(a1_true(vc), kappa*2*pi/Ncd*(tau(vc) - mean(tau(vc))), hann(2^17), 2^16, 2^17, Rs);
kappa = kappa/real(mean(Gc(fc > 0 & fc < 2e6)));
fprintf('kappa calibrated to %.3f (1/sps = %.3f; repo 0.54 with the CD_memory convention)\n', kappa, 1/sps);

%% Sweep
nB = numel(Bn_grid);
E_sim = zeros(nB,1); E_th = zeros(nB,1); E_th_emp = zeros(nB,1); E_chk = zeros(nB,1); Gdc = zeros(nB,1); corrv = zeros(nB,1);
res = cell(nB,1);
b1 = @(a) Ncd*a/sqrt(12);                   % slope -> b_1 (rad)
for k = 1:nB
    Bn = Bn_grid(k); tic;
    cfg.discard_symbols_analysis = discard_k(k);
    valid = (discard_k(k)+1):(num_symbols-discard_k(k)-1);
    sync = comm.SymbolSynchronizer('SamplesPerSymbol', sps, 'TimingErrorDetector', ted, ...
        'NormalizedLoopBandwidth', Bn/Rs, 'DampingFactor', damping);
    xin = rxup(:).*exp(-1j*repelem(a0, sps));
    [~, te] = sync(xin);
    tau = unwrap(te*2*pi)/(2*pi); tau = tau(1:sps:end);
    n = min(numel(tau), num_symbols); tau = tau(1:n);
    a1_est = zeros(num_symbols,1);
    a1_est(1:n) = kappa*2*pi/Ncd*(tau - mean(tau(valid)));
    out = apply_filter(rx(:).*exp(-1j*a0), a1_est.', half, cfg);
    E_sim(k) = pw(out, cfg);
    cfg.discard_symbols_analysis = discard;
    % empirical G_1 and residual PSD (valid region, two-sided, rad^2/Hz)
    xt = b1(a1_true(valid)); xe = b1(a1_est(valid));
    [Gemp, fG] = tfestimate(xt, xe, hann(nfft_welch), nfft_welch/2, nfft_welch, Rs);
    [Pres, fP] = pwelch(xt - xe, hann(nfft_welch), nfft_welch/2, nfft_welch, Rs, 'twosided');
    [Ptrue, ~] = pwelch(xt, hann(nfft_welch), nfft_welch/2, nfft_welch, Rs, 'twosided');
    E_chk(k) = P_tr/norm_pow + var(xt - xe)/norm_pow;
    Gdc(k) = abs(Gemp(2)); corrv(k) = corr(xt, xe);
    pos = (fP > 0) & (fP <= Rs/2);
    res{k} = struct('nu', fP(pos), 'Pres', Pres(pos), 'Ptrue', Ptrue(pos), 'Gemp', Gemp(pos));
    % theory
    Gan = @(nu) mm_loop_G(nu, Bn/Rs, damping, sps, Rs);
    E_th(k) = eq77(Gan, dnu, tau_cd, Rs);
    Gint = @(nu) interp1(fG(2:end), Gemp(2:end), min(max(nu,fG(2)),Rs/2), 'linear');
    E_th_emp(k) = eq77(Gint, dnu, tau_cd, Rs);
    fprintf('Bn=%8.3g Hz (Bn*tau=%.3g): E_sim=%.4f E_th=%.4f E_th(emp G)=%.4f SNR_sim=%.2f dB |G_emp|(lowest bin)=%.2f corr=%.2f E_TR+var(res b1)=%.4f [%.1fs]\n', ...
        Bn, Bn*tau_cd, E_sim(k)/norm_pow, E_th(k), E_th_emp(k), -10*log10(E_sim(k)), Gdc(k), corrv(k), E_chk(k), toc);
end
SNR_sim = -10*log10(E_sim);
En_sim = E_sim/norm_pow;
fprintf('Eq.77 limits: G=0 -> %.4f (1/6=%.4f), G=1 -> %.4f (1/15=%.4f)\n', ...
    eq77(@(nu) zeros(size(nu)), dnu, tau_cd, Rs), 1/6, eq77(@(nu) ones(size(nu)), dnu, tau_cd, Rs), 1/15);

%% Analytic vs empirical G_1 at the PSD bandwidths
fprintf('\nG_1 analytic vs empirical (|G|, phase in rad) at nu = Bn/4, Bn/2, Bn, 2Bn:\n');
for k = psd_bn_idx
    Bn = Bn_grid(k);
    for m = [0.25 0.5 1 2]
        if m*Bn > 3/tau_cd, continue; end   % empirical G_1 only meaningful where S_b1 is not negligible
        nu = m*Bn; [~,i] = min(abs(res{k}.nu - nu));
        Ga = mm_loop_G(res{k}.nu(i), Bn/Rs, damping, sps, Rs);
        fprintf('  Bn=%.3g Hz nu=%.3g Hz: analytic |G|=%.3f ang=%.2f | empirical |G|=%.3f ang=%.2f\n', ...
            Bn, res{k}.nu(i), abs(Ga), angle(Ga), abs(res{k}.Gemp(i)), angle(res{k}.Gemp(i)));
    end
end

%% Save
if save_results
    if ~exist(out_dir,'dir'), mkdir(out_dir); end
    T = table(Bn_grid(:), Bn_grid(:)*tau_cd, En_sim, SNR_sim, E_th, ...
        'VariableNames', {'BnHz','nuBtauCD','Enorm_sim','SNRdB_sim','Enorm_theory'});
    writetable(T, fullfile(out_dir,'mm_sweep.csv'));
    T2 = table(Bn_grid(:), E_th_emp, Gdc, corrv, repmat(P_cpr/norm_pow,nB,1), repmat(P_tr/norm_pow,nB,1), E_chk, ...
        'VariableNames', {'BnHz','Enorm_theory_empG','absG_emp_lowestbin','corr_b1','Enorm_CPR_genie','Enorm_TR_genie','Enorm_TRgenie_plus_var_residual_b1'});
    writetable(T2, fullfile(out_dir,'mm_sweep_extra.csv'));
end
nbin = 60; edges = logspace(log10(1e6), log10(Rs/2), nbin+1);
for j = 1:numel(psd_bn_idx)
    k = psd_bn_idx(j); r = res{k}; Bn = Bn_grid(k);
    nuc = zeros(nbin,1); Ps = nuc; Pt = nuc; Ge = nuc; Ga = nuc;
    for b = 1:nbin
        sel = r.nu >= edges(b) & r.nu < edges(b+1);
        if ~any(sel), nuc(b) = NaN; continue; end
        nuc(b) = mean(r.nu(sel)); Ps(b) = mean(r.Pres(sel));
        Pt(b) = mean(Sb1(r.nu(sel), dnu, tau_cd) .* abs(1 - mm_loop_G(r.nu(sel), Bn/Rs, damping, sps, Rs)).^2);
        Ge(b) = mean(abs(r.Gemp(sel))); Ga(b) = mean(abs(mm_loop_G(r.nu(sel), Bn/Rs, damping, sps, Rs)));
    end
    ok = ~isnan(nuc);
    if j == 1 || j == 3
        fprintf('\nResidual PSD, Bn=%.3g Hz: ratio sim/theory (median over bins nu<Bn/2, Bn/2..5Bn, >5Bn): %.2f, %.2f, %.2f\n', Bn, ...
            median(Ps(ok & nuc<Bn/2)./Pt(ok & nuc<Bn/2)), median(Ps(ok & nuc>=Bn/2 & nuc<5*Bn)./Pt(ok & nuc>=Bn/2 & nuc<5*Bn)), ...
            median(Ps(ok & nuc>=5*Bn)./Pt(ok & nuc>=5*Bn)));
    end
    if save_results
        writetable(table(nuc(ok), Ps(ok), Pt(ok), 'VariableNames', {'nu_Hz','PSD_sim','PSD_theory'}), ...
            fullfile(out_dir, sprintf('mm_residual_psd_%d.csv', j)));
        writetable(table(nuc(ok), Ga(ok), Ge(ok), 'VariableNames', {'nu_Hz','absG_analytic','absG_empirical'}), ...
            fullfile(out_dir, sprintf('mm_G_%d.csv', j)));
    end
    figure(10+j); loglog(nuc(ok), Ps(ok), 'o-', nuc(ok), Pt(ok), '-', nuc(ok), Sb1(nuc(ok),dnu,tau_cd), '--');
    grid on; xlabel('\nu (Hz)'); ylabel('PSD (rad^2/Hz, two-sided)');
    legend('sim residual b_1', '|1-G_1|^2 S_{b1} (theory)', 'S_{b1}'); title(sprintf('B_n = %.3g Hz', Bn));
end
if save_results
    fid = fopen(fullfile(out_dir,'run_parameters.txt'),'w');
    fprintf(fid, ['smoke_mm_loop_tracking.m, %s\nsystem Terrestrial, 16-QAM, noise-free (snr=1300 dB), Rs=%g Bd, linewidth=%g Hz, ' ...
        'D_F=%g ns/nm, N_CD=%d, tau_CD=%g s\nsymbols per bandwidth point=%g (shared realization, rng(3)), discard=%s per side (8/Bn), ' ...
        'oversampling=%d, RRC roll-off=%g\nTED=%s, DampingFactor=%g, NormalizedLoopBandwidth=Bn/Rs, genie a0, kappa=%g (tau -> slope, calibrated)\n' ...
        'Bn grid (Hz): %s\nWelch: Hann, nfft=%d, 50%% overlap; PSD of b_1=N_CD*a1/sqrt(12), two-sided, rad^2/Hz; 60 log bins from 1 MHz\n' ...
        'Enorm = E/(2*pi*dnu*tau_CD) = E/%g\nreferences (Enorm): CPR genie %.4f (%.2f dB), TR genie %.4f (%.2f dB)\n'], ...
        char(datetime('now')), Rs, dnu, cfg.D_F_ns_per_nm, Ncd, tau_cd, num_symbols, mat2str(discard_k), sps, cfg.RRC_roll_off, ted, damping, kappa, ...
        mat2str(Bn_grid), nfft_welch, norm_pow, P_cpr/norm_pow, -10*log10(P_cpr), P_tr/norm_pow, -10*log10(P_tr));
    fclose(fid);
end

%% Summary table
fprintf('\n%10s %10s %10s %10s %10s %10s\n', 'Bn[Hz]', 'Bn*tauCD', 'E_sim', 'E_theory', 'SNR_sim', 'E_th(emp)');
for k = 1:nB
    fprintf('%10.3g %10.3g %10.4f %10.4f %10.2f %10.4f\n', Bn_grid(k), Bn_grid(k)*tau_cd, En_sim(k), E_th(k), SNR_sim(k), E_th_emp(k));
end
fprintf('CPR only: %.4f (%.2f dB); genie TR: %.4f (%.2f dB)\n', P_cpr/norm_pow, -10*log10(P_cpr), P_tr/norm_pow, -10*log10(P_tr));

%% ---- Local functions ----
function S = Sb1(nu, dnu, tau)
    x = pi*nu*tau;
    j1 = sin(x)./x.^2 - cos(x)./x;
    j1(x < 1e-3) = x(x < 1e-3)/3;
    S = 3*j1.^2 .* dnu./(2*pi*nu.^2);
end

function E = eq77(Gfun, dnu, tau, Rs)
%EQ77 normalized E/(2*pi*dnu*tau): 1/15 + int |1-G|^2 S_b1 dnu / (2*pi*dnu*tau), |nu| <= Rs/2.
    nu = [logspace(0, 6, 2000), linspace(1e6, Rs/2, 40000)];
    nu = unique(nu);
    integrand = 2*abs(1 - Gfun(nu)).^2 .* Sb1(nu, dnu, tau);   % factor 2: both signs of nu
    E = 1/15 + trapz(nu, integrand)/(2*pi*dnu*tau);
end

function a1 = window_slope(y, half)
%WINDOW_SLOPE centered least-squares slope over 2*half+1 samples (rad/symbol), as private/windowed_linear_fit.m.
    q = (-half:half).';
    a1 = conv(y(:), flip(q)/sum(q.^2), 'same');
end

function out = apply_filter(x, coefficients, half, cfg)
%APPLY_FILTER local copy of private/apply_block_fdpe_filter.m for a single (first) order.
    x = x(:); N = length(x);
    taps = cfg.compensation_filter_taps; block_length = cfg.compensation_block_length;
    overlap = round(cfg.compensation_block_overlap*block_length); hop = block_length - overlap; guard = floor(overlap/2);
    starts = 1:hop:(N - block_length + 1); n = (-taps:taps).'; scale = half/taps;
    out = zeros(N,1);
    for it = 1:numel(starts)
        s0 = starts(it); e0 = s0 + block_length - 1; c = round((s0+e0)/2);
        w0 = s0 + guard; w1 = w0 + hop - 1;
        if w1 > N, continue; end
        ramp = flip(coefficients(1,c)*(n*scale));
        h = fftshift(ifft(ifftshift(exp(-1j*ramp))));
        blk = conv(x(s0:e0), h, 'same');
        out(w0:w1) = blk((guard+1):(guard+hop));
    end
end

function G = mm_loop_G(nu, Bn_norm, zeta, sps, Rs)
%MM_LOOP_G closed-loop transfer function of the second-order PI timing loop of comm.SymbolSynchronizer.
%   theta = Bn_norm/(sps*(zeta+1/(4*zeta))); loop-filter gains times detector and NCO gain give the
%   proportional a = 4*zeta*theta/D and integral b = 4*theta^2/D, D = 1+2*zeta*theta+theta^2 (loop updated
%   once per symbol). G(z) = ((a+b)z - a)/(z^2 + (a+b-2)z + 1-a), z = exp(j*2*pi*nu/Rs), DC gain 1.
    theta = Bn_norm/(sps*(zeta + 1/(4*zeta)));
    D = 1 + 2*zeta*theta + theta^2;
    a = 4*zeta*theta/D; b = 4*theta^2/D;
    z = exp(1j*2*pi*nu/Rs);
    G = ((a+b)*z - a)./(z.^2 + (a+b-2)*z + 1 - a);
end
