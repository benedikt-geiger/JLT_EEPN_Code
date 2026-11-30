%SMOKE_TR_FEEDFORWARD_TRACKING Feed-forward timing recovery with ideal low-pass nu_TR.
% Noise-free (EEPN only), one realization, same received signal for all modes
% and cut-offs. Outputs: normalized EEPN error power vs nu_TR (genie, data-aided,
% blind, theory) and the PSD of the residual timing offset b_1 - bhat_1.
% Writes nothing unless env EEPN_TRFF_SAVE=1 (folder in env EEPN_TRFF_DIR).
% Env EEPN_TRFF_NINT sets the number of interior symbols (default 3e6).
experiment_root = fileparts(mfilename('fullpath'));
addpath(experiment_root,fileparts(experiment_root),fullfile(fileparts(experiment_root),'configs'));
save_results = strcmp(getenv('EEPN_TRFF_SAVE'),'1');
Nint = str2double(getenv('EEPN_TRFF_NINT')); if isnan(Nint), Nint = 3e6; end
seed = 101;
cutoffs = [0.2 0.65 2 6.5 20 65 200]*1e6;
psd_cut = [0.65 6.5 65]*1e6; psd_tag = {'0p65MHz','6p5MHz','65MHz'};
nbins = 150; nu_tau_range = [0.01 50];
ticAll = tic;

discard = 303000;
if Nint < 1e6, discard = 30000; end
cfg = timing_bandwidth_config('Terrestrial',Nint+2*discard);   % noise-free, 16-QAM
snr_dB = str2double(getenv('EEPN_TRFF_SNRDB'));                % optional AWGN (e.g. 13.3); its power is subtracted below
sigma2_awgn = 0;
if ~isnan(snr_dB), cfg.snr = snr_dB; sigma2_awgn = 10^(-snr_dB/10); end
cfg = init_parameter(cfg);
cfg = timing_recovery_preset(cfg,'terrestrial_iterative');
cfg.timing_recovery_data_aided_algorithm = 'xcorr_fft';
cfg.timing_recovery_xcorr_alignment = 'center';
cfg.timing_recovery_xcorr_block_length = cfg.timing_recovery_blind_xcorr_block_length;
cfg.timing_recovery_akf_length = cfg.timing_recovery_blind_xcorr_akf_length;
cfg.discard_symbols_analysis = discard;
Rsym = cfg.symbol_rate; Ncd = cfg.CD_memory+1; tauCD = Ncd/Rsym; dnu = cfg.linewidth;
norm_power = 2*pi*dnu*tauCD;
fprintf('N_CD=%d, tau_CD=%.4g ns, Nint=%d, FFT bin=%.1f kHz\n',Ncd,tauCD*1e9,Nint,Rsym/Nint/1e3);
if Rsym/Nint > 0.25*min(cutoffs), warning('lowest cut-off not resolved'); end
idx = discard+1:cfg.num_transmission_symbols-discard-1;
pw = @(y,tx) (mean(abs(y(idx)-tx(idx)).^2) - sigma2_awgn)/norm_power;

rng(seed);
[rx,tx,phi,rxup] = generate_received_symbols(cfg);
tx = tx(:);
c = cfg; c.CPR_mode = 'phase_based';
Enorm_CPR = pw(CPR(rx,tx,phi,c),tx);
c.timing_recovery_mode = 'phase_based';
[y,~,fitTrue] = timing_recovery(rx,rxup,tx,phi,c);
Enorm_TRg0 = pw(y,tx);
b1true = Ncd*fitTrue.slope(:)/sqrt(12);
fprintf('CPR %.4f (1/6=%.4f), genie TR no LP %.4f (1/15=%.4f)  [%.0fs]\n',Enorm_CPR,1/6,Enorm_TRg0,1/15,toc(ticAll));

modes = {'phase_based','data_aided','blind'};
nc = numel(cutoffs)+1;                  % last = no low-pass
E = zeros(nc,3); b1hat = cell(nc,3);
for k = 1:nc
    for m = 1:3
        c = cfg; c.timing_recovery_mode = modes{m};
        if k <= numel(cutoffs), c.timing_recovery_cutoff_hz = cutoffs(k); end
        if m == 3, c.timing_recovery_blind_algorithm = 'xcorr_iterative'; c.timing_recovery_iterations = 2; end
        [y,~,fit] = timing_recovery(rx,rxup,tx,phi,c);
        E(k,m) = pw(y,tx);
        if k <= numel(cutoffs) && any(abs(cutoffs(k)-psd_cut)<1) && m ~= 2
            b1hat{k,m} = Ncd*fit.slope(:)/sqrt(12);
        end
        if k == nc && m ~= 2, b1hat{k,m} = Ncd*fit.slope(:)/sqrt(12); end
    end
    fprintf('cutoff %d/%d done: %.4f %.4f %.4f  [%.0fs]\n',k,nc,E(k,:),toc(ticAll));
end
% theory
cut_all = [cutoffs Rsym/2];
Eth = zeros(nc,1);
j1 = @(x) sin(x)./x.^2-cos(x)./x;
for k = 1:nc
    x0 = pi*cut_all(k)*tauCD;
    Eth(k) = 1/15 + 3/(2*pi)*integral(@(x) j1(x).^2./x.^2, x0, Inf,'RelTol',1e-10,'AbsTol',1e-14);
end
Sb1 = @(nu) 3*j1(pi*nu*tauCD).^2*dnu./(2*pi*nu.^2);
fprintf('\n%12s %10s %9s %9s %9s %9s\n','cutoff_Hz','nu*tau','genie','DA','blind','theory');
for k = 1:nc, fprintf('%12.4g %10.4g %9.4f %9.4f %9.4f %9.4f\n',cut_all(k),cut_all(k)*tauCD,E(k,:),Eth(k)); end
fprintf('x0->0 check: 1/15+3/(2pi)*int = %.5f (expect 1/6=%.5f)\n', ...
    1/15+3/(2*pi)*integral(@(x) j1(x).^2./x.^2,1e-3,Inf,'RelTol',1e-10),1/6);

%% PSD of the residual timing offset
nfft = min(2^21,2^floor(log2(numel(idx)/1.5))); win = kaiser(nfft,14); nov = nfft/2;
seg = @(v) v(idx)-mean(v(idx));
nrm = dnu*tauCD^2;
edges = logspace(log10(nu_tau_range(1)),log10(nu_tau_range(2)),nbins+1);
ctr = sqrt(edges(1:end-1).*edges(2:end));
fprintf('Welch nfft=%d (bin %.1f kHz)\n',nfft,Rsym/nfft/1e3);
nu_dense = logspace(log10(nu_tau_range(1)/tauCD*0.9),log10(nu_tau_range(2)/tauCD*1.1),20000).';
dnorm = nu_dense*tauCD;
dbin = @(Sx) arrayfun(@(i) mean(Sx(dnorm>=edges(i) & dnorm<edges(i+1))),1:nbins);
Sres = cell(4,2); Sth = cell(4,1);
Strue = welch_bins(seg(b1true),win,nov,nfft,Rsym,tauCD,edges,ctr)/nrm;
tags = [{'noTR'} psd_tag];
Sth{1} = dbin(Sb1(nu_dense)).'/nrm;
Sres{1,1} = Strue; Sres{1,2} = Strue;
for q = 1:3
    k = find(abs(cutoffs-psd_cut(q))<1);
    for m = [1 3]
        r = b1true - b1hat{k,m};
        Sres{q+1,(m==3)+1} = welch_bins(seg(r),win,nov,nfft,Rsym,tauCD,edges,ctr)/nrm;
    end
    Sth{q+1} = dbin(Sb1(nu_dense).*(nu_dense>psd_cut(q))).'/nrm;
    Sth{q+1}(Sth{q+1}==0) = NaN;     % no theory below nu_TR
end
sel = [1 40 80 120 150];
for q = 1:4
    fprintf('PSD %s: S_genie/S_th at bins [1 40 80 120 150]: ',tags{q});
    fprintf('%.3g ',Sres{q,1}(sel)./Sth{q}(sel)); fprintf('\n');
    fprintf('PSD %s: S_blind/S_th: ',tags{q});
    fprintf('%.3g ',Sres{q,2}(sel)./Sth{q}(sel)); fprintf('\n');
end
fprintf('total %.0f s\n',toc(ticAll));
if ~save_results && ~isempty(getenv('EEPN_TRFF_FIG'))
    figure; for q = 1:4, loglog(ctr,Sres{q,1},'-',ctr,Sres{q,2},'--',ctr,Sth{q},'k:'); hold on; end
    grid on; xlabel('\nu\tau_{CD}'); ylabel('S/(\Delta\nu\tau_{CD}^2)');
end

%% Saving
if save_results
    outdir = getenv('EEPN_TRFF_DIR'); assert(~isempty(outdir)); if ~exist(outdir,'dir'), mkdir(outdir); end
    T = [cut_all(:) cut_all(:)*tauCD E Eth];
    write_csv(fullfile(outdir,'tr_ff_sweep.csv'),'cutoff_Hz,nuTRtauCD,Enorm_genie,Enorm_data_aided,Enorm_blind,Enorm_theory',T);
    write_csv(fullfile(outdir,'tr_ff_reference.csv'),'Enorm_CPR,Enorm_TR_genie_nolowpass',[Enorm_CPR Enorm_TRg0]);
    for q = 1:4
        write_csv(fullfile(outdir,sprintf('tr_ff_jitter_psd_%s.csv',tags{q})),'nutauCD,S_genie,S_blind,S_theory', ...
            [ctr(:) Sres{q,1}(:) Sres{q,2}(:) Sth{q}(:)]);
    end
    fid = fopen(fullfile(outdir,'run_parameters.txt'),'w');
    fprintf(fid,['smoke_tr_feedforward_tracking.m, %s\nsystem Terrestrial, 16-QAM, noise-free (EEPN only), seed %d\n' ...
        'R_sym=%g, linewidth=%g Hz, N_CD=%d, tau_CD=%g s, interior symbols=%d, discard=%d each side\n' ...
        'blind: xcorr_iterative, iterations=2; data-aided: xcorr_fft; preset terrestrial_iterative\n' ...
        'error power = mean|y-x|^2 over interior / (2*pi*dnu*tau_CD), norm = %g\n' ...
        'Welch: kaiser(14), nfft=%d, 50%% overlap, two-sided folded; %d log bins, nu*tau in [%g %g]\n' ...
        'b1 = N_CD*a1/sqrt(12); true b1 = genie slope without cutoff; theory masked to |nu|>nu_TR (zero below)\n'], ...
        datestr(now),seed,Rsym,dnu,Ncd,tauCD,Nint,discard,norm_power,nfft,nbins,nu_tau_range(1),nu_tau_range(2));
    fclose(fid);
    fprintf('saved to %s\n',outdir);
end

function S = welch_bins(v,win,nov,nfft,Rsym,tauCD,edges,ctr)
    [P,f] = pwelch(v,win,nov,nfft,Rsym,'centered');
    f = f(:); P = P(:);
    pos = f>0; fp = f(pos);
    Pn = flipud(P(f<0));
    n = min(numel(fp),numel(Pn));
    Pf = (P(pos)); Pf = (Pf(1:n)+Pn(1:n))/2; nuN = fp(1:n)*tauCD;
    nb = numel(ctr); S = nan(1,nb);
    for i = 1:nb
        s = nuN>=edges(i) & nuN<edges(i+1);
        if any(s), S(i) = mean(Pf(s)); end
    end
    ok = ~isnan(S);
    S(~ok) = exp(interp1(log(ctr(ok)),log(S(ok)),log(ctr(~ok)),'linear','extrap'));
    S = S(:);
end

function write_csv(file,hdr,M)
    fid = fopen(file,'w'); fprintf(fid,'%s\n',hdr); fclose(fid);
    writematrix(M,file,'WriteMode','append');
end
