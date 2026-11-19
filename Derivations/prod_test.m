function out = prod_test(code_dir, mod_order, nwin, ndraw, Qt, do_chain, seed)
%PROD_TEST Read-only test of |e|^2 = sigma2 * Z with Z independent of sigma2.
%   Model (CPR, Terrestrial): per window, residual phase -> G (with the phase
%   factor of w_realization.m), sigma2 = sum|G|^2, rho = sum|G|^4/sigma2^2;
%   ndraw data draws give |e|^2 = |sum_q x_q G(q)|^2 (|q| <= Qt).
%   "Product" = sigma2 of one window times Z = |e|^2/sigma2 of another
%   window (independent Z). Optional chain anchor. Writes nothing.
    if nargin < 7, seed = 7100 + mod_order; end
    rng(seed);
    Ncd = 7309; M = (Ncd-1)/2; s2ph = 2*pi*115e3/130e9;
    qv = [0:M, -M:-1].'; keep = abs(qv) <= Qt; ph = exp(1j*2*pi*M*qv(keep)/Ncd);
    nq = nnz(keep);
    lv = qam_levels(mod_order);
    s2 = zeros(nwin,1); rho = s2; e2 = zeros(nwin, ndraw);
    for n = 1:nwin
        w = cumsum(sqrt(s2ph)*randn(Ncd,1)); w = w - mean(w);
        F = fft(w)/Ncd; a = abs(F).^2;
        s2(n) = sum(a); rho(n) = sum(a.^2)/s2(n)^2;
        G = F(keep).*ph;
        X = lv(randi(numel(lv), ndraw, nq)) + 1j*lv(randi(numel(lv), ndraw, nq));
        e2(n,:) = abs(X*G).^2.';
    end
    E = mean(s2);
    Z = e2./s2;
    trueP = e2(:)/E;
    perm = randperm(nwin);
    prodP = reshape(s2/E .* Z(perm,:), [], 1);     % sigma2 x Z from another window
    t = [1 2 3 5 7 10 15 20 25];
    out.t = t;
    out.ccdf_true = mean(trueP > t, 1);
    out.ccdf_prod = mean(prodP > t, 1);
    out.ccdf_s2 = mean(s2/E > t, 1);
    % dependence of the shape on the norm
    out.corr_s2_rho = corr(s2, rho);
    edges = quantile(s2, [0 0.25 0.5 0.75 0.9 0.99 1]);
    for b = 1:numel(edges)-1
        idx = s2 >= edges(b) & s2 <= edges(b+1);
        out.rho_bin(b) = mean(rho(idx));
        out.EZ2_bin(b) = mean(reshape(Z(idx,:),[],1).^2);
        out.PZ5_bin(b) = mean(reshape(Z(idx,:),[],1) > 5);
    end
    out.bins = {'0-25%','25-50%','50-75%','75-90%','90-99%','99-100%'};
    out.kappa = mean(abs(lv(randi(numel(lv),1e5,1)) + 1j*lv(randi(numel(lv),1e5,1))).^4);
    if do_chain
        addpath(code_dir); addpath(fullfile(code_dir, 'configs'));
        cfg = system_config('Terrestrial');
        cfg.mod_order = mod_order; cfg.oversampling_factor = 2; cfg.RRC_roll_off = 0.01; cfg.RRC_span = 200;
        cfg.num_transmission_symbols = 1e6; cfg.CPR_mode = 'phase_based';
        cfg = init_parameter(cfg);
        Dc = 2*cfg.CD_memory;
        [Rx_symbols, Tx_symbols, Rx_phi] = generate_received_symbols(cfg);
        ec = CPR(Rx_symbols, Tx_symbols, Rx_phi, cfg) - Tx_symbols;
        ec2 = abs(ec(Dc+1:end-Dc)).^2;
        out.ccdf_chain = mean(ec2(:)/mean(ec2) > t, 1);
    end
end

function lv = qam_levels(m)
    k = sqrt(m); lv = (-(k-1):2:(k-1)).';
    lv = lv/sqrt(2*mean(lv.^2));                     % unit average symbol power
end
