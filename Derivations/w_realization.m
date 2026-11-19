function out = w_realization(code_dir)
%W_REALIZATION Read-only: reconstruct the chain error from the kernel,
%   e_l ~ j*sum_q x_{l-q} G_l(q), and split w_l = |e_l|^2 - sigma2_l into
%   the amplitude term sum_q (|x_{l-q}|^2-1)|G_l(q)|^2 and the cross term
%   sum_{q~=q'} x_{l-q} x_{l-q'}^* G_l(q) G_l(q')^*. CPR, 16QAM. Writes nothing.
    addpath(code_dir); addpath(fullfile(code_dir, 'configs'));
    rng(6001);
    cfg = system_config('Terrestrial');
    cfg.mod_order = 16;
    cfg.oversampling_factor = 2;
    cfg.RRC_roll_off = 0.01;
    cfg.RRC_span = 200;
    cfg.num_transmission_symbols = 1e5;
    cfg.CPR_mode = 'phase_based';
    cfg = init_parameter(cfg);
    D = 2*cfg.CD_memory; Ncd = cfg.CD_memory + 1; M = cfg.CD_memory/2;
    [Rx_symbols, x, Rx_phi] = generate_received_symbols(cfg);
    x = x(:);
    e = CPR(Rx_symbols, x, Rx_phi, cfg) - x; e = e(:);
    s2 = calculate_EEPN_distortion_power_CPR(Rx_phi, cfg); s2 = s2(:);
    y = Rx_phi(1:cfg.oversampling_factor:end); y = y(:);
    qv = [0:M, -M:-1].';                          % frequency index of fft bins
    pos = (D+1):10:(numel(x)-D);
    np = numel(pos);
    eA = zeros(np,1); eB = eA; amp = eA; sg = eA;
    for i = 1:np
        l = pos(i);
        w = y(l-M:l+M); w = w - mean(w);
        G = fft(w)/Ncd .* exp(1j*2*pi*M*qv/Ncd);  % G_l(q), q as in qv
        xa = x(l - qv); xb = x(l + qv);
        eA(i) = 1j*sum(xa.*G); eB(i) = 1j*sum(xb.*G);
        amp(i) = sum((abs(xa).^2 - 1).*abs(G).^2);
        sg(i) = sum(abs(G).^2);
    end
    ec = e(pos);
    cc = @(a) sum(ec.*conj(a))/sqrt(sum(abs(ec).^2)*sum(abs(a).^2));
    cA = cc(eA); cB = cc(eB);
    fprintf('complex corr. chain vs. j*sum x_{l-q} G: %.3f%+.3fj, with x_{l+q}: %.3f%+.3fj\n', ...
        real(cA), imag(cA), real(cB), imag(cB));
    if abs(cB) > abs(cA), ep = eB; else, ep = eA; end
    ep = ep*sign(real(cc(ep)));
    w_chain = abs(ec).^2 - s2(pos);
    w_pred = abs(ep).^2 - sg;
    cross = w_pred - amp;
    fprintf('rel. error E|e-e_pred|^2/E|e|^2 = %.3f, corr(w_chain, w_pred) = %.3f\n', ...
        mean(abs(ec - ep).^2)/mean(abs(ec).^2), corr(w_chain, w_pred));
    Es4 = mean(sg.^2);
    fprintf('E{w^2}/E{s4}: total %.3f, amplitude %.3f, cross %.3f, 2E{amp*cross} %.3f\n', ...
        mean(w_pred.^2)/Es4, mean(amp.^2)/Es4, mean(cross.^2)/Es4, 2*mean(amp.*cross)/Es4);
    fprintf('min(|e|^2/sigma2) = %.3f, P(w < -0.5 sigma2) = %.3f\n', min(abs(ec).^2./s2(pos)), mean(w_chain < -0.5*s2(pos)));
    k = 1:200;                                   % consecutive symbols for the plot
    l0 = pos(1) + 5000; idx = l0 + (0:199);
    out.e2 = abs(e(idx)).^2; out.s2 = s2(idx);
    out.e2pred = zeros(200,1);
    for i = k
        l = idx(i);
        w = y(l-M:l+M); w = w - mean(w);
        G = fft(w)/Ncd .* exp(1j*2*pi*M*qv/Ncd);
        if abs(cB) > abs(cA), xs = x(l + qv); else, xs = x(l - qv); end
        out.e2pred(i) = abs(sum(xs.*G))^2;
    end
end
