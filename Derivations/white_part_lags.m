function T = white_part_lags(code_dir, mod_order, lags)
%WHITE_PART_LAGS Read-only: white part J(dl) = AKF(|e|^2) - R(dl) over the
%   lag, measured on the full chain and predicted from the phase path alone
%   (kernel G, no fit). Normalized by R(0). CPR 'phase_based', Terrestrial.
    addpath(code_dir); addpath(fullfile(code_dir, 'configs'));
    rng(5001);
    cfg = system_config('Terrestrial');
    cfg.mod_order = mod_order;
    cfg.oversampling_factor = 2;
    cfg.RRC_roll_off = 0.01;
    cfg.RRC_span = 200;
    cfg.num_transmission_symbols = 1e6;
    cfg.CPR_mode = 'phase_based';
    cfg = init_parameter(cfg);
    D = 2*cfg.CD_memory; Ncd = cfg.CD_memory + 1; M = cfg.CD_memory/2;

    [Rx_symbols, Tx_symbols, Rx_phi] = generate_received_symbols(cfg);
    e = CPR(Rx_symbols, Tx_symbols, Rx_phi, cfg) - Tx_symbols;
    s2 = calculate_EEPN_distortion_power_CPR(Rx_phi, cfg);
    cut = @(x) x(D+1:end-D);
    e2 = cut(abs(e).^2); s2 = cut(s2);
    s2 = s2*mean(e2)/mean(s2);                  % remove the ~1 % level offset
    kappa = mean(abs(Tx_symbols).^4);
    ak = @(x, d) (x(1+d:end)'*x(1:end-d))/(numel(x) - d);
    R0 = ak(s2, 0);
    nl = numel(lags); Jm = zeros(nl,1); Jp = Jm; Rn = Jm;
    for i = 1:nl
        Jm(i) = (ak(e2, lags(i)) - ak(s2, lags(i)))/R0;
        Rn(i) = ak(s2, lags(i))/R0;
    end

    y = Rx_phi(1:cfg.oversampling_factor:end); y = y(:);
    pos = (D+1):250:(numel(y)-D-1-max(lags));
    X = zeros(numel(pos), nl); Y = X; S0 = zeros(numel(pos),1); S4 = S0;
    for k = 1:numel(pos)
        l = pos(k);
        w0 = y(l-M:l+M); w0 = w0 - mean(w0); G0 = fft(w0)/Ncd; a0 = abs(G0).^2;
        S0(k) = sum(a0); S4(k) = sum(a0.^2);
        for i = 1:nl
            d = lags(i);
            wd = y(l+d-M:l+d+M); wd = wd - mean(wd);
            Gd = circshift(fft(wd)/Ncd, -d);     % G_{l+d}(q+d)
            X(k, i) = abs(sum(G0.*conj(Gd)))^2;
            Y(k, i) = sum(a0.*abs(Gd).^2);
        end
    end
    Es4 = mean(S0.^2);
    for i = 1:nl
        Jp(i) = (mean(X(:, i)) + (kappa - 2)*mean(Y(:, i)))/Es4;
    end
    fprintf('kappa_x = %.3f, E{sum|G|^4}/E{sigma^4} = %.3f\n', kappa, mean(S4)/Es4);
    T = table(lags(:), Jm, Jp, Rn, 'VariableNames', {'lag', 'J_meas_over_R0', 'J_pred_over_R0', 'R_over_R0'});
end
