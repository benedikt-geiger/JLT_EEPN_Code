function [akf, mu] = calculate_theoretical_akf(lags, cfg, scheme)
%CALCULATE_THEORETICAL_AKF Exact theoretical autocorrelation function (AKF)
%of the instantaneous EEPN distortion power for LO phase cancellation,
%CPR, or order-m polynomial compensation (full compensation).
%   akf(k) = E{sigma2_EEPN(l) * sigma2_EEPN(l + lags(k))} for the models
%   calculate_EEPN_distortion_power_LO_phase_cancellation.m,
%   calculate_EEPN_distortion_power_CPR.m and
%   calculate_EEPN_distortion_power_full_compensation.m (interior, i.e.
%   away from the sequence boundaries). This is the raw AKF; it levels off
%   at mu^2 for |lag| >= cfg.CD_memory. mu is the mean EEPN power.
%
%   scheme: 'LO_phase_cancellation' | 'CPR' | 'full_compensation'
%           ('full_compensation' uses the order cfg.compensation_order;
%           order 0 equals 'CPR', order 1 is the timing-recovery model).
%   cfg:    needs cfg.CD_memory (even), cfg.linewidth, cfg.symbol_rate
%           (and cfg.compensation_order for 'full_compensation'). The
%           Wiener increment variance at the symbol rate,
%           sigma2 = 2*pi*linewidth/symbol_rate, is used (as in
%           calculate_theoretical_moments.m).
%
%   All results are exact for the discrete model (no continuum
%   approximation); see Code/Derivations/akf_derivations.tex:
%     CPR   eq. (cpr_exact):  N'^4 S = n(n^2-1)[n(2n^2+7) + 12D(n^2+1) + 15D^2 n]/180,
%                             n = N' - D, N' = CD_memory + 1;
%     LO-PC eq. (lo_exact), (lo_T);
%     order m eq. (af_matrix), (af_overlap): A^(m) = A_CPR - W*W', overlap
%     sum in O(N m^2) per lag.
%   Each case evaluates Phi(D) = sigma^4 [(tr A)^2 + 2 S(D)] (Satz 1).

    N = cfg.CD_memory;
    assert(mod(N, 2) == 0, 'calculate_theoretical_akf:OddCDMemory', ...
        'cfg.CD_memory must be even (centered window with N+1 samples).');
    sigma2 = 2*pi*cfg.linewidth/cfg.symbol_rate;
    D = abs(lags);

    switch scheme
        case 'CPR'
            [phi, trA] = akf_cpr_unit(D, N);
        case 'LO_phase_cancellation'
            [phi, trA] = akf_lo_unit(D, N);
        case 'full_compensation'
            m = cfg.compensation_order;
            if m == 0
                [phi, trA] = akf_cpr_unit(D, N);
            else
                [phi, trA] = akf_af_unit(D, N, m);
            end
        otherwise
            error('calculate_theoretical_akf:UnknownScheme', 'Unknown scheme "%s".', scheme);
    end

    akf = sigma2^2*phi;
    mu = sigma2*trA;
end

function [phi, trA] = akf_cpr_unit(D, N)
%AKF_CPR_UNIT CPR, unit increment variance.
    Np = N + 1;
    n = max(Np - D, 1);                      % n = 1 (D >= N) gives S = 0
    S = n.*(n.^2 - 1).*(n.*(2*n.^2 + 7) + 12*D.*(n.^2 + 1) + 15*D.^2.*n)/180/Np^4;
    trA = N*(N+2)/(6*Np);
    phi = trA^2 + 2*S;
end

function [phi, trA] = akf_lo_unit(D, N)
%AKF_LO_UNIT LO-PC, unit increment variance.
    M = N/2; Np = N + 1;
    alpha = @(K) K.*(K+1).*(K.^2 + K + 1)/6;
    K = max(N - D, 0);
    T = K.*(K+1).^2.*(K+2)/12;               % M <= D <= N (0 for D >= N)
    in1 = D <= M;
    T(in1) = alpha(M - D(in1)) + alpha(M) - D(in1).^2.*(D(in1).^2 - 1)/12;
    trA = M*(M+1)/Np;
    phi = trA^2 + 2*T/Np^2;
end

function [phi, trA] = akf_af_unit(D, N, m)
%AKF_AF_UNIT Order-m polynomial compensation, unit increment variance.
    Np = N + 1;
    t = 2*(0:N).'/N - 1;
    P = zeros(Np, m+1); P(:, 1) = 1; P(:, 2) = t;
    for r = 2:m                              % Legendre recursion: well-conditioned basis
        P(:, r+1) = ((2*r-1)*t.*P(:, r) - (r-1)*P(:, r-1))/r;
    end
    [Q, ~] = qr(P, 0);                       % orthonormal discrete polynomials
    W = cumsum(Q(:, 2:end), 1);
    W = W(1:N, :)/sqrt(Np);                  % w_r = D' p_r / sqrt(N')
    [phi0, trA0] = akf_cpr_unit(D, N);
    trA = trA0 - sum(W(:).^2);
    rc = @(x) flipud(cumsum(flipud(x)));     % x' [min(i,j)] x = sum(rc(x).^2)
    phi = zeros(size(D));
    for k = 1:numel(D)
        d = D(k); Mp = N - d;
        if Mp <= 0
            phi(k) = trA^2;
            continue;
        end
        S0 = (phi0(k) - trA0^2)/2;
        U = W(1:Mp, :); V = W(d+1:N, :); idx = (1:Mp).';
        t1 = 0; t2 = 0;
        for r = 1:m
            x = V(:, r);                     % x' A_CPR(1:Mp, 1:Mp) x
            t1 = t1 + (Np*sum(rc(x).^2) - sum(idx.*x)^2)/Np^2;
            x = U(:, r);                     % x' A_CPR(d+1:N, d+1:N) x
            t2 = t2 + (Np*(sum(rc(x).^2) + d*sum(x)^2) - sum((idx + d).*x)^2)/Np^2;
        end
        phi(k) = trA^2 + 2*(S0 - t1 - t2 + norm(U.'*V, 'fro')^2);
    end
end
