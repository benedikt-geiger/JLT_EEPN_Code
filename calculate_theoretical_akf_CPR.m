function akf = calculate_theoretical_akf_CPR(lags, cfg, method)
%CALCULATE_THEORETICAL_AKF_CPR Theoretical autocorrelation function (AKF)
%of the instantaneous EEPN distortion power after ideal CPR,
%   phi(D) = E{ sigma2_EEPN(l) * sigma2_EEPN(l+D) },
%with sigma2_EEPN(l) the local phase variance of the LO Wiener process
%over the CD-memory window of N+1 symbols (N = cfg.CD_memory), i.e. the
%process returned by calculate_EEPN_distortion_power_CPR.m. This is the
%raw (not mean-removed) AKF; its plateau for |D| >= N is mu^2 with
%mu = E{sigma2_EEPN} = sigma2*N*(N+2)/(6*(N+1)).
%   lags:   integer lags in symbols (any array shape; phi(-D) = phi(D)).
%   cfg:    needs cfg.CD_memory, cfg.linewidth, cfg.symbol_rate. The
%           Wiener increment variance at the symbol rate
%           sigma2 = 2*pi*linewidth/symbol_rate is used, as in
%           calculate_theoretical_moments.m (not cfg.sigma2_LO, which is
%           per oversampled sample).
%   method: 'closed_form' (default) -- KnowledgeDataBase/BachelorStudi/
%             HIWI.pdf, p. 8, which replaces the double sums by integrals
%             and N+1 by N (relative error O(1/N)):
%               phi/sigma^4 = N^2/36 + (N-|D|)^6/(18*N^4)
%                             - (N-|D|)^5/(5*N^3) + (N-|D|)^4/(6*N^2)
%             for |D| < N, and N^2/36 otherwise.
%           'exact' -- the same derivation without approximations: for
%             Gaussian i.i.d. increments (Isserlis' theorem)
%               phi/sigma^4 = (tr A)^2 + 2*sum_{i,j<=N-D} A_ij*A_{i+D,j+D}
%             with A_ij = ((N+1)*min(i,j) - i*j)/(N+1)^2 (HIWI.pdf p. 2)
%             and tr A = N*(N+2)/(6*(N+1)). The double sum is evaluated in
%             O(N) per lag: with P = (N+1)*C - u*u', C_ij = min(i,j),
%             u = 1..N and a = u(1:M)+D, M = N-D,
%               sum P_ij*P_{i+D,j+D} = (N+1)^2*sum(C.^2) + (N+1)^2*D*sum(C)
%                   - (N+1)*a'*C*a - (N+1)*u'*C*u - (N+1)*D*(sum u)^2
%                   + (sum u.*a)^2,
%             where x'*C*x = sum_k (sum_{i>=k} x_i)^2 and
%             sum(C.^p) = sum_m m^p*(2*(M-m)+1).
%   akf has the size of lags, in rad^4.

    if nargin < 3
        method = 'closed_form';
    end

    N = cfg.CD_memory;
    sigma2 = 2*pi*cfg.linewidth/cfg.symbol_rate;
    d = abs(lags);

    switch method
        case 'closed_form'
            r = max(N - d, 0);
            akf = sigma2^2 * (N^2/36 + r.^6/(18*N^4) - r.^5/(5*N^3) + r.^4/(6*N^2));

        case 'exact'
            akf = sigma2^2 * exact_akf_unit_variance(d, N);

        otherwise
            error('calculate_theoretical_akf_CPR:UnknownMethod', ...
                'Unknown method "%s" (use ''closed_form'' or ''exact'').', method);
    end
end

function phi = exact_akf_unit_variance(d, N)
%EXACT_AKF_UNIT_VARIANCE phi(D)/sigma^4 for unit increment variance.
    trA = N*(N+2)/(6*(N+1));
    phi = zeros(size(d));
    for n = 1:numel(d)
        M = N - d(n);
        if M <= 0
            S = 0;                      % windows share no increments
        else
            S = overlap_sum(d(n), M, N)/(N+1)^4;
        end
        phi(n) = trA^2 + 2*S;
    end
end

function s = overlap_sum(D, M, N)
%OVERLAP_SUM sum_{i,j<=M} P_ij*P_{i+D,j+D} with P = (N+1)^2*A.
    m = (1:M)';
    cnt = 2*(M - m) + 1;                % number of (i,j) with min(i,j) = m
    sumC = sum(m.*cnt);
    sumC2 = sum(m.^2.*cnt);
    u = m;
    a = m + D;
    quadC = @(x) sum(flipud(cumsum(flipud(x))).^2);     % x'*C*x
    s = (N+1)^2*sumC2 + (N+1)^2*D*sumC ...
        - (N+1)*quadC(a) - (N+1)*quadC(u) ...
        - (N+1)*D*sum(u)^2 + sum(u.*a)^2;
end
