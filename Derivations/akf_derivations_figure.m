%AKF_DERIVATIONS_FIGURE Figure for akf_derivations.tex: autocorrelation
%function (AKF) of the instantaneous EEPN distortion power for LO phase
%compensation, CPR and order-m polynomial compensation.
%
%   All curves are evaluated with the exact discrete formulas of
%   akf_derivations.tex (Sec. 5-7) at the reference CD memory
%   N_CD = 8872 (compare_compensation_schemes.m). Left: raw AKF normalized
%   by its plateau, Phi(Delta)/mu^2 = 1 + C(Delta)/mu^2. Right: normalized
%   autocovariance rho(Delta) = C(Delta)/C(0). Both are plotted over
%   Delta/(N_CD+1); they depend neither on sigma_ph^2 nor, up to
%   O(1/N_CD^2), on N_CD.
%
%   Output: figures/akf_derivations.pdf next to this file.

N = 8872;                                    % CD memory N_CD (even)
Np = N + 1;                                  % number of window samples
lags = unique([0:2:200, round(linspace(0, 1.2*Np, 1201))]);
orders = [1 2 3 10];

curves = struct('label', {}, 'phi', {}, 'mu', {});
[phi, mu] = akf_LO(lags, N);
curves(end+1) = struct('label', 'LO-PC', 'phi', phi, 'mu', mu);
[phi, mu] = akf_CPR(lags, N);
curves(end+1) = struct('label', 'CPR ($m=0$)', 'phi', phi, 'mu', mu);
for m = orders
    [phi, mu] = akf_AF(lags, N, m);
    curves(end+1) = struct('label', sprintf('$m=%d$', m), 'phi', phi, 'mu', mu); %#ok<SAGROW>
end

fig = figure('Units', 'centimeters', 'Position', [2 2 17 6.8], 'Color', 'w');
tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
col = [0 0 0; lines(numel(curves) - 1)];
x = lags/Np;

ax1 = nexttile(tl); hold(ax1, 'on');
ax2 = nexttile(tl); hold(ax2, 'on');
for c = 1:numel(curves)
    C = curves(c).phi - curves(c).mu^2;
    plot(ax1, x, curves(c).phi/curves(c).mu^2, 'Color', col(c, :), 'LineWidth', 1.4);
    plot(ax2, x, C/C(1), 'Color', col(c, :), 'LineWidth', 1.4);
end
xlabel(ax1, '$\Delta/(N_{\mathrm{CD}}+1)$', 'Interpreter', 'latex');
ylabel(ax1, '$\Phi(\Delta)/\mu^2$', 'Interpreter', 'latex');
xlabel(ax2, '$\Delta/(N_{\mathrm{CD}}+1)$', 'Interpreter', 'latex');
ylabel(ax2, '$\rho(\Delta)=C(\Delta)/C(0)$', 'Interpreter', 'latex');
legend(ax2, {curves.label}, 'Interpreter', 'latex', 'Location', 'northeast');
for ax = [ax1 ax2]
    grid(ax, 'on'); box(ax, 'on'); xlim(ax, [0 1.2]);
    set(ax, 'TickLabelInterpreter', 'latex', 'FontSize', 9);
end
ylim(ax1, [1 1.85]); ylim(ax2, [0 1]);
title(ax1, '(a) Roh-AKF, auf das Plateau normiert', 'Interpreter', 'latex', 'FontSize', 9);
title(ax2, '(b) Normierte Autokovarianz', 'Interpreter', 'latex', 'FontSize', 9);

out_dir = fullfile(fileparts(mfilename('fullpath')), 'figures');
if ~exist(out_dir, 'dir')
    mkdir(out_dir);
end
exportgraphics(fig, fullfile(out_dir, 'akf_derivations.pdf'), 'ContentType', 'vector');

%% Local functions (sigma_ph^2 = 1; Phi scales with sigma_ph^4, mu with sigma_ph^2)
function [phi, mu] = akf_CPR(lags, N)
%AKF_CPR Exact discrete CPR AKF, akf_derivations.tex eq. (cpr_exact):
%   N'^4 S = R'(R'^2-1)[R'(2R'^2+7) + 12 D(R'^2+1) + 15 D^2 R']/180, R' = N'-D.
    Np = N + 1; D = abs(lags); R = max(Np - D, 1);
    S = R.*(R.^2 - 1).*(R.*(2*R.^2 + 7) + 12*D.*(R.^2 + 1) + 15*D.^2.*R)/180/Np^4;
    mu = N*(N+2)/(6*Np);
    phi = mu^2 + 2*S;
end

function [phi, mu] = akf_LO(lags, N)
%AKF_LO Exact discrete LO-PC AKF, akf_derivations.tex eq. (lo_exact).
    M = N/2; Np = N + 1; D = abs(lags);
    alpha = @(K) K.*(K+1).*(K.^2 + K + 1)/6;
    K = max(N - D, 0);
    T = K.*(K+1).^2.*(K+2)/12;               % M <= |Delta| <= N
    in1 = D <= M;
    T(in1) = alpha(M - D(in1)) + alpha(M) - D(in1).^2.*(D(in1).^2 - 1)/12;
    mu = M*(M+1)/Np;
    phi = mu^2 + 2*T/Np^2;
end

function [phi, mu] = akf_AF(lags, N, m)
%AKF_AF Exact discrete AKF for order-m compensation, akf_derivations.tex
%   Sec. 7: A^(m) = A_CPR - W W', w_r = D' p_r/sqrt(N'), p_r orthonormal
%   discrete polynomials; overlap sum in O(N m) operations per lag.
    Np = N + 1;
    t = 2*(0:N).'/N - 1;
    P = zeros(Np, m+1); P(:, 1) = 1; P(:, 2) = t;
    for r = 2:m                              % Legendre recursion: well-conditioned basis
        P(:, r+1) = ((2*r-1)*t.*P(:, r) - (r-1)*P(:, r-1))/r;
    end
    [Q, ~] = qr(P, 0);
    W = cumsum(Q(:, 2:end), 1);
    W = W(1:N, :)/sqrt(Np);
    [phi0, mu0] = akf_CPR(lags, N);
    mu = mu0 - sum(W(:).^2);
    rc = @(x) flipud(cumsum(flipud(x)));
    phi = zeros(size(lags));
    for k = 1:numel(lags)
        D = abs(lags(k)); Mp = N - D;
        if Mp <= 0
            phi(k) = mu^2;
            continue;
        end
        S0 = (phi0(k) - mu0^2)/2;
        U = W(1:Mp, :); V = W(D+1:N, :); idx = (1:Mp).';
        t1 = 0; t2 = 0;
        for r = 1:m
            x = V(:, r);                     % x' A_CPR(1:Mp, 1:Mp) x
            t1 = t1 + (Np*sum(rc(x).^2) - sum(idx.*x)^2)/Np^2;
            x = U(:, r);                     % x' A_CPR(D+1:N, D+1:N) x
            t2 = t2 + (Np*(sum(rc(x).^2) + D*sum(x)^2) - sum((idx + D).*x)^2)/Np^2;
        end
        phi(k) = mu^2 + 2*(S0 - t1 - t2 + norm(U.'*V, 'fro')^2);
    end
end
