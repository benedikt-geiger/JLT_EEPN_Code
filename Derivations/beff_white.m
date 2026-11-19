function out = beff_white(data_dir, nw, D)
%BEFF_WHITE Read-only. White part J(dl) = X(dl) + (kappa-2) Y(dl), dl = 0..D,
%   from the kernel G for LO-PC, CPR and TR (Terrestrial, model), and the
%   equivalent AWGN block length of the measured block error power,
%     1/Beff_meas(B) = 1/Beff(B) + Var{wbar(B)}/E^2,
%     Var{wbar(B)} = (1/B) sum_{|dl|<B} (1-|dl|/B) J(dl),
%   on the B grid of the paper's CSVs (data_dir). Writes nothing.
    rng(9001);
    Ncd = 7309; M = (Ncd-1)/2; s2ph = 2*pi*115e3/130e9;
    u = (-M:M).'/Ncd;
    names = {'LOPC', 'CPR', 'TR'};
    for c = 1:3
        X = zeros(D+1,1); Y = X; S2 = zeros(nw,1);
        Q = []; if c == 3, [Q, ~] = qr(u.^(0:1), 0); end
        res = @(w) resid(w, c, M, Q);
        for n = 1:nw
            phi = cumsum(sqrt(s2ph)*randn(Ncd+D, 1));
            G0 = fft(res(phi(1:Ncd)))/Ncd; a0 = abs(G0).^2; S2(n) = sum(a0);
            for d = 0:D
                Gd = circshift(fft(res(phi(1+d:Ncd+d)))/Ncd, -d);
                X(d+1) = X(d+1) + abs(sum(G0.*conj(Gd)))^2;
                Y(d+1) = Y(d+1) + sum(a0.*abs(Gd).^2);
            end
        end
        E2 = mean(S2)^2;
        out.(names{c}).Xn = X/nw/E2; out.(names{c}).Yn = Y/nw/E2;   % normalized by E^2
        out.(names{c}).R0n = mean(S2.^2)/E2; out.(names{c}).C0n = var(S2)/E2;
        T = readtable(fullfile(data_dir, [names{c} '_effective_blocklength.csv']));
        out.(names{c}).B = T.L; out.(names{c}).eta = T.L_over_NCD; out.(names{c}).Beff = T.Beff;
        for kap = [1 1.32]
            Jn = out.(names{c}).Xn + (kap-2)*out.(names{c}).Yn;      % J(dl)/E^2
            vw = zeros(height(T),1);
            for i = 1:height(T)
                B = T.L(i); d = 1:min(B-1, D);
                vw(i) = (Jn(1) + 2*sum((1 - d/B).*Jn(d+1).'))/B;
            end
            f = sprintf('Beff_meas_k%03d', round(100*kap));
            out.(names{c}).(f) = 1./(1./T.Beff + vw);
        end
        Jn = out.(names{c}).Xn + (1.32-2)*out.(names{c}).Yn;
        fprintf('%5s: R0/E2=%.3f C0/E2=%.3f J0/E2=%.3f sumJ/E2=%.3f J(D)/E2=%.1e (16QAM)\n', names{c}, ...
            out.(names{c}).R0n, out.(names{c}).C0n, Jn(1), Jn(1)+2*sum(Jn(2:end)), Jn(end));
    end
end

function r = resid(w, c, M, Q)
    switch c
        case 1, r = w - w(M+1);          % LO-PC: subtract the center phase
        case 2, r = w - mean(w);         % CPR
        case 3, r = w - Q*(Q'*w);        % TR: remove the LS fit of order 1
    end
end
