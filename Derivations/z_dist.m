function T = z_dist(nwin, ndraw, Qt)
%Z_DIST Read-only: distribution of Z = |e|^2/sigma2 = |sum_q x_q u(q)|^2 for
%   CPR (Terrestrial, model) with Gaussian, QPSK and 16QAM symbols, compared
%   with Exp(1) = chi2_2/2 and with chi2_n/n (Gamma, n fitted to E{Z^2}).
    Ncd = 7309; M = (Ncd-1)/2; s2ph = 2*pi*115e3/130e9;
    qv = [0:M, -M:-1].'; keep = abs(qv) <= Qt; ph = exp(1j*2*pi*M*qv(keep)/Ncd); nq = nnz(keep);
    mods = {'Gauss', 4, 16}; t = [2 4 6 8 10];
    T = table();
    for m = 1:3
        rng(7300 + m);
        Z = zeros(nwin, ndraw);
        for n = 1:nwin
            w = cumsum(sqrt(s2ph)*randn(Ncd,1)); w = w - mean(w);
            F = fft(w)/Ncd; s2 = sum(abs(F).^2);
            u = F(keep).*ph/sqrt(s2);
            if ischar(mods{m})
                X = (randn(ndraw, nq) + 1j*randn(ndraw, nq))/sqrt(2);
            else
                k = sqrt(mods{m}); lv = (-(k-1):2:(k-1)).'; lv = lv/sqrt(2*mean(lv.^2));
                X = lv(randi(k, ndraw, nq)) + 1j*lv(randi(k, ndraw, nq));
            end
            Z(n,:) = abs(X*u).^2.';
        end
        Z = Z(:);
        EZ2 = mean(Z.^2); nu = 2/(EZ2 - 1);              % chi2_nu/nu has E{Z^2} = 1 + 2/nu
        name = string(mods{m}); if ~ischar(mods{m}), name = sprintf('%dQAM', mods{m}); end
        T = [T; table(string(name), mean(Z), EZ2, nu, mean(Z > t, 1), exp(-t), ...
            gammainc(t*nu/2, nu/2, 'upper'), quantile(Z, 1-1e-4), ...
            'VariableNames', {'symbols','mean_Z','E_Z2','nu_fit','P_sim','P_exp','P_chi2nu','q_1e-4'})]; %#ok<AGROW>
    end
    disp(['t = ' mat2str(t)]);
end
