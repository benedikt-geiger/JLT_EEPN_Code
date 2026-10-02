function [frac_mu, frac_var] = calculate_moment_fractions(orders)
%CALCULATE_MOMENT_FRACTIONS Exact fractions of the mean and variance of the
%instantaneous EEPN distortion power in the limit of a large CD memory.
%   [frac_mu, frac_var] = calculate_moment_fractions(orders) returns, for
%   every entry of orders, a row [numerator, denominator] (reduced) with
%     mu  / (sigma^2 N')   -> frac_mu(:, 1) ./ frac_mu(:, 2)
%     Var / (sigma^2 N')^2 -> frac_var(:, 1) ./ frac_var(:, 2)
%   where sigma^2 = 2*pi*linewidth/symbol_rate and N' = CD_memory + 1.
%   orders: -1 = LO phase cancellation, m >= 0 = polynomial order (0 = CPR).
%
%   m >= 0 (akf_derivations.tex, eq:mu_m, eq:var_m; 99_apdx_eigenvalues.tex):
%     mu  = (m+1) / (2 (2m+1)(2m+3))
%     Var = (2m^2+5m+4) / (4 (2m+1)^2 (2m+3)^2 (2m+5))
%   LO-PC: 1/4 and 1/24. The discrete values differ from these fractions by
%   O(1/N'^2) (see calculate_theoretical_moments_exact.m).

    orders = orders(:);
    frac_mu = zeros(numel(orders), 2);
    frac_var = zeros(numel(orders), 2);
    for k = 1:numel(orders)
        m = orders(k);
        if m < 0
            nm = 1;  dm = 4;
            nv = 1;  dv = 24;
        else
            nm = m + 1;  dm = 2*(2*m + 1)*(2*m + 3);
            nv = 2*m^2 + 5*m + 4;  dv = 4*(2*m + 1)^2*(2*m + 3)^2*(2*m + 5);
        end
        frac_mu(k, :) = [nm, dm]/gcd(nm, dm);
        frac_var(k, :) = [nv, dv]/gcd(nv, dv);
    end
end
