function ccdf = compound_error_power_ccdf(z, lambda, mean_power, cfg)
%COMPOUND_ERROR_POWER_CCDF CCDF of the instantaneous EEPN error power |e_l|^2 (compound model).
%   ccdf = eepn.dist.compound_error_power_ccdf(z, lambda, mean_power, cfg) returns
%   Pr{|e_l|^2 > z*mean_power} = E{exp(-z*mean_power/S)}, i.e. an exponential distribution whose
%   mean S = sigma2_EEPN,l is itself generalized chi-square with the eigenvalues lambda.
%   mean_power is E{sigma2_EEPN,l}; cfg is passed on to calculate_theoretical_ccdf.

    % Integration by parts: E{exp(-x/S)} = 1 - int_0^inf F_S(s) x/s^2 exp(-x/s) ds, evaluated on a
    % logarithmic grid in s with F_S from the saddlepoint CCDF.
    s = mean_power*logspace(-3, log10(30), 600);
    cdf_S = zeros(size(s));
    for k = 1:numel(s)
        cdf_S(k) = 1 - eepn.dist.distortion_power_ccdf(s(k), lambda, cfg);
        if isnan(cdf_S(k))
            % The saddlepoint approximation fails only far in the tails, where F_S is 0 or 1.
            cdf_S(k) = double(k > numel(s)/2);
        end
    end
    cdf_S = min(max(cdf_S, 0), 1);

    ccdf = zeros(size(z));
    for k = 1:numel(z)
        x = z(k)*mean_power;
        integrand = cdf_S.*(x./s).*exp(-x./s);   % in d(log s)
        % Beyond s(end), F_S = 1 contributes 1 - exp(-x/s(end)).
        ccdf(k) = 1 - trapz(log(s), integrand) - (1 - exp(-x/s(end)));
    end
    ccdf(z <= 0) = 1;
end
