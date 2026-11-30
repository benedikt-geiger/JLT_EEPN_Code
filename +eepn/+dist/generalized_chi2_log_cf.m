function log_cf = generalized_chi2_log_cf(weights, t)
%GENERALIZED_CHI2_LOG_CF Log characteristic function of sum_i weights(i)*chi2_1.
%   log_cf = eepn.dist.generalized_chi2_log_cf(weights, t) evaluates
%   log E{exp(j*t*X)} = -1/2 * sum_i log(1 - 2j*weights(i)*t) on the frequency grid t. With the
%   eigenvalues lambda_i as weights, X is the EEPN distortion power in units of sigma_ph^2.

    log_cf = zeros(size(t));
    for i = 1:numel(weights)
        log_cf = log_cf - 0.5*log(1 - 2i*weights(i)*t);
    end
end
