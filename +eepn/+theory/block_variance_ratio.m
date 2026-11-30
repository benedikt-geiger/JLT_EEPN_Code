function [variance_ratio, asymptote, mean_power] = block_variance_ratio(cfg, scheme, block_lengths)
%BLOCK_VARIANCE_RATIO Variance of the block-averaged EEPN distortion power relative to B = 1 (exact ACF).
%   [variance_ratio, asymptote, mean_power] = eepn.theory.block_variance_ratio(cfg, scheme, block_lengths)
%   returns, for each block length B (column), Var{sigma2bar_EEPN,l(B)}/Var{sigma2_EEPN,l}
%     = 1/B^2 sum_{|d|<B} (B - |d|) C(d)/C(0)   (paper eq. variance:block_averaged)
%   from the exact autocovariance C(d) (eepn.theory.exact_autocovariance), the long-block asymptote
%   gamma_0/(C(0)*B) with gamma_0 = sum_d C(d) (eq. variance:long_block), and E{sigma2_EEPN,l}.
%   scheme is a name of eepn.theory.compensation_order.

    [autocovariance, mean_power] = eepn.theory.exact_autocovariance(cfg, scheme);
    N = cfg.CD_memory;
    autocovariance = autocovariance(1:N).';         % C(0..N-1), row; C(d) = 0 for d >= N
    gamma_0 = autocovariance(1) + 2*sum(autocovariance(2:end));

    variance_ratio = zeros(numel(block_lengths), 1);
    asymptote = zeros(numel(block_lengths), 1);
    for k = 1:numel(block_lengths)
        B = block_lengths(k);
        d = 1:min(B-1, N-1);
        variance_ratio(k) = (B*autocovariance(1) + 2*sum((B - d).*autocovariance(d + 1)))/B^2/autocovariance(1);
        asymptote(k) = gamma_0/(autocovariance(1)*B);
    end
end
