function psd = psd_from_autocovariance(autocovariance, nu, T_sym)
%PSD_FROM_AUTOCOVARIANCE Two-sided PSD per Hz of a sequence with finite autocovariance.
%   psd = eepn.theory.psd_from_autocovariance(autocovariance, nu, T_sym) evaluates the DTFT
%   S(nu) = T_sym*(c(0) + 2*sum_{d>=1} c(d)*cos(2*pi*nu*T_sym*d)) at the temporal frequencies nu
%   (Hz). autocovariance holds c(d) for d = 0..D (zero beyond); T_sym is the symbol period.
%   Returns a column vector, one value per frequency.

    nu = nu(:);
    lags = 1:numel(autocovariance)-1;
    tail = autocovariance(2:end);
    psd = zeros(size(nu));
    % Chunks bound the size of the nu x lags cosine matrix.
    chunk_size = 500;
    for first = 1:chunk_size:numel(nu)
        chunk = first:min(first + chunk_size - 1, numel(nu));
        psd(chunk) = T_sym*(autocovariance(1) + 2*cos(2*pi*nu(chunk)*T_sym*lags)*tail(:));
    end
end
