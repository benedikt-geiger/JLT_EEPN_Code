function psd = psd_on_fft_grid(autocovariance, nfft, T_sym)
%PSD_ON_FFT_GRID Two-sided PSD per Hz on the FFT grid nu = (0..nfft/2)/(nfft*T_sym).
%   psd = eepn.theory.psd_on_fft_grid(autocovariance, nfft, T_sym) gives the same DTFT as
%   eepn.theory.psd_from_autocovariance, evaluated by one FFT on the grid of a Welch estimate
%   with nfft points. autocovariance holds c(d) for d = 0..D (zero beyond), D < nfft/2.

    spectrum = fft([autocovariance(:); zeros(nfft - numel(autocovariance), 1)]);
    % c(0) + 2*sum_{d>=1} c(d)*cos(...) = 2*Re{sum_{d>=0} c(d)*exp(...)} - c(0)
    psd = T_sym*(2*real(spectrum(1:nfft/2+1)) - autocovariance(1));
end
