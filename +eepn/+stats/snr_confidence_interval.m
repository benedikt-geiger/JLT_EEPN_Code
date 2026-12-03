function [snr_dB, snr_low_dB, snr_high_dB] = snr_confidence_interval(error_power, run_dim)
%SNR_CONFIDENCE_INTERVAL SNR of the mean error power over independent runs, with a 95 % confidence interval.
%   [snr_dB, snr_low_dB, snr_high_dB] = eepn.stats.snr_confidence_interval(error_power, run_dim)
%   error_power  mean error power of each independent run (linear), runs along dimension run_dim
%   snr_dB       -10*log10 of the mean over the runs
%   snr_low_dB, snr_high_dB  SNR at the upper and lower end of the Student-t 95 % interval of the mean
%                error power (computed in linear power, then converted); with one run both equal snr_dB.
%   A lower interval end at or below zero power gives snr_high_dB = Inf.

    num_runs = size(error_power, run_dim);
    mean_power = mean(error_power, run_dim);
    snr_dB = -10*log10(mean_power);
    if num_runs < 2
        snr_low_dB = snr_dB;
        snr_high_dB = snr_dB;
        return
    end
    half_width = tinv(0.975, num_runs - 1)*std(error_power, 0, run_dim)/sqrt(num_runs);
    snr_low_dB = -10*log10(mean_power + half_width);
    snr_high_dB = -10*log10(max(mean_power - half_width, 0));
end
