function psd = log_binned_welch_psd(sequence, window, overlap, nfft, R_sym, tau_CD, bin_edges, bin_centers)
%LOG_BINNED_WELCH_PSD Welch PSD per Hz averaged in logarithmic bins of nu*tau_CD.
%   psd = eepn.stats.log_binned_welch_psd(sequence, window, overlap, nfft, R_sym, tau_CD, bin_edges, bin_centers)
%   estimates the two-sided PSD of a real symbol-rate sequence with pwelch, folds the
%   positive and negative frequencies into their mean, and averages it over the bins
%   [bin_edges(i), bin_edges(i+1)) of the normalized temporal frequency nu*tau_CD. Bins without
%   a Welch frequency (at low nu, for short sequences) are interpolated log-log from their
%   neighbours. Returns a column vector, one value per bin.

    [two_sided_psd, nu] = pwelch(sequence, window, overlap, nfft, R_sym, 'centered');
    nu = nu(:);
    two_sided_psd = two_sided_psd(:);

    positive = nu > 0;
    positive_psd = two_sided_psd(positive);
    negative_psd = flipud(two_sided_psd(nu < 0));
    num_folded = min(numel(positive_psd), numel(negative_psd));
    folded_psd = (positive_psd(1:num_folded) + negative_psd(1:num_folded))/2;
    nu_normalized = nu(positive);
    nu_normalized = nu_normalized(1:num_folded)*tau_CD;

    num_bins = numel(bin_centers);
    psd = nan(1, num_bins);
    for i = 1:num_bins
        in_bin = nu_normalized >= bin_edges(i) & nu_normalized < bin_edges(i+1);
        if any(in_bin)
            psd(i) = mean(folded_psd(in_bin));
        end
    end
    filled = ~isnan(psd);
    psd(~filled) = exp(interp1(log(bin_centers(filled)), log(psd(filled)), log(bin_centers(~filled)), 'linear', 'extrap'));
    psd = psd(:);
end
