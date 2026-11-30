function [psd, variance] = fdpe_component_welch_psd(cfg, basis, orders, num_runs, num_symbols, welch_window, nfft)
%FDPE_COMPONENT_WELCH_PSD Welch PSD of the FDPE components b_{l,p} from simulated LO phase paths.
%   [psd, variance] = eepn.sim.fdpe_component_welch_psd(cfg, basis, orders, num_runs, num_symbols, welch_window, nfft)
%   draws num_runs Wiener LO phase paths of num_symbols symbols (cfg.sigma2_LO at the oversampled
%   rate, global random stream), filters the symbol-rate phase with psi_p of each order p (column
%   p+1 of basis), discards 2*N symbols at both ends, and averages over the runs the two-sided Welch
%   PSD per Hz (window welch_window, 50 % overlap, nfft points; frequencies (0..nfft/2)*R_sym/nfft)
%   and the variance of each component. psd is [(nfft/2+1) x order], variance [1 x order].

    N_CD = size(basis, 1);
    discard = 2*(N_CD - 1);
    segment_length = numel(welch_window);
    psd = zeros(nfft/2 + 1, numel(orders));
    variance = zeros(1, numel(orders));
    for r = 1:num_runs
        Rx_phi = cumsum(sqrt(cfg.sigma2_LO)*randn(num_symbols*cfg.oversampling_factor, 1)) + 2*pi*rand(1);
        phase = Rx_phi(1:cfg.oversampling_factor:end);
        for i = 1:numel(orders)
            component = fftfilt(flipud(basis(:, orders(i) + 1))/sqrt(N_CD), phase);
            component = component(N_CD+discard:end-discard);
            variance(i) = variance(i) + var(component)/num_runs;
            two_sided = pwelch(component - mean(component), welch_window, segment_length/2, nfft, cfg.symbol_rate, 'twosided');
            psd(:, i) = psd(:, i) + two_sided(1:nfft/2+1)/num_runs;
        end
    end
end
