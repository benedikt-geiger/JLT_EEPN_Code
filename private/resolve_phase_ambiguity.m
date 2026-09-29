function phase_est = resolve_phase_ambiguity(Rx_symbols, Tx_symbols, phase_est)
%RESOLVE_PHASE_AMBIGUITY Resolve the pi/2 rotational ambiguity of blind
%QAM phase recovery against a known reference.
%   Blind feedforward carrier phase recovery for square QAM (e.g. blind
%   phase search, see blind_phase_search.m) can only estimate the LO
%   phase modulo pi/2: a pi/2 constellation rotation is indistinguishable
%   from the true phase without either differential encoding or a known
%   reference, since square QAM is itself pi/2-rotation symmetric.
%
%   This picks, once per call, whichever of the four candidate offsets
%   {0, pi/2, pi, 3*pi/2} minimizes the total squared error between the
%   derotated Rx_symbols and the known Tx_symbols, and adds it to every
%   sample of phase_est.
%
%   In a real receiver this ambiguity is normally resolved with
%   differential encoding or a short training sequence, not with the full
%   data sequence; here it is resolved once against all of Tx_symbols
%   purely so that simulated blind-mode error power is directly
%   comparable to the other CPR modes. Tx_symbols is not used to track
%   the phase itself, only to fix this single residual constant offset.

    Rx_symbols = Rx_symbols(:);
    Tx_symbols = Tx_symbols(:);
    phase_est = phase_est(:);

    offsets = (0:3)*(pi/2);
    error_energy = zeros(size(offsets));
    for k = 1:numel(offsets)
        Rx_candidate = Rx_symbols .* exp(-1j*(phase_est + offsets(k)));
        error_energy(k) = sum(abs(Rx_candidate - Tx_symbols).^2);
    end
    [~, k_min] = min(error_energy);

    phase_est = phase_est + offsets(k_min);
end
