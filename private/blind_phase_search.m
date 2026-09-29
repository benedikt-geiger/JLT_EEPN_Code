function phase_est = blind_phase_search(Rx_symbols, cfg)
%BLIND_PHASE_SEARCH Feedforward blind phase search (BPS) carrier phase estimate.
%   Implements the algorithm of T. Pfau, S. Hoffmann and R. Noe,
%   "Hardware-Efficient Coherent Digital Receiver Concept With
%   Feedforward Carrier Recovery for M-QAM Constellations," Journal of
%   Lightwave Technology, vol. 27, no. 8, pp. 989-999, Apr. 2009.
%
%   Rx_symbols is a symbol-rate column vector. cfg.mod_order sets the QAM
%   constellation (assumed square, with 4-fold rotational symmetry, as
%   used throughout this codebase). cfg.CPR_BPS_num_test_phases sets the
%   number of trial phase angles B, spread over one full symmetry period
%   [0, pi/2). cfg.CPR_window_length sets the block length over which the
%   squared distance to the nearest constellation point is summed for
%   each trial angle before the minimizing angle is picked per symbol.
%
%   phase_est is a column vector, one phase estimate per symbol, unwrapped
%   across the pi/2 constellation symmetry to avoid cycle slips at the
%   trial-angle boundaries.

    Rx_symbols = Rx_symbols(:);
    N_sym = length(Rx_symbols);

    symmetry_order = 4;   % square QAM: pi/2 rotational symmetry
    B = cfg.CPR_BPS_num_test_phases;
    test_phases = (0:B-1)*(2*pi/symmetry_order)/B;   % full [0, pi/2) period

    constellation = qammod((0:cfg.mod_order-1).', cfg.mod_order, 'UnitAveragePower', true);

    sum_error = zeros(N_sym, B);
    for b = 1:B
        rotated = Rx_symbols*exp(-1j*test_phases(b));
        distances_sq = abs(rotated - constellation.').^2;
        nearest_distance_sq = min(distances_sq, [], 2);
        sum_error(:, b) = movsum(nearest_distance_sq, cfg.CPR_window_length);
    end

    [~, b_min] = min(sum_error, [], 2);
    phase_raw = test_phases(b_min).';

    % Undo the symmetry-order wrapping (the standard BPS "unwrap" step)
    % to avoid cycle slips at trial-angle boundaries.
    phase_est = unwrap(symmetry_order*phase_raw)/symmetry_order;
end
