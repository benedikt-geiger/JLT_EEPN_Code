function [symbols, probabilities, shaping_parameter] = shaped_qam_symbols(mod_order, entropy_bits, num_symbols)
%SHAPED_QAM_SYMBOLS Probabilistically shaped square QAM symbols (Maxwell-Boltzmann), unit mean power.
%   [symbols, probabilities, shaping_parameter] = eepn.sim.shaped_qam_symbols(mod_order, entropy_bits, num_symbols)
%   draws num_symbols i.i.d. symbols (column) with the probabilities p_k ~ exp(-nu*|c_k|^2) of the
%   constellation points c_k, where the shaping parameter nu sets the entropy to entropy_bits per
%   2D symbol. probabilities lists p_k in the order of qammod. Uses the global random stream.

    constellation = qammod((0:mod_order-1).', mod_order);
    maxwell_boltzmann = @(nu) exp(-nu*abs(constellation).^2)/sum(exp(-nu*abs(constellation).^2));
    entropy = @(p) -sum(p.*log2(p));
    shaping_parameter = fzero(@(nu) entropy(maxwell_boltzmann(nu)) - entropy_bits, [0 1]);
    probabilities = maxwell_boltzmann(shaping_parameter);
    constellation = constellation/sqrt(sum(probabilities.*abs(constellation).^2));
    symbols = constellation(discretize(rand(num_symbols, 1), [0; cumsum(probabilities)]));
end
