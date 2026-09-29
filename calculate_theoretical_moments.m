function [theory_mean, theory_var] = calculate_theoretical_moments(lambda, cfg)
%CALCULATE_THEORETICAL_MOMENTS Closed-form mean and variance of the
%instantaneous EEPN distortion power, modeled as a generalized
%chi-square distribution (weighted sum of independent central
%chi-square(1) variables) X = sum(lambda_k * Y_k^2), Y_k ~ N(0,1) i.i.d.:
%   E[X]   = sum(lambda_k)
%   Var[X] = 2*sum(lambda_k^2)
%(since E[Y_k^2] = Var[Y_k^2] = ... , Var[Y_k^2] = 2 for Y_k standard
%normal). See KnowledgeDataBase/BachelorStudi/HIWI.pdf, "Expected value
%and variance", for the derivation (there specific to CPR; the result
%applies unchanged to any eigenvalue set from
%calculate_theoretical_eigenvalues_CPR.m,
%calculate_theoretical_eigenvalues_LO_phase_cancellation.m or
%calculate_theoretical_eigenvalues_compensation.m).
%   lambda: unscaled eigenvalues of the quadratic form.

    sigma2_LO_symbol_rate = 2*pi*cfg.linewidth/cfg.symbol_rate;
    lambdas = lambda * sigma2_LO_symbol_rate;

    theory_mean = sum(lambdas);
    theory_var = 2*sum(lambdas.^2);
end
