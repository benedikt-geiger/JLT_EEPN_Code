function pdf = pdf_from_log_characteristic_function(log_cf, t, x_start)
%PDF_FROM_LOG_CHARACTERISTIC_FUNCTION PDF by FFT inversion of the characteristic function.
%   pdf = eepn.dist.pdf_from_log_characteristic_function(log_cf, t, x_start) returns the PDF on
%   the power grid x of eepn.dist.inversion_grid, given log E{exp(j*t*X)} on its frequency grid t.
%   The log form lets the caller add the log characteristic functions of independent terms.

    num_points = numel(t);
    shifted_cf = exp(log_cf - 1i*t*x_start);
    % (-1)^n undoes the shift of t by num_points/2 bins.
    pdf = real((t(2) - t(1))/(2*pi)*((-1).^(0:num_points-1).').*fft(shifted_cf));
    % Aliasing and rounding leave small negative values far in the tails.
    pdf = max(pdf, 0);
end
