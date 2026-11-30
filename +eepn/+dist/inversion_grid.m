function [x, t, dx] = inversion_grid(x_start, x_end, num_points)
%INVERSION_GRID Matching power and frequency grids for the FFT inversion of a characteristic function.
%   [x, t, dx] = eepn.dist.inversion_grid(x_start, x_end, num_points) returns num_points
%   equidistant power values x (column, spacing dx, starting at x_start) and the frequency grid t
%   of eepn.dist.pdf_from_log_characteristic_function.

    dx = (x_end - x_start)/num_points;
    x = x_start + (0:num_points-1).'*dx;
    t = ((0:num_points-1).' - num_points/2)*(2*pi/(num_points*dx));
end
