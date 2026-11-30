function [bin_centers, averages] = log_bin_average(x, values, bin_edges)
%LOG_BIN_AVERAGE Average of a densely sampled curve over logarithmic bins of x.
%   [bin_centers, averages] = eepn.stats.log_bin_average(x, values, bin_edges) averages the rows of
%   values (one row per entry of x, one column per curve) over [bin_edges(b), bin_edges(b+1)).
%   bin_centers are the geometric bin centres (column); bins without any x are dropped. Used to
%   smooth Welch estimates and theory curves on the same frequency bins.

    bin_centers = sqrt(bin_edges(1:end-1).*bin_edges(2:end)).';
    averages = nan(numel(bin_centers), size(values, 2));
    for b = 1:numel(bin_centers)
        in_bin = x >= bin_edges(b) & x < bin_edges(b+1);
        if any(in_bin)
            averages(b, :) = mean(values(in_bin, :), 1);
        end
    end
    occupied = any(~isnan(averages), 2);
    bin_centers = bin_centers(occupied);
    averages = averages(occupied, :);
end
