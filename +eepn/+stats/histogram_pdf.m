function [bin_centers, pdf] = histogram_pdf(samples, bin_width)
%HISTOGRAM_PDF Empirical PDF of samples on bins of a given width, aligned to multiples of the width.
%   [bin_centers, pdf] = eepn.stats.histogram_pdf(samples, bin_width) returns row vectors; bins
%   without samples have pdf = 0.

    edges = floor(min(samples)/bin_width)*bin_width : bin_width : max(samples) + bin_width;
    [pdf, edges] = histcounts(samples, edges, 'Normalization', 'pdf');
    bin_centers = (edges(1:end-1) + edges(2:end))/2;
end
