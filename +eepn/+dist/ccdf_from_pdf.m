function ccdf = ccdf_from_pdf(pdf, dx)
%CCDF_FROM_PDF CCDF Pr{X > x} on an equidistant grid with spacing dx, normalized to 1 at the start.
%   ccdf = eepn.dist.ccdf_from_pdf(pdf, dx)

    ccdf = flipud(cumsum(flipud(pdf)))*dx;
    ccdf = min(ccdf/ccdf(1), 1);
end
