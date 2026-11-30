function q = percentile_across_runs(values, p)
%PERCENTILE_ACROSS_RUNS Column-wise p-th percentile over the rows (runs) of a matrix.
%   q = eepn.stats.percentile_across_runs(values, p) returns a column vector with one entry per
%   column of values. It interpolates linearly between the order statistics at rank
%   (p/100)*(R-1) + 1 for R rows; prctile uses a different rank rule, which matters for the
%   small number of bootstrap or replication rows used here.

    num_runs = size(values, 1);
    sorted = sort(values, 1);
    if num_runs == 1
        q = sorted(:);
        return
    end
    rank = (p/100)*(num_runs - 1) + 1;
    lower = min(max(floor(rank), 1), num_runs);
    upper = min(max(ceil(rank), 1), num_runs);
    weight_upper = rank - floor(rank);
    q = sorted(lower, :).*(1 - weight_upper) + sorted(upper, :).*weight_upper;
    q = q(:);
end
