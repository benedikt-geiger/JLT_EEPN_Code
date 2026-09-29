function [h_line, h_band] = plot_ccdf_with_ci(samples_per_replication, varargin)
%PLOT_CCDF_WITH_CI Plot a CCDF with a confidence band from independent runs.
%   Plots, on the current axes (intended to be log-scaled via 'YScale',
%   'log'), the pooled empirical CCDF of all replications concatenated
%   (the point estimate, using every available sample) together with a
%   shaded percentile band computed from the per-replication CCDF curves
%   evaluated on a common threshold grid. Because each entry of
%   samples_per_replication comes from an independent random seed (see
%   run_independent_replications.m), this band reflects genuine
%   run-to-run variability -- unlike resampling/bootstrapping a single
%   autocorrelated run, which would not fix the underlying overlapping-
%   window dependence.
%
%   [h_line, h_band] = PLOT_CCDF_WITH_CI(samples_per_replication, ...)
%
%   samples_per_replication is a 1xM (or Mx1) cell array; each entry is a
%   numeric vector of one replication's (already discard-trimmed) samples
%   for one curve (e.g. rep.sigma_model, or rep.sigma_sim(:,m), from
%   run_independent_replications.m).
%
%   Name-value options:
%     'NumGridPoints' - points in the log-spaced threshold grid (default 200)
%     'Percentiles'   - [low high] percentile band (default [5 95])
%     'LineSpec'      - line style/marker passed to semilogy, e.g. '--'
%                       (default '-'); does not set color, use 'Color' for that
%     'Color'         - RGB triplet for both line and band; default: the
%                       axes' next color-order entry (auto-cycled)
%     'FaceAlpha'     - band transparency (default 0.2)
%
%   h_line is the line handle for the central (pooled) curve. h_band is
%   the patch handle for the confidence band, or [] if fewer than 2
%   replications were given (no band can be computed) or the band is
%   entirely outside the plottable (>0) range.
%
%   Wherever the band collapses to zero (no/too few replications still
%   have samples that deep), that part of the band is simply not drawn --
%   a log-scale axis cannot show zero, and this is exactly the point past
%   which the tail estimate is not statistically supported.

    p = inputParser;
    addParameter(p, 'NumGridPoints', 200);
    addParameter(p, 'Percentiles', [5 95]);
    addParameter(p, 'LineSpec', '-');
    addParameter(p, 'Color', []);
    addParameter(p, 'FaceAlpha', 0.2);
    parse(p, varargin{:});
    opt = p.Results;

    samples_per_replication = samples_per_replication(:).';
    M = numel(samples_per_replication);

    pooled = vertcat(samples_per_replication{:});
    pooled = pooled(:);

    t_min = min(pooled(pooled > 0));
    t_max = max(pooled);
    t_grid = logspace(log10(t_min), log10(t_max), opt.NumGridPoints).';

    ax = gca;
    hold(ax, 'on');

    if isempty(opt.Color)
        co = get(ax, 'ColorOrder');
        idx = get(ax, 'ColorOrderIndex');
        opt.Color = co(mod(idx-1, size(co, 1)) + 1, :);
        set(ax, 'ColorOrderIndex', idx + 1);
    end

    h_band = [];
    if M >= 2
        ccdf_matrix = zeros(M, numel(t_grid));
        for r = 1:M
            ccdf_matrix(r, :) = local_ccdf(samples_per_replication{r}, t_grid);
        end
        lo = local_percentile(ccdf_matrix, opt.Percentiles(1));
        hi = local_percentile(ccdf_matrix, opt.Percentiles(2));

        valid = lo > 0 & hi > 0;
        if any(valid)
            h_band = patch(ax, [t_grid(valid); flipud(t_grid(valid))], ...
                [hi(valid); flipud(lo(valid))], opt.Color, ...
                'FaceAlpha', opt.FaceAlpha, 'EdgeColor', 'none', ...
                'HandleVisibility', 'off');
        end
    end

    ccdf_pooled = local_ccdf(pooled, t_grid);
    valid_line = ccdf_pooled > 0;
    h_line = semilogy(ax, t_grid(valid_line), ccdf_pooled(valid_line), opt.LineSpec, ...
        'Color', opt.Color, 'LineWidth', 2);
end

function c = local_ccdf(samples, t_grid)
%LOCAL_CCDF Empirical CCDF P(X > t) of `samples`, evaluated at `t_grid`.
%   Implemented via sort + step-function interpolation (no ecdf/prctile),
%   so this file has no Statistics and Machine Learning Toolbox dependency.
    s = sort(samples(:));
    n = numel(s);

    [s_unique, ia] = unique(s, 'last');   % ia(k) = cumulative count of s <= s_unique(k)
    counts = interp1(s_unique, ia, t_grid, 'previous', 'extrap');
    counts(t_grid < s_unique(1)) = 0;
    counts(t_grid >= s_unique(end)) = n;

    c = 1 - counts/n;
end

function q = local_percentile(matrix, p)
%LOCAL_PERCENTILE Column-wise percentile across rows (replications), via
%   linear interpolation between order statistics (matches the common
%   MATLAB/NumPy default convention), without requiring prctile.
    Mrows = size(matrix, 1);
    s = sort(matrix, 1);
    if Mrows == 1
        q = s(:);
        return;
    end
    rank = (p/100)*(Mrows-1) + 1;   % 1-based fractional rank
    lo_idx = min(max(floor(rank), 1), Mrows);
    hi_idx = min(max(ceil(rank), 1), Mrows);
    frac = rank - floor(rank);
    q = s(lo_idx, :).*(1-frac) + s(hi_idx, :).*frac;
    q = q(:);
end
