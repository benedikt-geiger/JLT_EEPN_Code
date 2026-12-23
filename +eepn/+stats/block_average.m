function block_means = block_average(samples, B, stride)
%BLOCK_AVERAGE Means of blocks of B consecutive samples (column).
%   block_means = eepn.stats.block_average(samples, B) uses non-overlapping blocks and drops the
%   incomplete last block.
%   block_means = eepn.stats.block_average(samples, B, stride) uses sliding blocks that start every
%   stride samples; for stride < B they overlap, which gives more (correlated) blocks per run.

    if nargin < 3
        num_blocks = floor(numel(samples)/B);
        block_means = mean(reshape(samples(1:num_blocks*B), B, num_blocks), 1).';
        return
    end
    cumulative_sum = [0; cumsum(samples(:))];
    first = (1:stride:numel(samples)-B+1).';
    block_means = (cumulative_sum(first + B) - cumulative_sum(first))/B;
end
