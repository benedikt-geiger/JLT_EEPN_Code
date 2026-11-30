function block_means = block_average(samples, B)
%BLOCK_AVERAGE Means of non-overlapping blocks of B consecutive samples (column).
%   block_means = eepn.stats.block_average(samples, B) drops the incomplete last block.

    num_blocks = floor(numel(samples)/B);
    block_means = mean(reshape(samples(1:num_blocks*B), B, num_blocks), 1).';
end
