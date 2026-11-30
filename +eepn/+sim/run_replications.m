function stacked = run_replications(replicate, num_replications, num_workers)
%RUN_REPLICATIONS Run independent replications (parfor) and stack their results.
%   stacked = eepn.sim.run_replications(replicate, num_replications, num_workers)
%   calls replicate(r) for r = 1..num_replications; replicate must seed its own random numbers
%   with r (e.g. rng(r)), so the result does not depend on the number of workers. Each call
%   returns a struct with the same numeric fields; stacked has these fields with the replications
%   along a new first dimension, e.g. a [G x S] field becomes [num_replications x G x S].
%   num_workers = 0 runs on the client; num_workers > 0 starts (or reuses) a local process pool,
%   capped at the worker limit of the local 'Processes' cluster profile.

    if num_workers > 0
        num_workers = min(num_workers, parcluster('Processes').NumWorkers);
        pool = gcp('nocreate');
        if ~isempty(pool) && pool.NumWorkers ~= num_workers
            delete(pool);
            pool = [];
        end
        if isempty(pool)
            parpool('Processes', num_workers);
        end
    end

    % parfor workers cannot print to the client console, so they report to a DataQueue.
    queue = parallel.pool.DataQueue;
    timer = tic;
    afterEach(queue, @(r) fprintf('Replication %d/%d done (%.0f s elapsed)\n', r, num_replications, toc(timer)));

    results = cell(num_replications, 1);
    parfor (r = 1:num_replications, num_workers)
        results{r} = feval(replicate, r);   % parfor does not allow calling a function handle directly
        send(queue, r);
    end

    for field = fieldnames(results{1}).'
        name = field{1};
        per_run = cellfun(@(result) result.(name), results, 'UniformOutput', false);
        run_dim = ndims(per_run{1}) + 1;
        stacked.(name) = permute(cat(run_dim, per_run{:}), [run_dim, 1:run_dim-1]);
    end
end
