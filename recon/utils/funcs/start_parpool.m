function [] = start_parpool(pool_size)

    if ~exist('pool_size','var')
        pool_size = 20;
    end

    p = gcp('nocreate');

    if isempty(p)
        c           = parcluster('local');
        total_cores = c.NumWorkers;
        parpool(min(pool_size,ceil(total_cores/2)))
    end

end