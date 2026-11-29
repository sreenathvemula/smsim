function m = mean(work, nstart, nstop)
%MEAN  Mean of work(nstart:nstop) with the sum in single precision in index order (1-based). Ports mean.
%   Returns a double that holds the single result. Call it as smsim.mean.
cs = cumsum(single(work(nstart:nstop)));
m = double(cs(end) / single(nstop - nstart + 1));
end
