function g = new_stream(p)
%NEW_STREAM  smsim.fast.GaussStream started from the seed of the params, as smsim.Rng(smsim.iseed_from_seed(p.seed)).
g = smsim.fast.GaussStream(smsim.iseed_from_seed(p.seed));
end
