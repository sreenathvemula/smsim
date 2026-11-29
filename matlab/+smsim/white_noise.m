function x = white_noise(rng, n, iran_type)
%WHITE_NOISE  n noise samples as a single column: unit-variance Gaussian (iran_type 0, gasdev) or ran1 - 0.5 (otherwise).
%   The noise loop of acc_ts. rng is a smsim.Rng; its state advances.
if iran_type == 0
    x = rng.gasdev_array(n);
else
    x = rng.ran1_array(n) - single(0.5);
end
end
