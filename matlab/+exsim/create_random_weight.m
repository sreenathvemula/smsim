function sw = create_random_weight(rng, nl, nw)
%CREATE_RANDOM_WEIGHT  Random slip weights, an nl by nw single matrix. Ports createRandomWeight.
%   Draws ran1 for i = 1:nl (outer) and j = 1:nw (inner); a draw of 0 becomes 0.001. rng is a smsim.Rng, or any
%   object with a ran1 method.
sw = zeros(nl, nw, 'single');
for i = 1:nl
    for j = 1:nw
        v = rng.ran1();
        if v <= 0, sw(i, j) = single(0.001); else, sw(i, j) = v; end
    end
end
end
