function [i0, j0] = locate_hypocentre_randomly(rng, nl, nw)
%LOCATE_HYPOCENTRE_RANDOMLY  Random hypocentre (i0, j0), 1-based subfault numbers. Ports LocateHypocentreRandomly.
%   nint(ran1*nl), then nint(ran1*nw), each limited to 1 ... nl and 1 ... nw. rng (a smsim.Rng) advances by two draws.
i0 = exsim.nint(rng.ran1() * single(nl));
i0 = min(max(i0, 1), nl);
j0 = exsim.nint(rng.ran1() * single(nw));
j0 = min(max(j0, 1), nw);
end
