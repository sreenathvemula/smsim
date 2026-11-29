function k = kappa_f(mag, p)
%KAPPA_F  Kappa (s): akappa + dkappadmag*(mag - amagkref). Ports kappa_f. Double arithmetic; p is a Params struct.
k = p.akappa + p.dkappadmag * (mag - p.amagkref);
end
