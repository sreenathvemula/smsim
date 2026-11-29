function c = source_const(p)
%SOURCE_CONST  Spectral constant for a subfault distance of 1 km, prtitn*rtp*fs*1e-20/(4 pi rho beta**3), single.
%   The statement of computeStochasticWave. The factor 1e-20 converts the units of the moment and the distance.
F = @single;
c = F(F(p.prtitn) * F(p.rtp) * F(p.fs) * F(1.0e-20) / (F(4) * F(p.pi) * F(p.rho) * smsim.powf(F(p.beta), F(3))));
end
