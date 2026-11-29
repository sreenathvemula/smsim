function m = rv_moments_gm(run, fup, idva)
%RV_MOMENTS_GM  The moments [m0 m1 m2 m4] of the ground displacement (idva 0), velocity (1) or acceleration (2) at one
%   magnitude and distance, on the fine nodes of smsim.rv_base_grid (the same quadrature as smsim.rv_moments_fast uses for
%   iaorins 1). NaN where fup is not positive and finite or an integral is not finite.
m = NaN(1, 4);
if ~(isfinite(fup) && fup > 0), return, end
cache = smsim.rv_base_grid(run, fup);
m = 2 * (cache.Wf.' * (cache.b2f .* cache.om2f .^ idva)).';
if ~all(isfinite(m)), m(:) = NaN; end
end
