function y = drms_dex_f(per_dex, m, r, damp, bt, ynull, twopi)
%DRMS_DEX_F  Drms/Dex at magnitude m and distance r (km, Rps), interpolating log Drms/Dex. Ports drms_dex_f.
%   bt is a table struct (smsim.read_bt12). Out-of-range m or r, or a table cell with zero c1 and c2, gives ynull
%   (default -9.99), as in Fortran; for an out-of-range m or r the Fortran screen message is printed. REAL arithmetic
%   in the Fortran order with alog10 and powers of the C runtime (smsim.rv_drms_dex_f). Returns a double that holds the single.
if nargin < 6 || isempty(ynull), ynull = -9.99; end
if nargin < 7, c = smsim.constants(); twopi = c.TWOPI; end
y = smsim.rv_drms_dex_f(per_dex, m, r, damp, bt, ynull, twopi);
end
