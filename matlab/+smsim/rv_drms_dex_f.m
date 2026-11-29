function y = rv_drms_dex_f(per_dex, m, r, damp, bt, ynull, twopi)
%RV_DRMS_DEX_F  Drms/Dex at magnitude m and distance r (km, Rps), interpolating log Drms/Dex, in REAL arithmetic.
%   Ports drms_dex_f. Same as smsim.drms_dex_f, but every operation is single in the Fortran order (alog10 and 10.0**
%   from the C runtime), so the value equals the Fortran value bit for bit. bt is a table struct (smsim.read_bt12).
%   Out-of-range m or r, or a table cell with zero c1 and c2, gives ynull (default -9.99); for an out-of-range m or r
%   the Fortran screen message is printed. Returns a double that holds the single.
F = @single;
if nargin < 6 || isempty(ynull), ynull = -9.99; end
ynull = double(single(ynull));
if nargin < 7, c = smsim.constants(); twopi = c.TWOPI; end
[ok, j, k, logr] = smsim.rv_bt12_cell(m, r, bt, 'drms_dex_f');
if ~ok, y = ynull; return, end
if bt.c(1, j, k) == 0.0 && bt.c(2, j, k) == 0.0, y = ynull; return, end
jj = [j j + 1 j + 1 j];
kk = [k k k + 1 k + 1];
yy = zeros(1, 4, 'single');
for i = 1:4
    cc = F(bt.c(:, jj(i), kk(i)));
    yy(i) = smsim.log10f(smsim.rv_bt12osc_eval_eq(per_dex, damp, cc(1), cc(2), cc(3), cc(4), cc(5), cc(6), cc(7), twopi));
end
mj = F(bt.m(j)); mj1 = F(bt.m(j + 1)); lk = F(bt.logr(k)); lk1 = F(bt.logr(k + 1));
t = (F(m) - mj) / (mj1 - mj);
u = (logr - lk) / (lk1 - lk);
y_interp = (F(1.0) - t) * (F(1.0) - u) * yy(1) + t * (F(1.0) - u) * yy(2) + t * u * yy(3) + (F(1.0) - t) * u * yy(4);
y = double(smsim.powf(F(10.0), y_interp));
end
