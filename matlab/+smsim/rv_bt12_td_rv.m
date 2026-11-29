function y = rv_bt12_td_rv(m, r, table, bt, ynull)
%RV_BT12_TD_RV  TD/RV factor for PGA or PGV at m, r, bilinearly interpolated in M and log10 R, in REAL arithmetic.
%   Ports bt12_td_rv_for_pga_or_pgv_f. Same as smsim.bt12_td_rv_for_pga_or_pgv_f, but every operation is single in the
%   Fortran order (alog10 from the C runtime), so the value equals the Fortran value bit for bit. table is
%   bt.td_rv_pga or bt.td_rv_pgv, bt a table struct (smsim.read_bt12). Out-of-range M or R gives ynull (default -9.99);
%   a zero table cell prints the Fortran screen message and gives ynull. Returns a double that holds the single.
F = @single;
if nargin < 5 || isempty(ynull), ynull = -9.99; end
ynull = double(single(ynull));
[ok, j, k, logr] = smsim.rv_bt12_cell(m, r, bt, '');
if ~ok, y = ynull; return, end
if table(j, k) == 0.0
    fprintf('%s\n', smsim.ld_str(' For M, R, j, k, bt12_td_rv(j,k), bt12_td_rv_for_pga_or_pgv_f = '));
    fprintf('%s\n', smsim.ld_line(single(m), single(r), int32(j), int32(k), F(table(j, k)), single(ynull)));
    y = ynull;
    return
end
y1 = F(table(j, k)); y2 = F(table(j + 1, k)); y3 = F(table(j + 1, k + 1)); y4 = F(table(j, k + 1));
mj = F(bt.m(j)); mj1 = F(bt.m(j + 1)); lk = F(bt.logr(k)); lk1 = F(bt.logr(k + 1));
t = (F(m) - mj) / (mj1 - mj);
u = (logr - lk) / (lk1 - lk);
y = double((F(1.0) - t) * (F(1.0) - u) * y1 + t * (F(1.0) - u) * y2 + t * u * y3 + (F(1.0) - t) * u * y4);
end
