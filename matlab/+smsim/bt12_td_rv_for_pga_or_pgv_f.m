function y = bt12_td_rv_for_pga_or_pgv_f(m, r, table, bt, ynull)
%BT12_TD_RV_FOR_PGA_OR_PGV_F  TD/RV factor for PGA or PGV at m, r, bilinearly interpolated in M and log10 R.
%   table is bt.td_rv_pga or bt.td_rv_pgv, bt a table struct (smsim.read_bt12). Out-of-range M or R gives ynull
%   (default -9.99); a zero table cell prints the Fortran screen message and gives ynull. REAL arithmetic in the
%   Fortran order with alog10 of the C runtime (smsim.rv_bt12_td_rv). Returns a double that holds the single.
%   Ports bt12_td_rv_for_pga_or_pgv_f.
if nargin < 5 || isempty(ynull), ynull = -9.99; end
y = smsim.rv_bt12_td_rv(m, r, table, bt, ynull);
end
