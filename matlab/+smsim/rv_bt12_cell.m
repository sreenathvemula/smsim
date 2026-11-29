function [ok, j, k, logr] = rv_bt12_cell(m, r, bt, message)
%RV_BT12_CELL  Table indices (j, k), 1-based as in Fortran, of the cell around (m, r) of a BT12 table; ok is false outside.
%   Like the core helper of smsim.drms_dex_f, but logr = alog10(r) is the REAL value of log10f of the C runtime, as
%   in the Fortran routines. message is the name of the Fortran routine that prints a line to the screen when m or r
%   is out of range ('drms_dex_f'), or '' for a silent routine (bt12_td_rv_for_pga_or_pgv_f). logr is single.
NMPARAM = 13; NRPARAM = 15;   % Fortran dimensions: the screen messages print the arrays padded with zeros to this size
ok = false; k = 0; logr = single(0);
j = smsim.locate(single(bt.m(1:bt.nm)), single(m));
if j < 1 || j >= bt.nm
    if ~isempty(message)
        fprintf('%s\n', smsim.ld_str([' In ' message ', m is out of range: m, j,  m4bt12osc = ']));
        pc = num2cell(padded(bt.m, NMPARAM));
        fprintf('%s\n', smsim.ld_line(single(m), int32(j), pc{:}));
    end
    return
end
logr = smsim.log10f(single(r));
k = smsim.locate(single(bt.logr(1:bt.nr)), logr);
if k < 1 || k >= bt.nr
    if ~isempty(message)
        fprintf('%s\n', smsim.ld_str([' In ' message ', logr is out of range:'  ' r, logr, k,  logr4bt12osc = ']));
        pc = num2cell(padded(bt.logr, NRPARAM));
        fprintf('%s\n', smsim.ld_line(single(r), single(logr), int32(k), pc{:}));
    end
    return
end
ok = true;
end

function v = padded(a, n)
a = single(a(:)');
v = zeros(1, max(n, numel(a)), 'single');
v(1:numel(a)) = a;
end
