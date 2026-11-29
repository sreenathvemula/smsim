function bt = read_bt12(path)
%READ_BT12  Read one Trms4osc pars file (the Boore-Thompson adjustment table of bt12osc.fi) into a struct.
%   Fields: nm, nr, m (nm), logr (nr, log10 of Rps in km), c (7 x nm x nr, coefficients c1..c7), td_rv_pga and
%   td_rv_pgv (nm x nr). Indexed (magnitude, distance) like Fortran (j, i). Tables of any size are read.
%   Ports the loops of get_params that fill the BT12 common blocks.
% The tables are constants of the file: a repeated read of an unchanged file (same folder, name, size and time stamp)
% returns the table read before.
persistent cache
if isempty(cache), cache = containers.Map('KeyType', 'char', 'ValueType', 'any'); end
d = dir(path);
key = '';
if numel(d) == 1 && ~d.isdir
    key = sprintf('%s|%d|%.10g', fullfile(d.folder, d.name), d.bytes, d.datenum);
    if isKey(cache, key), bt = cache(key); return, end
end
rd = smsim.Records.from_file(path);
rd.skip();
rd.skip();
v = rd.read_numbers('ii');
nm = v(1);
nr = v(2);
rd.skip();
m = zeros(nm, 1);
logr = zeros(nr, 1);
c = zeros(7, nm, nr);
pga = zeros(nm, nr);
pgv = zeros(nm, nr);
for i = 1:nr   % distance is the outer loop in the file
    for j = 1:nm
        v = rd.read_numbers(repmat('r', 1, 11));
        m(j) = v(1);
        logr(i) = double(single(log10(double(single(v(2))))));   % alog10 of a REAL, stored as REAL
        c(:, j, i) = v(3:9);
        pga(j, i) = v(10);
        pgv(j, i) = v(11);
    end
end
bt = struct('nm', nm, 'nr', nr, 'm', m, 'logr', logr, 'c', c, 'td_rv_pga', pga, 'td_rv_pgv', pgv);
if ~isempty(key), cache(key) = bt; end
end
