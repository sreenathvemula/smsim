function s = ld_int(i)
%LD_INT  List-directed INTEGER item: one blank, then the value right-justified in 11 characters.
%   Ports fortran_io.ld_int.
t = sprintf('%d', round(double(i)));
if numel(t) < 11, t = [repmat(' ', 1, 11 - numel(t)) t]; end
s = [' ' t];
end
