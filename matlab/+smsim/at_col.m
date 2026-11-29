function line = at_col(line, col, text)
%AT_COL  T editing: place text starting at 1-based column col, padding with blanks. Ports fortran_io.at_col.
if numel(line) < col - 1, line = [line repmat(' ', 1, col - 1 - numel(line))]; end
head = line(1:col-1);
tail = '';
if numel(line) > col - 1 + numel(text), tail = line(col + numel(text):end); end
line = [head text tail];
end
