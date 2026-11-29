function skip(records, nlines)
%SKIP  Skip nlines records (list-directed read with no items) of a smsim.Records. Ports SKIP.
if nlines < 1, return, end
records.skip(nlines);
end
