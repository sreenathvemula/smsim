function s = es_(w, d, x)
%ES_  Fortran ESw.d (and 1PEw.d) of a REAL: d+1 significant digits, mantissa 1 <= m < 10. Ports fortran_io.es_.
s = smsim.es_d(w, d, double(single(x)));
end
