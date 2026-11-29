function fpause(message)
%FPAUSE  Fortran PAUSE with a message: print PAUSE and the message to the error unit, then stop (a run with no
%   terminal never gets the input that ends a PAUSE). Throws smsim:FortranStop:Runtime with the message.
%   Ports fortran_io.fpause.
fprintf(2, 'PAUSE %s\n', message);
throw(MException('smsim:FortranStop:Runtime', '%s', message));
end
