function error(text)
%ERROR  Write text to the screen (list-directed, one leading blank) and stop. Ports the error subroutine.
%   Call it as smsim.error(text). Throws smsim:FortranStop:Runtime.
smsim.fstop({smsim.ld_str(text)}, 'runtime');
end
