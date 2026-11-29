function lines = writepar(p, fid)
%WRITEPAR  Lines of the parameters file of reff, from the struct p of smsim.getinputparameters (after the sites were
%   moved). Ports writePar (reff.for). Returns a cell array of char rows without line terminators. If fid is given,
%   each line is also written to that file with a CRLF terminator (the line end that gfortran writes on Windows).
F = @single;
out = {};
out{end+1} = '         modeling parameters     ';
out{end+1} = ['Fault Strike              = ' smsim.f_(8, 2, p.FaultStrike)];
out{end+1} = ['Fault dip                 = ' smsim.f_(8, 2, p.FaultDip)];
out{end+1} = ['Fault depth to upper edge = ' smsim.f_(8, 2, p.h)];
ft = p.fault_type(1);
if ~p.specify_length
    out{end+1} = [' Fault length from Wells and Coppersmith for fault type ' ft ', using a reference stress of ' ' ' smsim.f_(6, 1, p.stress_ref)];
end
out{end+1} = ['Fault Length              = ' smsim.f_(8, 2, p.FaultLength)];
if ~p.specify_width
    out{end+1} = [' Fault width from Wells and Coppersmith for fault type ' ft ', using a reference stress of ' ' ' smsim.f_(6, 1, p.stress_ref)];
end
out{end+1} = ['Fault Width               = ' smsim.f_(8, 2, p.FaultWidth)];
out{end+1} = ['FaultLat                  = ' smsim.f_(8, 2, p.FaultLat)];
out{end+1} = ['FaultLon                  = ' smsim.f_(8, 2, p.FaultLon)];
for i = 1:p.numberOfSites
    out{end+1} = ['For site ' smsim.i_(3, i) ' siteLocation coordinates 1&2 = ' ' ' smsim.f_(8, 2, p.siteLocation(i, 1)) ' ' smsim.f_(8, 2, p.siteLocation(i, 2))]; %#ok<AGROW>
end
if p.move_site
    out{end+1} = 'Site was moved to midpoint or end of surface projection of upper edge of fault';
end
out{end+1} = ['No.of subs along strike   = ' smsim.i_(8, p.nl)];
out{end+1} = ['No.of subs along dip      = ' smsim.i_(8, p.nw)];
out{end+1} = ['subfault length           = ' smsim.f_(8, 2, p.dl)];
out{end+1} = ['subfault width            = ' smsim.f_(8, 2, p.dw)];
dash = '-----------------------------------------------';
out{end+1} = dash;
out{end+1} = ['Mag.                      = ' smsim.f_(8, 2, p.amag)];
out{end+1} = dash;
out{end+1} = ['stress parameter (bars)   = ' smsim.f_(8, 2, p.stress)];
out{end+1} = dash;
out{end+1} = ' qr1, s1, ft1, ft2, fr2, qr2, s2, c_q = ';
out{end+1} = smsim.ld_line(F(p.qr1), F(p.s1), F(p.ft1), F(p.ft2), F(p.fr2), F(p.qr2), F(p.s2), F(p.c_q));
out{end+1} = ' fq = ';
out{end+1} = smsim.ld_line(F(p.fq));
out{end+1} = dash;
out{end+1} = ' i, nsprd_segs, r_ref, rlow, a_s, b_s, m_s';
for i = 1:p.nsprd_segs
    out{end+1} = smsim.ld_line(int32(i), int32(p.nsprd_segs), F(p.r_ref), F(p.rlow(i)), F(p.a_s(i)), F(p.b_s(i)), F(p.m_s(i))); %#ok<AGROW>
end
lines = out;
if nargin > 1 && ~isempty(fid)
    for k = 1:numel(lines), fprintf(fid, '%s\r\n', lines{k}); end
end
end
