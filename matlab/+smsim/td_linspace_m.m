function [nmag, amag] = td_linspace_m(m_start, dm, m_stop)
%TD_LINSPACE_M  nmag = nint((m_stop - m_start)/dm) + 1 and amag(i) = m_start + real(i-1)*dm in REAL arithmetic. Ports driver_io.linspace_m.
%   amag is a row of singles.
m_start = single(m_start); dm = single(dm); m_stop = single(m_stop);
q = double((m_stop - m_start) / dm);
nmag = sign(q) * floor(abs(q) + 0.5) + 1;
if q == 0, nmag = 1; end
amag = m_start + single(0:nmag - 1) * dm;
end
