function s = f4head_for(freq_out)
%F4HEAD_FOR  The 5-character frequency label of the distances_psa header (f5.2, or 0 + f4.2 for 0 <= f < 10).
if freq_out < 0 || freq_out >= 10
    s = smsim.f_(5, 2, single(freq_out));
else
    s = ['0' smsim.f_(4, 2, single(freq_out))];
end
end
