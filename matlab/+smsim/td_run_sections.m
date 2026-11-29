function s = td_run_sections(s, np2, fact, b1, b2, kind, icaus)
%TD_RUN_SECTIONS  Apply every section forward, then (icaus ~= 1, acausal) every section backward. Helper of locut, hicut, band.
for k = 1:numel(fact)
    s = smsim.td_section(s, np2, fact(k), b1(k), b2(k), kind, false);
end
if icaus ~= 1
    for k = 1:numel(fact)
        s = smsim.td_section(s, np2, fact(k), b1(k), b2(k), kind, true);
    end
end
end
