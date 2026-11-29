function n = no_of_effective_subfaults(nl, pulsing_percent)
%NO_OF_EFFECTIVE_SUBFAULTS  The INTEGER NoOfEffectiveSubfaults of the main program: nl*(pulsingPercent/100)/2, truncated twice, at least 1.
%   NoOfEffectiveSubfaults has no type declaration, so it is INTEGER by the implicit rule and each assignment truncates.
%   Ports the three statements of the main program.
n = double(fix(single(nl) * (single(pulsing_percent) / single(100))));
n = double(fix(single(n) / single(2)));
if n <= 1, n = 1; end
end
