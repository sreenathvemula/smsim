function t = trim_text(text)
%TRIM_TEXT  text without leading and trailing blanks, tabs counted as blanks (the string trim_c leaves in cstr(1:nchar)).
t = char(text);
t(t == sprintf('\t')) = ' ';
a = find(t ~= ' ', 1);
if isempty(a), t = ''; return, end
b = find(t ~= ' ', 1, 'last');
t = t(a:b);
end
