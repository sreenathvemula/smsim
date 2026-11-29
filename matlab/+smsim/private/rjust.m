function t = rjust(s, w)
%RJUST  s right-justified in w characters (not truncated if longer).
s = char(s);
if numel(s) < w, t = [repmat(' ', 1, w - numel(s)) s]; else, t = s; end
end
