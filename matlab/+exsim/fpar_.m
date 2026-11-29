function s = fpar_(name)
%FPAR_  The name of the parameters file as the character*120 variable of Fortran holds it: cut or padded to 120 characters.
name = char(name);
s = [name(1:min(120, numel(name))) repmat(' ', 1, 120 - min(120, numel(name)))];
end
