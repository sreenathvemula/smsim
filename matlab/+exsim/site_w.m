function w = site_w(width, isite)
%SITE_W  Width of an integer field that holds a site number: the Fortran width, or more when the number needs more digits.
%   Fortran prints *** then, and the files of sites 1000 and above would all get the name ***. Python equivalent:
%   exsim.output.site_w.
w = max(width, numel(sprintf('%d', round(double(isite)))));
end
