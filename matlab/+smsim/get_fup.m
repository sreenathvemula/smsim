function fup = get_fup(fm, akappa, amp_cutoff, nu, ask)
%GET_FUP  Upper frequency (Hz) for the moment integrals from fmax, kappa and the amplitude cutoff. Ports get_fup.
%   fup = smsim.get_fup(fm, akappa, amp_cutoff, nu, ask). Returns a double that holds the single. nu is an open file
%   identifier (default none): as in Fortran the calculated value is written to it. ask is [] for the active Fortran
%   code. A function handle ask() that returns the next line typed by the user runs the override prompt that is
%   commented out in the Fortran source: the prompts and values are printed to the screen as Fortran does, and a reply
%   starting with Y asks for a new value (a number as text) and writes the override line to nu.
if nargin < 4, nu = []; end
if nargin < 5, ask = []; end
F = @single;
fm = F(fm); akappa = F(akappa); amp_cutoff = F(amp_cutoff); pi_ = F(smsim.constants().PI);
if akappa == 0.0
    fup = fm / smsim.powf(amp_cutoff, F(0.25));
elseif fm == 0.0
    fup = -smsim.logf(amp_cutoff) / (pi_ * akappa);
else   % amin1(a, b) is b if a < b is false
    a = fm / smsim.powf(amp_cutoff, F(0.25));
    b = -smsim.logf(amp_cutoff) / (pi_ * akappa);
    if a < b, fup = a; else, fup = b; end
end
fup = double(fup);
if ~isempty(nu)
    fprintf(nu, '%s\n', [' fup calculated in driver = ' smsim.es_(10, 3, fup)]);
end
if ~isempty(ask)
    fprintf('%s\n', [' fup calculated in driver = ' smsim.es_(10, 3, fup)]);
    fprintf('%s\n', '   Override this value? ("Enter"=no): ');
    reply = upper(strtrim(ask()));
    if strncmp(reply, 'Y', 1)
        fprintf('%s\n', '     Enter new value for fup: ');
        fup = double(single(str2double(ask())));
        fprintf('%s\n', ['     You entered fup = ' ' ' smsim.f_(8, 3, fup)]);
        if ~isempty(nu)
            fprintf(nu, '%s\n', [' calculated fup overridden; fup from user = ' smsim.es_(10, 3, fup)]);
        end
    end
end
end
