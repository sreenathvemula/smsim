function out = gsprd_freq(f, r, r_ref, i_gsprd_option, r1, pgsprd_r_le_r1_lf, pgsprd_r_le_r1_hf, pgsprd_r_gt_r1, ft1, ft2)
%GSPRD_FREQ  Frequency-dependent geometrical spreading for i_gsprd_option 1 to 5. Ports gsprd_freq.
%   f (Hz) scalar or array, r = rmod (km). r1 is the DMB hinge distance (option 2) or the near-source depth
%   h4gspread (options 4 and 5). Returns an array shaped like f (double). Fortran passes COMMON variables here and
%   overwrites r_ref (option 2, hardwired to 1.0) and r1_dmb_gsprd (option 1, min(rmod, 60)); the function itself
%   takes r_ref as an argument and the overwrite is applied by smsim.gsprd_freq_side_effects.
%   Option 0 or an option without a CASE prints the Fortran message and throws smsim:FortranStop:Value.
f = double(f);
opt = i_gsprd_option;
pidiv2 = double(single(1.570796));   % literal in gsprd_freq
switch opt
    case 1   % GMA, November 2011
        rr1 = pymin(r, 60.0);
        rr2 = pymax(r / 60.0, 1.0);
        g = -1.6 * log10r(rr1) - 0.5 * log10r(rr2) + smsim.delta_gma_nov2011(f, r);
        out = 10.0 .^ g;
    case 2   % DMB, January 2012
        r_ref = 1.0;   % hardwired in Fortran
        args = {pgsprd_r_le_r1_lf, pgsprd_r_le_r1_hf, pgsprd_r_gt_r1, ft1, ft2};
        if r <= r_ref
            out = repmat(1.0 / r, size(f));
        elseif r <= r1
            out = rp(r / r_ref, smsim.gsprd_pwr_dmb(f, r, r1, args{:}));
        else
            out = rp(r1 / r_ref, smsim.gsprd_pwr_dmb(f, r1, r1, args{:})) .* rp(r / r1, smsim.gsprd_pwr_dmb(f, r, r1, args{:}));
        end
    case 3   % GMA, September 2012
        rt = nmin(70.0, 70.0 - nmin(57.2 * log10f_(f / 2), 40.0));
        a = rp(r_ref / r, 1.3 * ones(size(f)));
        b = rp(r_ref ./ rt, 1.3) .* rp(rt / r, 0.5);
        out = b;
        sel = r < rt;
        out(sel) = a(sel);
    case {4, 5}   % Atkinson and Boore (2014), option 5 with 1/R inside 10 km
        h4gspread = r1;
        r_hinge = 50.0;
        tc = nmax(1.0 - 1.429 * log10f_(nmax(f, 1.0)), 0.0);
        if r <= r_hinge
            if r <= h4gspread
                clf = 0.2 * cos(pidiv2 * (r - h4gspread) / (1.0 - h4gspread));
            else
                clf = 0.2 * cos(pidiv2 * (pymin(r, r_hinge) - h4gspread) / (r_hinge - h4gspread));
            end
            if opt == 4
                out = 10.0 .^ (tc * clf) * rp(r_ref / r, 1.3);
            elseif r < 10.0
                out = 10.0 .^ (tc * clf) * rp(r_ref / r, 1.0);
            else
                out = 10.0 ^ (1.3 - 1.0) * 10.0 .^ (tc * clf) * rp(r_ref / r, 1.3);
            end
        else
            if opt == 4
                g = rp(r_ref / r_hinge, 1.3) * rp(r_hinge / r, 0.5);
            else
                g = 10.0 ^ (1.3 - 1.0) * rp(r_ref / r_hinge, 1.3) * rp(r_hinge / r, 0.5);
            end
            out = repmat(g, size(f));
        end
    case 0
        smsim.fstop({smsim.ld_str(' i_gsprd_option = 0 in call to gsprd_freq, which is not supposed to occur; QUITTING!')});
    otherwise
        smsim.fstop({[smsim.ld_str(' i_gsprd_option = ') smsim.ld_int(opt) ...
            smsim.ld_str(' in call to gsprd_freq, for which there is no CASE; QUITTING!')]});
end
out = double(out);
if isscalar(out) && ~isscalar(f), out = repmat(out, size(f)); end
end

function r = pymin(a, b)
% Python min(a, b): a unless b < a.
if b < a, r = b; else, r = a; end
end

function r = pymax(a, b)
% Python max(a, b): a unless b > a.
if b > a, r = b; else, r = a; end
end

function z = log10r(x)
z = log10(x);
if ~isreal(z), z = NaN; end
end

function z = log10f_(x)
z = log10(x);
if ~isreal(z), bad = imag(z) ~= 0; z = real(z); z(bad) = NaN; end
end

function z = rp(x, y)
z = x .^ y;
if ~isreal(z), bad = imag(z) ~= 0; z = real(z); z(bad) = NaN; end
end

function r = nmin(a, b)
r = min(a, b);
r(isnan(a) | isnan(b)) = NaN;
end

function r = nmax(a, b)
r = max(a, b);
r(isnan(a) | isnan(b)) = NaN;
end
