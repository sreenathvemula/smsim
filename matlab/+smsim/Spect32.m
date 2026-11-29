classdef Spect32
    %SPECT32  spect_amp in REAL (single) arithmetic, in the order of the Fortran statements, for one frequency or an array.
    %   The random-vibration code integrates A(f)^2 w^i with an adaptive Runge-Kutta rule (odeint), whose step sizes
    %   depend on the last bits of the integrand, and the time-domain code multiplies the FFT of the noise by A(f), so
    %   Fortran and MATLAB agree to the last bit only if the spectrum is built from the same single operations and the
    %   same C-runtime library functions (smsim.powf, expf, logf, log10f, cosf, tanhf). Every factor is evaluated with
    %   single operands, one rounding per Fortran operation. Ports spect32.py.
    %
    %   S = smsim.Spect32(run)        run is the RunState struct of smsim.setup_run
    %   a = S.eval(f)                 single spectral amplitude (spect_amp) for one frequency
    %   a = S.vec(f)                  the same on an array of frequencies (single array, every element equal to eval)
    %   fc = S.factors(f)             struct of the factors spect_amp multiplies for one frequency (single): buttrlcf,
    %                                 high_cut_filter, spect_shape, crustal_amp_factor, dimin, gsprd_freq, harmoscf
    %   S.q(f)                        quality factor at one frequency (single)
    %   smsim.Spect32.supported(run)  true if every branch of the run is one the Fortran evaluates (valid numsource,
    %                                 itype_hcfilt and i_gsprd_option); the other runs stop in Fortran with a message,
    %                                 which the double functions raise
    %   Supports iaorins 1 (idva 0, 1, 2), 2 (oscillator, idva 0 or 2), 3 and 4 (idva forced to 0) and any other
    %   iaorins (h = 1).
    properties
        iaorins, idva, fif
        fcut, two_norder, itype, fhc1, fhc2, eta_hc
        numsource, fa, fb, am, pf_a, pd_a, pf_b, pd_b
        famp, amp, namps
        fm, akappa, dkappadmag, amagkref, amag, rmod, rrup, c_q
        fr1, qr1, s1, ft1, ft2, fr2, qr2, s2
        pi_, twopi
        qt1, qt2, st
        gopt, r_ref, r1, eta_lf, eta_hf, eta_gt, gft1, gft2
        fosc, damp, v
        nz, poles, gainfactor
        h_twopi
    end
    methods (Static)
        function tf = supported(run)
            p = run.params;
            tf = any(run.scale.numsource == 1:13) && any(p.itype_hcfilt == [0 1 2]) && p.i_gsprd_option >= 0 && p.i_gsprd_option <= 7;
        end
    end
    methods
        function S = Spect32(run)
            F = @single;
            p = run.params;
            sc = run.scale;
            c = smsim.constants();
            S.iaorins = run.iaorins;
            S.idva = run.idva;
            S.fif = F(run.gs.freq_indep_factor);
            S.fcut = F(p.fcut);
            S.two_norder = F(2.0) * F(p.norder);
            S.itype = p.itype_hcfilt;
            S.fhc1 = F(p.fhc1); S.fhc2 = F(p.fhc2); S.eta_hc = F(p.eta_hcfilt);
            S.numsource = sc.numsource;
            S.fa = F(sc.fa); S.fb = F(sc.fb); S.am = F(sc.am0b_m0);
            S.pf_a = F(sc.pf_a); S.pd_a = F(sc.pd_a); S.pf_b = F(sc.pf_b); S.pd_b = F(sc.pd_b);
            S.famp = F(p.famp(:)');
            S.amp = F(p.amp(:)');
            S.namps = p.namps;
            S.fm = F(p.fm);
            S.akappa = F(p.akappa); S.dkappadmag = F(p.dkappadmag); S.amagkref = F(p.amagkref);
            S.amag = F(run.amag);
            S.rmod = F(run.rmod);
            S.rrup = F(run.rrup);
            S.c_q = F(p.c_q);
            S.fr1 = F(p.fr1); S.qr1 = F(p.qr1); S.s1 = F(p.s1);
            S.ft1 = F(p.ft1); S.ft2 = F(p.ft2);
            S.fr2 = F(p.fr2); S.qr2 = F(p.qr2); S.s2 = F(p.s2);
            S.pi_ = F(c.PI);
            S.twopi = F(c.TWOPI);
            S.qt1 = F(0); S.qt2 = F(0); S.st = F(0);
            if S.fr1 >= 0
                % q keeps qt1, qt2 and st from its first call (SAVE); one params file per process gives the same values
                S.qt1 = S.qr1 * smsim.powf(S.ft1 / S.fr1, S.s1);
                S.qt2 = S.qr2 * smsim.powf(S.ft2 / S.fr2, S.s2);
                S.st = F(0.0);
                if S.ft1 ~= S.ft2
                    S.st = smsim.log10f(S.qt2 / S.qt1) / smsim.log10f(S.ft2 / S.ft1);
                end
            end
            S.gopt = p.i_gsprd_option;
            S.r_ref = F(p.r_ref);
            S.r1 = F(p.r1_dmb_gsprd);
            S.eta_lf = F(p.pgsprd_r_le_r1_lf); S.eta_hf = F(p.pgsprd_r_le_r1_hf); S.eta_gt = F(p.pgsprd_r_gt_r1);
            S.gft1 = F(p.ft1_dmb_gsprd); S.gft2 = F(p.ft2_dmb_gsprd);
            S.fosc = F(run.fosc);
            S.damp = F(run.damp);
            S.v = S.twopi * S.fosc;
            S.nz = 0; S.poles = []; S.gainfactor = F(1);
            if S.iaorins == 3 || S.iaorins == 4   % Wood-Anderson and WWSSN-SP from poles and zeros; spect_amp sets idva = 0
                S.idva = 0;
                if S.iaorins == 3
                    S.nz = 2;
                    S.poles = F([-5.41925 -5.68479; -5.41925 5.68479]);
                    S.gainfactor = F(2080.0) / S.pz_amp(F(100.0), F(1.0));   % fgain = 100 for idva = 0
                else
                    S.nz = 3;
                    S.poles = F([-3.725 -6.22; -3.725 6.22; -5.612 0.0; -13.24 0.0; -21.08 0.0]);
                    S.gainfactor = F(1.0) / S.pz_amp(F(1.0), F(1.0));
                end
            end
            pi_h = F(4.0) * F(atan(1.0));   % harmoscf: pi = 4.0*atan(1.0) in REAL
            S.h_twopi = F(2.0) * pi_h;
        end

        % ---- scalar factors ------------------------------------------------------------------------------------
        function y = buttrlcf(S, f)
            F = @single;
            if S.fcut == 0
                y = F(1.0);
            elseif f == 0
                y = F(0.0);
            else
                y = F(1.0) / (F(1.0) + smsim.powf(S.fcut / f, S.two_norder));
            end
        end

        function y = high_cut_filter(S, f)
            F = @single;
            if S.itype == 0 || f <= S.fhc1
                y = F(1.0);
            elseif f >= S.fhc2
                y = F(0.0);
            elseif S.itype == 1
                y = smsim.powf(F(0.5) * (F(1.0) + smsim.cosf(S.pi_ * (f - S.fhc1) / (S.fhc2 - S.fhc1))), S.eta_hc);
            elseif S.itype == 2
                y = smsim.powf(smsim.cosf(F(0.5) * S.pi_ * (f - S.fhc1) / (S.fhc2 - S.fhc1)), S.eta_hc);
            else
                error('smsim:Spect32:itype', ' ERROR: itype_hcfilt /= 0, 1, or 2; QUITTING!!');
            end
        end

        function y = spect_shape(S, f)
            F = @single;
            n = S.numsource;
            fa = S.fa; fb = S.fb; am = S.am;
            one = F(1.0);
            pw = @smsim.powf;
            if n == 1
                sb = one;
                sa = one / pw(one + pw(f / fa, S.pf_a), S.pd_a);
            elseif n == 2 || n == 8
                t = f / fb;
                sb = one / pw(one + t * t, F(0.25));
                t = f / fa;
                sa = one / pw(one + t * t, F(0.75));
            elseif any(n == [3 4 6 9 10])
                sb = one;
                ta = f / fa; tb = f / fb;
                sa = (one - am) / (one + ta * ta) + am / (one + tb * tb);
            elseif n == 5
                pda = one / F(8.0);
                pfa = one / pda;
                sa = one / pw(one + pw(f / fa, pfa), pda);
                sb = one / pw(one + pw(f / fb, pfa), pda);
            elseif n == 7
                sa = one;
                if f >= fa, sa = fa / f; end
                t = f / fb;
                sb = one / smsim.sqrtf(one + t * t);
            elseif n == 11 || n == 13
                pf_a = S.pf_a; pd_a = S.pd_a; pf_b = S.pf_b; pd_b = S.pd_b;
                if n == 13, pf_a = F(4.0); pd_a = F(0.25); pf_b = F(4.0); pd_b = F(0.25); end
                sa = one / pw(one + pw(f / fa, pf_a), pd_a);
                sb = one / pw(one + pw(f / fb, pf_b), pd_b);
            elseif n == 12
                sb = one;
                sa = ((one - am) / pw(one + pw(f / fa, S.pf_a), S.pd_a) + am / pw(one + pw(f / fb, S.pf_b), S.pd_b));
            else
                error('smsim:Spect32:numsource', ' !!!!!! numsource = %d, .ne. legal value; quitting !!!!!!', n);
            end
            y = sa * sb;
        end

        function y = crustal_amp_factor(S, f)
            F = @single;
            famp = S.famp; amp = S.amp; n = S.namps;
            if f <= famp(1)
                y = amp(1);
            elseif f >= famp(n)
                y = amp(n);
            elseif isnan(f)
                y = F(NaN);
            else
                j = locate1(famp, f);   % 1-based lower knot; Python indices wrap for j = 0
                lo = mod(j - 1, n) + 1;   % Fortran amp(j)
                up = mod(j, n) + 1;       % Fortran amp(j+1)
                slope = smsim.log10f(amp(up) / amp(lo)) / (famp(up) - famp(lo));
                y = amp(lo) * smsim.powf(F(10.0), slope * (f - famp(lo)));
            end
        end

        function y = q(S, f)
            F = @single;
            f = F(f);
            if f == 0
                y = F(9999.0);
            elseif S.fr1 < 0
                eta = S.s1 + S.ft1 * smsim.tanhf(S.amag - S.ft2);
                y = S.qr1 * smsim.powf(f, eta);
            elseif f <= S.ft1
                y = S.qr1 * smsim.powf(f / S.fr1, S.s1);
            elseif f >= S.ft2
                y = S.qr2 * smsim.powf(f / S.fr2, S.s2);
            else
                y = S.qt1 * smsim.powf(f / S.ft1, S.st);
            end
        end

        function y = dimin(S, f)
            F = @single;
            if S.fr1 == -1.0
                akappaq = S.rrup / (S.c_q * S.q(f));
            else
                akappaq = S.rmod / (S.c_q * S.q(f));
            end
            kappa = S.akappa + S.dkappadmag * (S.amag - S.amagkref);
            e = smsim.expf(-(S.pi_ * (kappa + akappaq) * f));
            if S.fm == 0
                y = e;
            else
                y = e / smsim.sqrtf(F(1.0) + smsim.powf(f / S.fm, F(8.0)));
            end
        end

        function y = gsprd_pwr_dmb(S, f, r, r1)
            if r > r1
                y = S.eta_gt;
                return
            end
            lf = S.eta_lf; hf = S.eta_hf;
            if f <= S.gft1
                y = lf;
            elseif f > S.gft1 && f <= S.gft2
                y = lf - ((lf - hf) / smsim.logf(S.gft2 / S.gft1)) * smsim.logf(f / S.gft1);
            else
                y = hf;
            end
        end

        function y = gsprd_freq(S, f)
            F = @single;
            opt = S.gopt;
            r = S.rmod;
            r_ref = S.r_ref;
            one = F(1.0);
            pw = @smsim.powf;
            pidiv2 = F(1.570796);   % literal in gsprd_freq (smsim.fi is not included there)
            if opt == 1
                r1 = smsim.fmin(r, F(60.0));
                r2 = smsim.fmax(r / F(60.0), one);
                if f <= 1.0
                    b = F(-0.6);
                elseif f >= F(3.162)
                    b = F(-0.1);
                else
                    b = F(-0.6) + smsim.log10f(f);
                end
                delta = F(0.7) - smsim.fmin(F(0.7), F(0.7) * smsim.expf(b * (r - one)));
                g = -(F(1.6) * smsim.log10f(r1)) - F(0.5) * smsim.log10f(r2) + delta;
                y = pw(F(10.0), g);
            elseif opt == 2
                r_ref = one;
                r1 = S.r1;
                if r <= r_ref
                    y = one / r;
                elseif r_ref < r && r <= r1
                    y = pw(r / r_ref, S.gsprd_pwr_dmb(f, r, r1));
                else
                    y = pw(r1 / r_ref, S.gsprd_pwr_dmb(f, r1, r1)) * pw(r / r1, S.gsprd_pwr_dmb(f, r, r1));
                end
            elseif opt == 3
                rt = smsim.fmin(F(70.0), F(70.0) - smsim.fmin(F(57.2) * smsim.log10f(f / F(2.0)), F(40.0)));
                if r < rt
                    y = pw(r_ref / r, F(1.3));
                else
                    y = pw(r_ref / rt, F(1.3)) * pw(rt / r, F(0.5));
                end
            elseif opt == 4 || opt == 5
                h4 = S.r1;
                r_hinge = F(50.0);
                tc = smsim.fmax(one - F(1.429) * smsim.log10f(smsim.fmax(f, one)), F(0.0));
                c13m1 = pw(F(10.0), F(1.3) - one);   % 10.0**(1.3-1.0) is folded at compile time
                if r <= r_hinge
                    if r <= h4
                        clf = F(0.2) * smsim.cosf(pidiv2 * (r - h4) / (one - h4));
                    else
                        clf = F(0.2) * smsim.cosf(pidiv2 * (smsim.fmin(r, r_hinge) - h4) / (r_hinge - h4));
                    end
                    if opt == 4
                        y = pw(F(10.0), tc * clf) * pw(r_ref / r, F(1.3));
                    elseif r < 10.0
                        y = pw(F(10.0), tc * clf) * pw(r_ref / r, one);
                    else
                        y = c13m1 * pw(F(10.0), tc * clf) * pw(r_ref / r, F(1.3));
                    end
                elseif opt == 4
                    y = pw(r_ref / r_hinge, F(1.3)) * pw(r_hinge / r, F(0.5));
                else
                    y = c13m1 * pw(r_ref / r_hinge, F(1.3)) * pw(r_hinge / r, F(0.5));
                end
            else
                error('smsim:Spect32:gsprd', ' i_gsprd_option = %d in call to gsprd_freq, for which there is no CASE; QUITTING!', opt);
            end
        end

        function y = harmoscf(S, f)
            F = @single;
            idva = S.idva;
            twopi = S.h_twopi;
            fosc = S.fosc; damp = S.damp;
            dum = F(0.0);
            if idva == 0
                t = twopi * f;
                dum = t * t / (twopi * twopi);
            end
            if idva == 2
                dum = F(1.0) / (twopi * twopi);
            end
            a = fosc * fosc - f * f;
            b = F(2.0) * f * fosc * damp;
            y = dum / smsim.sqrtf(a * a + b * b);
        end

        function y = pz_amp(S, f, gain)
            % amp of poles_zeros_response in REAL complex arithmetic: gain*cabs(s**nz/prod(s - sp)), s = cmplx(0, twopi*f).
            % s**n is the repeated squaring of libgcc __powisc2 and each complex division is libgcc's Smith algorithm.
            F = @single;
            twopi = F(8.0) * F(atan(1.0));   % 2.0*4.0*atan(1.0)
            s0 = F(0.0); s1 = twopi * f;
            n = S.nz;
            if mod(n, 2), w0 = s0; w1 = s1; else, w0 = F(1.0); w1 = F(0.0); end
            x0 = s0; x1 = s1;
            n = bitshift(n, -1);
            while n
                t0 = x0 * x0 - x1 * x1;
                t1 = x0 * x1 + x1 * x0;
                x0 = t0; x1 = t1;
                if mod(n, 2)
                    t0 = w0 * x0 - w1 * x1;
                    t1 = w0 * x1 + w1 * x0;
                    w0 = t0; w1 = t1;
                end
                n = bitshift(n, -1);
            end
            for k = 1:size(S.poles, 1)
                c = s0 - S.poles(k, 1);
                d = s1 - S.poles(k, 2);
                a = w0; b = w1;
                if abs(c) < abs(d)
                    r = c / d;
                    den = c * r + d;
                    w0 = (a * r + b) / den;
                    w1 = (b * r - a) / den;
                else
                    r = d / c;
                    den = d * r + c;
                    w0 = (b * r + a) / den;
                    w1 = (b - a * r) / den;
                end
            end
            y = gain * F(hypot(double(w0), double(w1)));
        end

        function fc = factors(S, f)
            f = single(f);
            fc.buttrlcf = S.buttrlcf(f);
            fc.high_cut_filter = S.high_cut_filter(f);
            fc.spect_shape = S.spect_shape(f);
            fc.crustal_amp_factor = S.crustal_amp_factor(f);
            fc.dimin = S.dimin(f);
            if S.gopt > 0 && S.gopt < 6, fc.gsprd_freq = S.gsprd_freq(f); else, fc.gsprd_freq = single(1.0); end
            if S.iaorins == 2, fc.harmoscf = S.harmoscf(f); else, fc.harmoscf = single(1.0); end
        end

        function h = h_(S, f)
            if S.iaorins == 2
                h = S.v * S.harmoscf(f);
            elseif S.iaorins == 3 || S.iaorins == 4
                h = S.pz_amp(f, S.gainfactor);
            else
                h = single(1.0);
            end
        end

        function y = eval(S, f)
            f = single(f);
            d = (S.fif * S.buttrlcf(f) * S.high_cut_filter(f) * S.spect_shape(f) * S.crustal_amp_factor(f) * S.dimin(f));
            if S.gopt > 0 && S.gopt < 6
                d = S.gsprd_freq(f) * d;
            end
            y = S.h_(f) * smsim.powf(S.twopi * f, single(S.idva)) * d;
        end

        % ---- array versions ---------------------------------------------------------------------------------------
        function y = vec(S, f)
            %VEC  eval on an array of frequencies (single array of the size of f): every element equals eval(f(i)).
            F = @single;
            f = F(f);
            d = (S.fif * v_buttrlcf(S, f) .* v_high_cut(S, f) .* v_spect_shape(S, f) .* v_crustal(S, f) .* v_dimin(S, f));
            if S.gopt > 0 && S.gopt < 6
                d = v_gsprd_freq(S, f) .* d;
            end
            if S.iaorins == 2
                h = S.v * v_harmoscf(S, f);
            elseif S.iaorins == 3 || S.iaorins == 4
                h = zeros(size(f), 'single');
                for k = 1:numel(f), h(k) = S.pz_amp(f(k), S.gainfactor); end
            else
                h = F(1.0);
            end
            y = (h .* smsim.powf(S.twopi * f, F(S.idva)) .* d);
            y = reshape(y, size(f));
        end
    end
end

function j = locate1(xx, x)
% Numerical Recipes locate on a REAL table: the 1-based lower knot, 0 or n outside.
n = numel(xx);
jl = 0;
ju = n + 1;
ascnd = xx(n) >= xx(1);
while ju - jl > 1
    jm = floor((ju + jl) / 2);
    if ascnd == (x >= xx(jm)), jl = jm; else, ju = jm; end
end
if x == xx(1)
    j = 1;
elseif x == xx(n)
    j = n - 1;
else
    j = jl;
end
end

function r = wh(c, a, b)
% numpy where(c, a, b) for single data (a and b may be scalars).
if isscalar(a), a = repmat(a, size(c)); end
if isscalar(b), b = repmat(b, size(c)); end
r = b;
r(c) = a(c);
end

function y = v_buttrlcf(S, f)
if S.fcut == 0
    y = ones(size(f), 'single');
    return
end
y = single(1.0) ./ (single(1.0) + smsim.powf(S.fcut ./ f, S.two_norder));
y = wh(f == 0, single(0.0), y);
end

function y = v_high_cut(S, f)
F = @single;
if S.itype == 0
    y = ones(size(f), 'single');
    return
end
if S.itype == 1
    core = smsim.powf(F(0.5) * (F(1.0) + smsim.cosf(S.pi_ * (f - S.fhc1) / (S.fhc2 - S.fhc1))), S.eta_hc);
else
    core = smsim.powf(smsim.cosf(F(0.5) * S.pi_ * (f - S.fhc1) / (S.fhc2 - S.fhc1)), S.eta_hc);
end
y = wh(f <= S.fhc1, F(1.0), wh(f >= S.fhc2, F(0.0), core));
end

function y = v_spect_shape(S, f)
F = @single;
n = S.numsource;
fa = S.fa; fb = S.fb; am = S.am;
one = F(1.0);
pw = @smsim.powf;
if n == 1
    sa = one ./ pw(one + pw(f / fa, S.pf_a), S.pd_a);
    sb = one;
elseif n == 2 || n == 8
    t = f / fb;
    sb = one ./ pw(one + t .* t, F(0.25));
    t = f / fa;
    sa = one ./ pw(one + t .* t, F(0.75));
elseif any(n == [3 4 6 9 10])
    sb = one;
    ta = f / fa; tb = f / fb;
    sa = (one - am) ./ (one + ta .* ta) + am ./ (one + tb .* tb);
elseif n == 5
    pda = one / F(8.0);
    pfa = one / pda;
    sa = one ./ pw(one + pw(f / fa, pfa), pda);
    sb = one ./ pw(one + pw(f / fb, pfa), pda);
elseif n == 7
    sa = wh(f >= fa, fa ./ f, one);
    t = f / fb;
    sb = one ./ smsim.sqrtf(one + t .* t);
elseif n == 11 || n == 13
    pf_a = S.pf_a; pd_a = S.pd_a; pf_b = S.pf_b; pd_b = S.pd_b;
    if n == 13, pf_a = F(4.0); pd_a = F(0.25); pf_b = F(4.0); pd_b = F(0.25); end
    sa = one ./ pw(one + pw(f / fa, pf_a), pd_a);
    sb = one ./ pw(one + pw(f / fb, pf_b), pd_b);
else   % 12
    sb = one;
    sa = ((one - am) ./ pw(one + pw(f / fa, S.pf_a), S.pd_a) + am ./ pw(one + pw(f / fb, S.pf_b), S.pd_b));
end
y = sa .* sb;
if isscalar(y) && ~isscalar(f), y = repmat(y, size(f)); end
end

function y = v_crustal(S, f)
F = @single;
famp = S.famp; amp = S.amp; n = S.namps;
if n > 1 && all(famp(2:n) > famp(1:n-1))
    [~, ~, bin] = histcounts(f, [double(famp(:)); Inf]);   % bin = number of knots <= f, the 1-based lower knot
    jj = max(1, min(n - 1, bin));
    f0 = famp(jj); f1 = famp(jj + 1); a0 = amp(jj); a1 = amp(jj + 1);
    f0 = reshape(f0, size(f)); f1 = reshape(f1, size(f)); a0 = reshape(a0, size(f)); a1 = reshape(a1, size(f));
    slope = smsim.log10f(a1 ./ a0) ./ (f1 - f0);
    mid = a0 .* smsim.powf(F(10.0), slope .* (f - f0));
    mid(isnan(f)) = F(NaN);
else   % a table that is not strictly increasing: the bisection of locate, element by element
    mid = zeros(size(f), 'single');
    for k = 1:numel(f), mid(k) = S.crustal_amp_factor(f(k)); end
end
y = wh(f <= famp(1), amp(1), wh(f >= famp(n), amp(n), mid));
end

function y = v_q(S, f)
F = @single;
if S.fr1 < 0
    eta = S.s1 + S.ft1 * smsim.tanhf(S.amag - S.ft2);
    y = S.qr1 * smsim.powf(f, eta);
else
    y = wh(f <= S.ft1, S.qr1 * smsim.powf(f / S.fr1, S.s1), ...
        wh(f >= S.ft2, S.qr2 * smsim.powf(f / S.fr2, S.s2), S.qt1 * smsim.powf(f / S.ft1, S.st)));
end
y = wh(f == 0, F(9999.0), y);
end

function y = v_dimin(S, f)
F = @single;
if S.fr1 == -1.0, dist = S.rrup; else, dist = S.rmod; end
akappaq = dist ./ (S.c_q * v_q(S, f));
kappa = S.akappa + S.dkappadmag * (S.amag - S.amagkref);
e = smsim.expf(-(S.pi_ * (kappa + akappaq) .* f));
if S.fm == 0
    y = e;
else
    y = e ./ smsim.sqrtf(F(1.0) + smsim.powf(f / S.fm, F(8.0)));
end
end

function y = v_gsprd_pwr(S, f, r, r1)
if r > r1
    y = repmat(S.eta_gt, size(f));
    return
end
lf = S.eta_lf; hf = S.eta_hf;
mid = lf - ((lf - hf) / smsim.logf(S.gft2 / S.gft1)) * smsim.logf(f / S.gft1);
y = wh(f <= S.gft1, lf, wh(f > S.gft1 & f <= S.gft2, mid, hf));
end

function y = v_gsprd_freq(S, f)
F = @single;
opt = S.gopt;
r = S.rmod;
one = F(1.0);
r_ref = S.r_ref;
pw = @smsim.powf;
pidiv2 = F(1.570796);
if opt == 1
    r1 = smsim.fmin(r, F(60.0));
    r2 = smsim.fmax(r / F(60.0), one);
    b = wh(f <= 1.0, F(-0.6), wh(f >= F(3.162), F(-0.1), F(-0.6) + smsim.log10f(f)));
    x = F(0.7) * smsim.expf(b * (r - one));
    delta = F(0.7) - wh(F(0.7) < x, F(0.7), x);
    g = -(F(1.6) * smsim.log10f(r1)) - F(0.5) * smsim.log10f(r2) + delta;
    y = pw(F(10.0), g);
elseif opt == 2
    r_ref = one;
    r1 = S.r1;
    if r <= r_ref
        y = repmat(one / r, size(f));
    elseif r_ref < r && r <= r1
        y = pw(r / r_ref, v_gsprd_pwr(S, f, r, r1));
    else
        y = pw(r1 / r_ref, v_gsprd_pwr(S, f, r1, r1)) .* pw(r / r1, v_gsprd_pwr(S, f, r, r1));
    end
elseif opt == 3
    rt = smsim.fmin(F(70.0), F(70.0) - smsim.fmin(F(57.2) * smsim.log10f(f / F(2.0)), F(40.0)));
    y = wh(r < rt, pw(r_ref / r, F(1.3)), pw(r_ref ./ rt, F(1.3)) .* pw(rt / r, F(0.5)));
else   % options 4 and 5
    h4 = S.r1;
    r_hinge = F(50.0);
    tc = smsim.fmax(one - F(1.429) * smsim.log10f(smsim.fmax(f, one)), F(0.0));
    c13m1 = pw(F(10.0), F(1.3) - one);
    if r <= r_hinge
        if r <= h4
            clf = F(0.2) * smsim.cosf(pidiv2 * (r - h4) / (one - h4));
        else
            clf = F(0.2) * smsim.cosf(pidiv2 * (smsim.fmin(r, r_hinge) - h4) / (r_hinge - h4));
        end
        if opt == 4
            y = pw(F(10.0), tc * clf) * pw(r_ref / r, F(1.3));
        elseif r < 10.0
            y = pw(F(10.0), tc * clf) * pw(r_ref / r, one);
        else
            y = c13m1 * pw(F(10.0), tc * clf) * pw(r_ref / r, F(1.3));
        end
    else
        if opt == 4
            g = pw(r_ref / r_hinge, F(1.3)) * pw(r_hinge / r, F(0.5));
        else
            g = c13m1 * pw(r_ref / r_hinge, F(1.3)) * pw(r_hinge / r, F(0.5));
        end
        y = repmat(g, size(f));
    end
end
if isscalar(y) && ~isscalar(f), y = repmat(y, size(f)); end
end

function y = v_harmoscf(S, f)
F = @single;
idva = S.idva; twopi = S.h_twopi; fosc = S.fosc; damp = S.damp;
if idva == 0
    t = twopi * f;
    dum = t .* t / (twopi * twopi);
elseif idva == 2
    dum = F(1.0) / (twopi * twopi);
else
    dum = F(0.0);
end
a = fosc * fosc - f .* f;
b = F(2.0) * f * fosc * damp;
y = dum ./ smsim.sqrtf(a .* a + b .* b);
if isscalar(y) && ~isscalar(f), y = repmat(y, size(f)); end
end
