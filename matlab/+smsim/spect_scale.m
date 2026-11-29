function scale = spect_scale(p, amag, prev_stress)
%SPECT_SCALE  Source moment, stress and corner frequencies for magnitude amag. Ports spect_scale.
%   p is a Params struct (smsim.read_params). Returns the SourceScale struct with fields amag, am0 (dyne-cm),
%   stress (bars), fa, fb (Hz), am0b_m0 (moment ratio, epsilon, of the additive two-corner sources), numsource,
%   pf_a, pd_a, pf_b, pd_b. Units follow SMSIM: beta in km/s.
%   Fortran behaviour kept on purpose:
%     istress_model is forced to 4 for numsource 13.
%     Sources 2, 11 and 12 recompute stress from stressc, dlsdm and amagc. After stress models 3 and 4 Fortran has
%     overwritten stressc with the new stress, so stressc is that stress here too. After stress model 2 stressc is
%     the params-file value (zero, since get_params sets it only for model 1), which gives zero stress and
%     meaningless corner frequencies for those three sources, as in Fortran.
%     istress_model outside 1 to 4 has no branch in Fortran: stress keeps the value it had in COMMON, which is
%     prev_stress (the stress of the previous call, 0 at program start, the default).
%     Source 13 sets pf_a, pd_a, pf_b, pd_b to 4, 0.25, 4, 0.25.
%   Stops (printed message, smsim:FortranStop:Value) for an illegal numsource and for source 12 with stress below
%   the minimum for a defined fb. Every quantity is single in the Fortran order of the statements, with powf, expf,
%   log10f and coshf of the C runtime, so am0, stress and the corner frequencies equal the Fortran values bit for bit.
if nargin < 3, prev_stress = 0; end
F = @single;
pw = @smsim.powf;
ten = F(10);
third = F(1) / F(3);
c4906 = 4.906e6;   % exactly representable in REAL
m = F(amag);
am0 = pw(ten, F(1.5) * m + F(16.05));
am0b_m0 = F(0);
beta = F(p.beta);
c4906b = F(c4906) * beta;
if p.numsource == 13, istress_model = 4; else, istress_model = p.istress_model; end
stressc = F(p.stressc); dlsdm = F(p.dlsdm); amagc = F(p.amagc);
fa = F(0); fb = F(0); stress = F(prev_stress);

switch istress_model
    case 1
        stress = stressc * pw(ten, dlsdm * (m - amagc));
    case 2
        stress = F(p.scoeff01) * pw(m, F(p.scoeff02)) * smsim.expf(F(p.scoeff03) * m);
    case 3
        dztor = F(0);   % as in Fortran ("for now")
        lnds = F(p.scoeff01) + F(p.scoeff02) * smsim.fmin(m - F(5), F(0)) ...
            + (F(p.scoeff03) + F(p.scoeff04) / smsim.coshf(F(2) * smsim.fmax(m - F(4.5), F(0)))) * dztor;
        stress = smsim.expf(lnds);
        stressc = stress;
    case 4
        alogxi = smsim.log10f(c4906b) - F(16.05) / F(3) - F(0.5) * m;
        if m <= F(5.3)
            fc1c2a = F(1.474) + F(3.250); fc1c2b = F(-0.415) + F(-0.500);
        else
            fc1c2a = F(2.375) + F(3.250); fc1c2b = F(-0.585) + F(-0.500);
        end
        stress = pw(ten, F(-3) * alogxi + F(1.5) * (fc1c2a + fc1c2b * m));
        stressc = stress;
    otherwise
        stress = F(prev_stress);   % no CASE in Fortran: stress is unchanged
end

n = p.numsource;
switch n
    case 1
        fa = c4906b * pw(stress / am0, third);
        fb = fa;
    case 2   % Joyner
        am0c = pw(ten, F(1.5) * amagc + F(16.05));
        stress = stressc * pw(ten, dlsdm * (m - amagc));
        rat = stress / am0;
        dum = F(c4906);
        if am0 > am0c, rat = stress / am0c; end
        fbdfa = F(p.fbdfa);
        fb = (dum * beta) * pw(fbdfa, F(0.75)) * pw(rat, third);
        fa = (dum * beta) * pw(stress, third) * pw(am0c, F(1) / F(6)) * pw(fbdfa, F(-0.25)) * pw(am0, F(-0.5));
        if am0 < am0c, fa = fb / fbdfa; end
    case 3   % Atkinson 1993
        if m > F(4)
            fa = p10(2.41, -0.533, m); fb = p10(1.43, -0.188, m); am0b_m0 = p10(2.52, -0.637, m);
        else
            fb = p10(2.678, -0.5, m); fa = fb; am0b_m0 = F(1);
        end
    case 4   % Atkinson and Silva 1996
        if m > F(4.6)
            fa = p10(2.181, -0.496, m); fb = p10(1.778, -0.302, m); am0b_m0 = p10(3.440, -0.746, m);
        else
            fb = p10(2.689, -0.5, m); fa = fb; am0b_m0 = F(1);
        end
    case 5   % Haddon
        fa = pw(ten, F(0.3) - F(0.5) * (m - F(4)));
        fb = pw(ten, F(1.4) - F(0.5) * (m - F(4)));
    case 6   % AB98-Ca
        if m > F(4.8)
            fa = p10(2.181, -0.496, m); fb = p10(1.308, -0.227, m); am0b_m0 = p10(3.223, -0.670, m);
        else
            fb = p10(2.617, -0.5, m); fa = fb; am0b_m0 = F(1);
        end
    case 7   % Boatwright and Choy
        fa = p10(3.409, -0.681, m);
        fb = p10(1.495, -0.319, m);
        if m <= F(5.3)
            fa = F(0.634) * pw(ten, F(0.5) * (F(5.3) - m));
            fb = fa;
        end
    case 8   % Joyner ENA
        fa = p10(2.312, -0.5, m);
        fb = p10(3.609, -0.5, m);
    case 9   % Atkinson and Silva 2000
        if m > F(2.4)
            fa = p10(2.181, -0.496, m); fb = p10(2.41, -0.408, m); am0b_m0 = p10(0.605, -0.255, m);
        else
            fb = pw(ten, F(1.431) - F(0.5) * (m - F(2.4)));
            fa = fb;
            am0b_m0 = F(1);
        end
    case 10  % Atkinson 2005
        fa = p10(2.41, -0.533, m); fb = p10(2.06, -0.345, m); am0b_m0 = p10(1.2, -0.3, m);
    case 11  % general multiplicative two-corner
        stress = stressc * pw(ten, dlsdm * (m - amagc));
        fc = c4906b * pw(stress / am0, third);
        fa = pw(ten, F(p.c1_fa) + F(p.c2_fa) * (m - F(p.amagc4fa)));
        fb = pw(fc * fc / pw(fa, F(p.pf_a) * F(p.pd_a)), F(1) / (F(p.pf_b) * F(p.pd_b)));
    case 12  % general additive two-corner
        stress = stressc * pw(ten, dlsdm * (m - amagc));
        fc = c4906b * pw(stress / am0, third);
        if m < F(p.mag4eps1)
            fa = fc; fb = fc; am0b_m0 = F(1);
        else
            fa = pw(ten, F(p.c1_fa) + F(p.c2_fa) * (m - F(p.amagc4fa)));
            eps_ = pw(ten, F(p.c1_eps) + F(p.c2_eps) * (m - F(p.amagc4eps)));
            am0b_m0 = eps_;
            if eps_ < F(1)
                t = smsim.sqrtf(F(1) - eps_) / c4906b * fa;
                ds_min = t * t * t * am0;
                if stress < ds_min
                    smsim.fstop({[smsim.ld_str(' WARNING: for source 12, stress = ') smsim.ld_real(stress)], ...
                        [smsim.ld_str(' is less than the minimum stress of ') smsim.ld_real(ds_min)], ...
                        [smsim.ld_str(' for fa and eps = ') smsim.ld_real(fa) smsim.ld_real(eps_)], ...
                        smsim.ld_str(' QUITTING because fb is undefined!!!')});
                end
            end
            fb = smsim.sqrtf((fc * fc - (F(1) - eps_) * (fa * fa)) / eps_);
        end
    case 13  % Ji and Archuleta (2020) JA19_2S
        if m <= F(5.3), fa = p10(1.474, -0.415, m); else, fa = p10(2.375, -0.585, m); end
        fb = p10(3.250, -0.500, m);
    otherwise
        smsim.fstop({[' !!!!!! numsource = ' smsim.i_(5, n) ', .ne. legal value; quitting !!!!!!']});
end

if n == 13
    pf_a = 4; pd_a = 0.25; pf_b = 4; pd_b = 0.25;
else
    pf_a = p.pf_a; pd_a = p.pd_a; pf_b = p.pf_b; pd_b = p.pd_b;
end
scale = struct('amag', amag, 'am0', double(am0), 'stress', double(stress), 'fa', double(fa), 'fb', double(fb), ...
    'am0b_m0', double(am0b_m0), 'numsource', n, 'pf_a', pf_a, 'pd_a', pd_a, 'pf_b', pf_b, 'pd_b', pd_b);
end

function v = p10(a, b, m)
% 10.0**(a + b*m) in REAL, with a + b*m a REAL sum, each operation rounded to single (powf of the C runtime).
v = smsim.powf(single(10), single(a) + single(b) * m);
end
