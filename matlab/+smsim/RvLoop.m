classdef RvLoop < handle
    %RVLOOP  Core of the random-vibration loop drivers tmrsk_loop_rv_drvr, TSKfromLoop.MRfromFile.rv_drvr and
    %   tmrsk_loop_rv_drvr_for_random_samples_of_Sea22_Q_params: the port of tmrs_loop_rv_drvr_core. Ports looprv.RvLoop.
    %   st = smsim.RvLoop(p, damp, less_output, fid_col, fid_sum, samples)
    %     p            the Params struct that the driver edits (akappa, stress, ...), kept as the property st.p
    %     damp         oscillator damping (fraction of critical)
    %     less_output  true writes the subset of columns
    %     fid_col, fid_sum   open files of the column and summary output
    %     samples      [] or an N x 4 array (Q0, eta_a, eta_b, eta_g) for the Sea22 driver
    %   st.prepare(amag, rjb, h4rjb2rrup)   rrup = sqrt(rjb^2 + h^2), rmod = rmod_calc(...) for the point, as the driver does
    %   st.point(perosc)                    computes one T, M, R point and writes its column line(s) and summary line
    %   st.fup                              upper frequency of the moment integrals (set by the driver, see smsim.rv_get_fup_write)
    %   The Fortran drivers pass everything through COMMON blocks. Here st.p plays the part of the COMMON values that
    %   the drivers overwrite (akappa, dkappadmag, amagkref, stressc, istress_model, dlsdm and, in the Sea22 driver,
    %   fr1 ... s2), and the object keeps the values that the previous call of gm_rv left in COMMON. Those matter when
    %   gm_rv returns early (a magnitude or distance outside the BT table): the columns that it did not set keep the
    %   values of the call before, as in Fortran. Before the first call they are zero. gsprd_freq overwrites r_ref
    %   or r1_dmb_gsprd in the parameters, which st.p keeps.
    properties
        p
        damp
        less
        fid_col
        fid_sum
        samples
        fup = 0.0
        stale
        amag = 0.0
        rjb = 0.0
        h = 0.0
        rrup = 0.0
        rmod = 0.0
        f_ff = 0.0
        common
    end
    properties (Constant)
        STALE_NAMES = {'dursource_calc', 'durpath_calc', 'durex', 'trms', 'avib', 'avib_bj84', 'avib_lp99', ...
            'rms_from_get_motion', 'anz', 'amom0', 'amom1', 'amom2', 'amom4', 'deltay', 'pk_rms_dk80_eq2', ...
            'pk_rms_cl_eq68', 'pk_dk80_eq2', 'pk_dk_2', 'pk_cl_eq68'}
        FMT_LESS_NEG = ['(1x,f5.3, 1x,es11.4, 1x,es11.4, 1x,f6.3, 1x,f7.2, 1x,f5.2, 1x,f7.2, 1x,f8.3, 1x,f7.2, 1x,f6.4,' ...
            ' 8x,i2, 1x,f8.2, 11x,es13.6, 13x,es13.6)']
        FMT_LESS_POS = ['(1x,f5.3, 1x,es11.5, 1x,es11.5, 1x,f6.3, 1x,f7.2, 1x,f5.2, 1x,f7.2, 1x,f8.3, 1x,f7.2, 1x,f6.4,' ...
            ' 8x,i2, 1x,f8.2, 11x,es13.6, 13x,es13.6)']
        FULL_TAIL = [' 1x,f6.3, 1x,f7.2, 1x,f5.2, 1x,f7.2, 1x,f8.3, 1x,f7.2, 1x,f6.4, 8x,i2, 1x,f8.2, 15x,es10.3, 13x,es10.3,' ...
            ' 15x,es10.3, 14x,es10.3, 11x,es13.6, 13x,es13.6, 1x,f7.3, 1x,f7.3, 5x,es10.3, 3x,es10.3, 1x,es10.3,' ...
            ' 2x,es10.3, 1x,es12.5, 1x,es12.5, 1x,es12.5, 1x,es12.5, 1x,es12.5, 1x,es12.5, 1x,es12.5, 1x,es10.3,' ...
            ' 20x,es10.3, 18x,es10.3, 13x,i6, 1x,f9.2, 1x,es11.4, 1x,es11.4, 1x,es11.4, 1x,es11.4, 1x,es11.4,' ...
            ' 16x,f5.2, 19x,es10.3, 1x,es10.3, 50x,es10.3, 1x,f8.2)']
        FMT_HEAD_LESS = '(2x,a, 6x,a, 6x,a, 6x,a, 5x,a, 5x,a, 4x,a, 5x,a, 5x,a, 5x,a, 1x,a, 3x,a, 1x,a, 1x,a)'
        FMT_HEAD_FULL = ['(2x,a, 6x,a, 6x,a, 6x,a, 5x,a, 5x,a, 4x,a, 5x,a, 5x,a, 5x,a, 1x,a, 3x,a, 1x,a, 1x,a, 1x,a, 1x,a,' ...
            ' 1x,a, 1x,a, 1x,a, 1x,a, 1x,a, 1x,a, 1x,a, 1x,a, 1x,a, 6x,a, 7x,a, 1x,a, 4x,a, 4x,a, 4x,a, 6x,a,' ...
            ' 1x,a, 1x,a, 1x,a, 7x,a, 7x,a, 7x,a, 7x,a, 7x,a, 4x,a, 1x,a, 1x,a, 6x,a, 1x,a, 8x,a)']
    end
    methods (Static)
        function s = fmt_full(sea, neg)
            if neg, head = '(1x,f5.3, 1x,es11.4, 1x,es11.4,'; else, head = '(1x,f5.3, 1x,es11.5, 1x,es11.5,'; end
            s = [head smsim.RvLoop.FULL_TAIL];
            if sea && ~neg, s = ['(2x,i5,' s(2:end)]; end
        end
        function s = fmt_less(sea, neg)
            if neg, s = smsim.RvLoop.FMT_LESS_NEG; else, s = smsim.RvLoop.FMT_LESS_POS; end
            if sea && ~neg
                s = ['(2x,i5,' s(2:end - 1) ', 5(1x,es10.3))'];
            end
        end
    end
    methods
        function obj = RvLoop(p, damp, less_output, fid_col, fid_sum, samples)
            if nargin < 6, samples = []; end
            obj.p = p;
            obj.damp = double(single(damp));
            obj.less = less_output;
            obj.fid_col = fid_col;
            obj.fid_sum = fid_sum;
            obj.samples = samples;
            obj.stale = struct();
            for k = 1:numel(smsim.RvLoop.STALE_NAMES), obj.stale.(smsim.RvLoop.STALE_NAMES{k}) = 0.0; end
            obj.stale.na_dk80_eq2 = 0;
            obj.common = smsim.RvCommon();
            obj.common.keep_unset = true;
        end

        function prepare(obj, amag, rjb, h4rjb2rrup)
            %PREPARE  The driver statements before the core: rrup = sqrt(rjb**2 + h**2), r = rrup, rmod = rmod_calc(...).
            F = @single;
            obj.amag = double(F(amag)); obj.rjb = double(F(rjb)); obj.h = double(F(h4rjb2rrup));
            rj = F(obj.rjb); hh = F(obj.h);
            obj.rrup = double(smsim.sqrtf(rj * rj + hh * hh));
            [rm, ff] = smsim.rmod_calc(obj.rrup, obj.amag, obj.p);
            obj.rmod = double(F(rm)); obj.f_ff = double(F(ff));
        end

        function absorb(obj, res)
            %ABSORB  Keep the values gm_rv set. A field that gm_rv did not reach ([]) keeps its old value: after an early
            %   return (res.gmsim < 0, a BT table out of range) everything it had not yet set, and for PGA and PGV the
            %   oscillator-only avib values.
            early = res.gmsim < 0.0;
            for k = 1:numel(smsim.RvLoop.STALE_NAMES)
                n = smsim.RvLoop.STALE_NAMES{k};
                if ~isempty(res.(n)), obj.stale.(n) = res.(n); end
            end
            if ~(early && isempty(res.pk_rms_dk80_eq2))
                obj.stale.na_dk80_eq2 = res.na_dk80_eq2;
            end
        end

        function point(obj, perosc)
            %POINT  Core for one period perosc at the point set by prepare().
            F = @single;
            perosc = F(perosc);
            damp = F(obj.damp);
            if perosc == -1.0
                iaorins = 1; idva = 1;
            elseif perosc == 0.0
                iaorins = 1; idva = 2;
            elseif perosc > 0.0
                iaorins = 2; idva = 0;
            elseif perosc == -2.0
                iaorins = 3; idva = 0;
            elseif perosc == -3.0
                iaorins = 4; idva = 0;
            else
                smsim.fstop([' *** perosc = ' strtrim(smsim.ld_line(perosc)) ' is invalid; QUITTING ***']);
            end
            if isempty(obj.samples), nsamp = 1; else, nsamp = size(obj.samples, 1); end
            run = [];
            for isample = 1:nsamp
                if ~isempty(obj.samples)
                    s = obj.samples(isample, :);
                    obj.p.fr1 = -1.0; obj.p.qr1 = s(1); obj.p.s1 = s(2); obj.p.ft1 = s(3); obj.p.ft2 = s(4);
                    obj.p.fr2 = 0.0; obj.p.qr2 = 0.0; obj.p.s2 = 0.0;
                end
                run = smsim.setup_run(obj.p, obj.amag, obj.rrup, 'rjb', obj.rjb, 'rrup', obj.rrup, ...
                    'h4rjb2rrup', obj.h, 'iaorins', iaorins, 'idva', idva, 'damp', double(damp));
                obj.common.override = obj.stale;
                [res, run2] = smsim.gm_rv(run, obj.fup, double(perosc), obj.common);
                obj.p = run2.params;
                obj.absorb(res);
                obj.p = smsim.td_loop_helpers('update_stressc', obj.p, obj.amag);
                obj.write_cols(res, run, perosc, iaorins, isample);
            end
            % the summary line follows the loop over samples (the loop is the whole body in the other drivers)
            obj.sum_line(perosc, run);
        end

        function write_cols(obj, res, run, perosc, iaorins, isample) %#ok<INUSD>
            F = @single;
            p = obj.p; st = obj.stale;
            ynull = res.gmsim < 0.0;
            twopi = F(smsim.constants().TWOPI);
            psa = -999.9; psag = -999.9; psv = -999.9; sd = -999.9;
            gmim_g = -999.9; gmim_cgs = -999.9;
            if perosc == -1.0
                if ynull, pgv_dk80 = -999.9; else, pgv_dk80 = st.pk_dk80_eq2; end
                psv = pgv_dk80; gmim_g = psv; gmim_cgs = psv;
                freqosc = -1.0;
            elseif perosc == 0.0
                if ynull
                    psa = -999.9; psag = -9.99; gmim_g = -9.99; gmim_cgs = -999.9;
                else
                    psa = st.pk_dk80_eq2; psag = double(F(psa) / F(981.0));
                    gmim_g = psag; gmim_cgs = psa;
                end
                freqosc = 999.99;
            elseif perosc > 0.0
                if ynull
                    psa = -999.9; psag = -9.99; gmim_g = -9.99; gmim_cgs = -999.9;
                else
                    psv = st.pk_dk80_eq2;
                    psa = double(F(twopi / perosc) * F(psv));
                    psag = double(F(psa) / F(981.0));
                    gmim_g = psag; gmim_cgs = psa;
                    sd = double(F(perosc / twopi) * F(psv));
                end
                freqosc = double(F(1.0) / perosc);
            elseif perosc == -2.0
                psv = st.pk_dk80_eq2; gmim_g = psv; gmim_cgs = psv; freqosc = -2.0;
            else   % -3
                psv = st.pk_dk80_eq2; gmim_g = psv; gmim_cgs = psv; freqosc = -3.0;
            end
            numsource = p.numsource;
            sea = ~isempty(obj.samples);
            if sea, stress_codes = [1 2 11 12]; else, stress_codes = [1 2 11 12 13]; end
            if any(numsource == stress_codes), stress_out = run.scale.stress; else, stress_out = 0.0; end
            damp = F(obj.damp);
            durosc = double(F(perosc) / (twopi * damp));
            if psa <= 0.0
                log_psa = -999.9; log_psag = -999.9;
            else
                log_psa = double(smsim.log10f(F(psa))); log_psag = double(smsim.log10f(F(psag)));
            end
            if perosc <= 0
                q4t = -999.0;
            else
                S = smsim.Spect32(run);
                q4t = double(S.q(F(1.0) / perosc));
            end
            fa = run.scale.fa; fb = run.scale.fb;
            durex = F(st.durex); trms = F(st.trms);
            base = {obj.damp, double(perosc), freqosc, obj.amag, obj.rjb, obj.h, obj.rrup, obj.f_ff, obj.rmod, p.akappa, ...
                int32(numsource), stress_out};
            sea_pos = sea && perosc >= 0.0;   % in the Sea22 driver only the perosc >= 0 lines have isample
            head = {};
            if sea_pos, head = {int32(isample)}; end
            if obj.less
                if perosc < 0.0, spec = smsim.RvLoop.fmt_less(false, true); else, spec = smsim.RvLoop.fmt_less(sea, false); end
                tail = {};
                if sea_pos, tail = {p.qr1, p.s1, p.ft1, p.ft2, p.c_q}; end
                txt = smsim.ffmt(spec, head{:}, base{:}, gmim_g, gmim_cgs, tail{:});
            else
                if perosc < 0.0, spec = smsim.RvLoop.fmt_full(false, true); else, spec = smsim.RvLoop.fmt_full(sea, false); end
                vals = {psa, psag, psv, sd, gmim_g, gmim_cgs, fa, fb, st.dursource_calc, st.durpath_calc, double(durex), ...
                    double(trms), double(F(trms) / F(durex)), double(F(perosc) / F(durex)), durosc, ...
                    double(F(durosc) / F(durex)), st.avib, st.avib_bj84, st.avib_lp99, ...
                    st.rms_from_get_motion, log_psa, log_psag, int32(st.na_dk80_eq2), st.anz, st.amom0, ...
                    st.amom1, st.amom2, st.amom4, st.deltay, st.pk_rms_dk80_eq2, run.gs.slope, ...
                    run.gs.gsprd, st.pk_rms_cl_eq68, q4t};
                txt = smsim.ffmt(spec, head{:}, base{:}, vals{:});
            end
            fprintf(obj.fid_col, '%s\n', txt);
        end

        function sum_line(obj, perosc, run)
            fid = obj.fid_sum;
            fprintf(fid, '\n');
            fprintf(fid, '%s\n', ' damp, perosc, amag, rjb, rrup, r, f_ff, rmod, stress = ');
            fprintf(fid, '%s\n', smsim.ld_line(obj.damp, double(perosc), obj.amag, obj.rjb, obj.rrup, obj.rrup, obj.f_ff, ...
                obj.rmod, run.scale.stress));
        end
    end
end
