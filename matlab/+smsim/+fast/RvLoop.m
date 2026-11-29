classdef RvLoop < smsim.RvLoop
    %RVLOOP  smsim.RvLoop with the fast random-vibration path: point() calls smsim.rv_gm_fast (vectorised double moments and
    %   peak factors) instead of smsim.gm_rv. Same constructor, methods, column and summary files and Fortran COMMON side
    %   effects as smsim.RvLoop (the stale values, the stress and the gsprd changes). st = smsim.fast.RvLoop(p, damp,
    %   less_output, fid_col, fid_sum, samples).
    methods (Static)
        function n = blocks_committed(add)
            %BLOCKS_COMMITTED  The number of blocks written by commit() so far (add: increase it, -1 resets it to 0). For tests.
            persistent count
            if isempty(count), count = 0; end
            if nargin > 0, if add < 0, count = 0; else, count = count + add; end, end
            n = count;
        end
    end
    methods
        function obj = RvLoop(varargin)
            obj@smsim.RvLoop(varargin{:});
        end
        function point(obj, perosc)
            %POINT  Core for one period perosc at the point set by prepare() (see smsim.RvLoop.point).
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
                [res, run2] = smsim.rv_gm_fast(run, obj.fup, double(perosc), obj.common);
                obj.p = run2.params;
                obj.absorb(res);
                obj.p = smsim.td_loop_helpers('update_stressc', obj.p, obj.amag);
                obj.write_cols(res, run, perosc, iaorins, isample);
            end
            obj.sum_line(perosc, run);
        end

        function blk = block(obj, pers)
            %BLOCK  The results of the periods pers at the point set by prepare(), computed at once (smsim.rv_moments_osc,
            %   smsim.rv_moments_gm, smsim.rv_motion_osc), with the text of their column lines. Periods above 0 are oscillators,
            %   -1 is the peak velocity and 0 the peak acceleration. With a Sea22 sample set each period has one line per sample
            %   (period by period, as point() writes them). Returns [] when the periods must go through point() one at a time:
            %   another period (-2, -3, below -1), a call that changes the parameters (the gsprd option 2 with r_ref /= 1, a
            %   stress that depends on magnitude) or a period for which the batch code declines. blk.col is the text of the
            %   column lines, blk.stress the stress of the summary line, blk.stale, blk.na and blk.p the values that point()
            %   would leave in COMMON and in the parameters. commit(blk) writes the lines.
            F = @single;
            blk = [];
            if ~isempty(getenv('SMSIM_NO_BLOCK')), return, end   % for tests: every point goes through point()
            pers = F(pers(:));
            isosc = pers > 0 & isfinite(pers);
            ispgv = pers == -1;
            ispga = pers == 0;
            if isempty(pers) || ~all(isosc | ispgv | ispga), return, end
            sea = ~isempty(obj.samples);
            if sea, nsamp = size(obj.samples, 1); else, nsamp = 1; end
            damp = F(obj.damp);
            po = double(pers);
            n = numel(po);
            idva = zeros(n, 1); idva(ispgv) = 1; idva(ispga) = 2;
            bs = cell(1, nsamp); runs = cell(1, nsamp); ps = cell(1, nsamp);
            p = obj.p;
            for is = 1:nsamp
                if sea
                    sm = obj.samples(is, :);
                    p.fr1 = -1.0; p.qr1 = sm(1); p.s1 = sm(2); p.ft1 = sm(3); p.ft2 = sm(4);
                    p.fr2 = 0.0; p.qr2 = 0.0; p.s2 = 0.0;
                end
                run = smsim.setup_run(p, obj.amag, obj.rrup, 'rjb', obj.rjb, 'rrup', obj.rrup, ...
                    'h4rjb2rrup', obj.h, 'iaorins', 2, 'idva', 0, 'damp', double(damp));
                p1 = smsim.td_loop_helpers('update_stressc', smsim.gsprd_freq_side_effects(run).params, obj.amag);
                if ~isequal(p1, p), return, end
                m = NaN(n, 4);
                if any(isosc), m(isosc, :) = smsim.rv_moments_osc(run, obj.fup, 1 ./ po(isosc)); end
                for iv = 1:2
                    if any(idva == iv), m(idva == iv, :) = repmat(smsim.rv_moments_gm(run, obj.fup, iv), nnz(idva == iv), 1); end
                end
                if any(isnan(m(:))), return, end
                b = smsim.rv_motion_osc(run, po, m, idva);
                if ~b.ok || any(b.gmsim < 0), return, end
                bs{is} = b; runs{is} = run; ps{is} = p;
            end
            % avib, avib_bj84 and avib_lp99 are left alone by a call of ground motion: the value of the call before stays,
            % in the order of the lines (period by period, sample by sample)
            for nm = {'avib', 'avib_bj84', 'avib_lp99'}
                prev = obj.stale.(nm{1});
                for k = 1:n
                    for is = 1:nsamp
                        v = bs{is}.(nm{1})(k);
                        if isnan(v), bs{is}.(nm{1})(k) = prev; else, prev = v; end
                    end
                end
            end
            twopi = F(smsim.constants().TWOPI);
            neg = pers < 0;
            numsource = obj.p.numsource;
            if sea, stress_codes = [1 2 11 12]; else, stress_codes = [1 2 11 12 13]; end
            Xs = cell(1, nsamp);
            for is = 1:nsamp
                b = bs{is}; run = runs{is}; q = ps{is};
                gm = b.pk_dk80_eq2;
                psa = repmat(-999.9, n, 1); psag = psa; psv = psa; sd = psa;
                psv(isosc) = gm(isosc);
                psa(isosc) = double(F(twopi ./ pers(isosc)) .* F(gm(isosc)));
                psag(isosc) = double(F(psa(isosc)) ./ F(981.0));
                sd(isosc) = double(F(pers(isosc) ./ twopi) .* F(gm(isosc)));
                psv(ispgv) = gm(ispgv);
                psa(ispga) = gm(ispga);
                psag(ispga) = double(F(psa(ispga)) ./ F(981.0));
                gmim_g = psag; gmim_cgs = psa;
                gmim_g(ispgv) = gm(ispgv); gmim_cgs(ispgv) = gm(ispgv);
                freqosc = repmat(999.99, n, 1); freqosc(ispgv) = -1.0;
                freqosc(isosc) = double(F(1.0) ./ pers(isosc));
                if any(numsource == stress_codes), stress_out = run.scale.stress; else, stress_out = 0.0; end
                const = repmat([obj.damp 0 0 obj.amag obj.rjb obj.h obj.rrup obj.f_ff obj.rmod q.akappa numsource stress_out], n, 1);
                const(:, 2) = po; const(:, 3) = freqosc;
                if obj.less
                    X = [const, gmim_g, gmim_cgs];
                    if sea, X = [X, repmat([q.qr1 q.s1 q.ft1 q.ft2 q.c_q], n, 1)]; end
                else
                    durex = F(b.durex); trms = F(b.trms);
                    durosc = double(F(pers) ./ (twopi * damp));
                    logpsa = repmat(-999.9, n, 1); logpsag = logpsa;
                    pos = psa > 0;
                    logpsa(pos) = double(smsim.log10f(F(psa(pos)))); logpsag(pos) = double(smsim.log10f(F(psag(pos))));
                    S = smsim.Spect32(run);
                    q4t = repmat(-999.0, n, 1);
                    for k = find(isosc).', q4t(k) = double(S.q(F(1.0) / pers(k))); end
                    X = [const, psa, psag, psv, sd, gmim_g, gmim_cgs, repmat([run.scale.fa run.scale.fb], n, 1), ...
                        b.dursource_calc, b.durpath_calc, double(durex), double(trms), double(trms ./ durex), double(pers ./ durex), ...
                        durosc, double(F(durosc) ./ durex), b.avib, b.avib_bj84, b.avib_lp99, b.rms_from_get_motion, ...
                        logpsa, logpsag, b.na_dk80_eq2, b.anz, b.amom0, b.amom1, b.amom2, b.amom4, b.deltay, b.pk_rms_dk80_eq2, ...
                        repmat([run.gs.slope run.gs.gsprd], n, 1), b.pk_rms_cl_eq68, q4t];
                end
                Xs{is} = X;
            end
            % lines in order: period by period, sample by sample. A Sea22 line with a period >= 0 starts with the sample number
            if obj.less
                specs = {smsim.RvLoop.fmt_less(false, false), smsim.RvLoop.fmt_less(false, true), smsim.RvLoop.fmt_less(true, false)};
            else
                specs = {smsim.RvLoop.fmt_full(false, false), smsim.RvLoop.fmt_full(false, true), smsim.RvLoop.fmt_full(true, false)};
            end
            rows = cell(n * nsamp, 1); kind = zeros(n * nsamp, 1);
            r = 0;
            for k = 1:n
                for is = 1:nsamp
                    r = r + 1;
                    if neg(k), kind(r) = 2; rows{r} = Xs{is}(k, 1:size(Xs{is}, 2) - 5 * (sea && obj.less));   % no Q tail on a negative period
                    elseif sea, kind(r) = 3; rows{r} = [is, Xs{is}(k, :)];
                    else, kind(r) = 1; rows{r} = Xs{is}(k, :);
                    end
                end
            end
            text = '';
            r = 1;
            while r <= numel(rows)
                e = r;
                while e < numel(rows) && kind(e + 1) == kind(r), e = e + 1; end
                text = [text smsim.ffmt_rows(specs{kind(r)}, vertcat(rows{r:e}).') newline]; %#ok<AGROW>
                r = e + 1;
            end
            b = bs{end};
            blk = struct('col', text, 'stress', runs{end}.scale.stress, 'stale', struct(), 'na', b.na_dk80_eq2(end), 'p', ps{end});
            for k = 1:numel(smsim.RvLoop.STALE_NAMES)
                nm = smsim.RvLoop.STALE_NAMES{k};
                blk.stale.(nm) = b.(nm)(end);
            end
        end

        function commit(obj, blk)
            %COMMIT  Write the column lines of a block and keep the values the last of its points leaves in COMMON.
            fprintf(obj.fid_col, '%s', blk.col);
            smsim.fast.RvLoop.blocks_committed(1);
            obj.stale = blk.stale;
            obj.stale.na_dk80_eq2 = blk.na;
            obj.p = blk.p;
        end
    end
end
