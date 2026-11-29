classdef TdSim < handle
    %TDSIM  Time-domain simulation in double precision, batched over simulations (fast acc_ts). Port of smsim.fast.td.TdSim.
    %   s = smsim.fast.TdSim(p, run, grid, stream [, max_bytes [, fortran_rounding]])
    %   acc = s.batch(nb)           nb simulated acceleration series, double, size npw2 by nb (cm/s^2), one series per column
    %   plan = s.batch_plan(nsims)  batch sizes that add to nsims and fit max_bytes: loop  for nb = plan, acc = s.batch(nb); ...
    %   Method as in smsim.acc_ts: unit-variance Gaussian noise (iran_type 0) or ran1 - 0.5 on samples nstart ... nstop,
    %   multiplied by the window, transformed, divided by the square root of its mean squared amplitude, multiplied by the
    %   target Fourier amplitude spectrum and transformed back. Differences from the exact acc_ts:
    %   * double precision and MATLAB's fft and ifft on all columns at once, where acc_ts uses the single-precision four1 and
    %     realft written out in MATLAB. The two series differ by about 3e-7 of the peak.
    %   * the target spectrum is evaluated once for the run (acc_ts evaluates it for every simulation). With gsprd option 1
    %     or 2 spect_amp changes COMMON values after the first call (smsim.gsprd_freq_side_effects) and the spectrum of
    %     simulation 1 differs from that of the later ones, as in acc_ts. The object applies that change as acc_ts does.
    %   * the noise comes from smsim.fast.GaussStream, which has the sequence of smsim.Rng.
    %   * the packed realft convention reduces to  acc = ifft(S) / dt  with S_k = X_k A(f_k) / sqrt(mean |X|^2) for the bins
    %     1 ... N/2 - 1, S_0 = 0 and the Nyquist bin scaled in the same way (the factor 2 df of acc_ts cancels the realft
    %     inverse normalisation N/2 and leaves 1/dt).
    %   * the mean squared amplitude that scales the spectrum is the single-precision sequential sum of Fortran
    %     (fortran_rounding true, default): it is low by 2e-5 for npw2 = 131072, and the series are then high by 1e-5, the
    %     same factor for every sample, as in the Fortran series. false gives the double sum.
    %   The run with the COMMON changes is s.run (s.run.params is what a driver must reuse after the series).
    properties
        p
        run
        grid
        stream
        dt
        N
        n
        freq
        window
        max_bytes = 400e6
        fortran_rounding = true
        spectra
    end
    methods
        function s = TdSim(p, run, grid, stream, max_bytes, fortran_rounding)
            s.p = p; s.run = run; s.grid = grid;
            if nargin < 4 || isempty(stream), stream = smsim.fast.new_stream(run.params); end
            s.stream = stream;
            if nargin >= 5 && ~isempty(max_bytes), s.max_bytes = max_bytes; end
            if nargin >= 6, s.fortran_rounding = fortran_rounding; end
            pp = run.params;
            s.dt = double(single(pp.dt));
            s.N = grid.npw2;
            s.n = grid.nstop - grid.nstart + 1;
            s.freq = (1:s.N / 2).' / (s.N * s.dt);   % bins 1 ... N/2 (the last is Nyquist)
            s.window = s.make_window();
            s.spectra = containers.Map('KeyType', 'char', 'ValueType', 'any');
        end
        function w = make_window(s)
            pp = s.run.params; g = s.grid; n = s.n;
            if pp.indxwind == 0
                i = (g.nstart:g.nstop).';
                w = ones(n, 1);
                ramp = ~(i >= g.nstart + g.ntaper & i <= g.nstop - g.ntaper);
                if any(ramp)
                    dum1 = (g.nstop + g.nstart) / 2;
                    dum2 = (g.nstop - g.nstart - g.ntaper) / 2;
                    arg = pi * (abs(i(ramp) - dum1) - dum2) / g.ntaper;
                    w(ramp) = 0.5 * (1 - sin(arg));
                end
            else   % Sargoni and Hart window a (t/te)^b exp(-c t/te): peak 1 at t = eps_w te, eta_w at t = te
                eps_ = double(single(pp.eps_w)); eta = double(single(pp.eta_w));
                b = -eps_ * log(eta) / (1 + eps_ * (log(eps_) - 1));
                c = b / eps_;
                a = (exp(1) / eps_) ^ b;
                ratio = (0:n - 1).' * s.dt / g.te;
                w = a * ratio .^ b .* exp(-c * ratio);
            end
        end
        function [key, amp] = spectrum(s)
            %SPECTRUM  Target spectrum at bins 1 ... N/2 for the next simulation (const_am0_gsprd is redone as acc_ts does).
            pp = s.run.params; r = s.run;
            gs = smsim.const_am0_gsprd(pp, r.scale.am0, r.amag, r.rmod, r.rrup);
            key = sprintf('%.17g|%.17g|%.17g', gs.freq_indep_factor, pp.r_ref, pp.r1_dmb_gsprd);
            run1 = r; run1.iaorins = 1; run1.idva = 2; run1.gs = gs;
            if ~isKey(s.spectra, key)
                s.spectra(key) = smsim.fast.spect_amp(s.freq, run1);
            end
            amp = s.spectra(key);
            run1 = smsim.gsprd_freq_side_effects(run1);   % spect_amp changes COMMON values for gsprd options 1 and 2
            s.run.params = run1.params;
        end
        function nb = batch_size(s)
            nb = max(1, floor(s.max_bytes / (64 * s.N)));
        end
        function x = noise(s, nb)
            if s.run.params.iran_type == 0
                x = double(reshape(s.stream.gasdev(nb * s.n), s.n, nb));
            else
                x = double(reshape(s.stream.uniform(nb * s.n) - single(0.5), s.n, nb));
            end
        end
        function acc = batch(s, nb)
            N = s.N; g = s.grid;
            work = zeros(N, nb);
            work(g.nstart:g.nstop, :) = s.noise(nb) .* s.window;
            H = fft(work, N, 1);
            H = H(1:N / 2 + 1, :);
            clear work
            sq = s.mean_square_amplitude(H);
            keys = cell(1, nb); amps = cell(1, nb);
            for k = 1:nb
                [keys{k}, amps{k}] = s.spectrum();
            end
            start = 1;
            while start <= nb
                stop = start;
                while stop < nb && strcmp(keys{stop + 1}, keys{start}), stop = stop + 1; end
                a = amps{start};
                H(2:N / 2, start:stop) = H(2:N / 2, start:stop) .* a(1:end - 1);
                H(N / 2 + 1, start:stop) = H(N / 2 + 1, start:stop) * a(end);
                start = stop + 1;
            end
            H(1, :) = 0;   % fine for acceleration, not for displacement
            H = H .* (1 ./ (s.dt * sq));
            acc = real(ifft([H; conj(H(N / 2:-1:2, :))], N, 1, 'symmetric'));
        end
        function sq = mean_square_amplitude(s, H)
            %MEAN_SQUARE_AMPLITUDE  sqrt of the mean of |X|^2 over the bins 1 ... N/2 - 1 of each column (row vector).
            N = s.N; nbin = N / 2 - 1;
            X = H(2:N / 2, :);
            if ~s.fortran_rounding
                sq = sqrt(sum(real(X) .^ 2 + imag(X) .^ 2, 1) / nbin);
                return
            end
            % Fortran sums the 2 nbin squares in single, in the order re^2, im^2 of bin 1, bin 2, ...
            nb = size(X, 2);
            tot = zeros(1, nb, 'single');
            q = zeros(2 * nbin, 1, 'single');
            for k = 1:nb
                q(1:2:end) = single(real(X(:, k))) .^ 2;
                q(2:2:end) = single(imag(X(:, k))) .^ 2;
                c = cumsum(q);
                tot(k) = c(end);
            end
            sq = double(sqrt(tot / single(nbin)));
        end
        function plan = batch_plan(s, nsims)
            %BATCH_PLAN  Row vector of batch sizes that add to nsims and fit max_bytes.
            b = s.batch_size();
            plan = [b * ones(1, floor(nsims / b)), mod(nsims, b)];
            plan = plan(plan > 0);
        end
    end
end
