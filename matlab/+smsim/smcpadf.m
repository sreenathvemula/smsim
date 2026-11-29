function [y, npts_out, izcl, izct, comments] = smcpadf(y, npts_in, sps, nlz, ntz, replace_discarded_data_with_zeros, ...
        taper_beginning, taper_end, remove_mean_before, remove_mean_after, zcross_l, use_first, zcross_t, use_last)
%SMCPADF  Taper and pad the series y(1:npts_in). Ports smcpadf (td_subs_from_make_file.for).
%   [y, npts_out, izcl, izct, comments] = smsim.smcpadf(y, npts_in, sps, nlz, ntz, replace_discarded_data_with_zeros,
%   taper_beginning, taper_end, remove_mean_before, remove_mean_after, zcross_l, use_first, zcross_t, use_last).
%   Returns y (single column, extended as needed to npts_out), the number of points npts_out and izcl, izct, the
%   1-based indices of the first and last sample kept (zero crossings if zcross_l and zcross_t). Pads of nlz and ntz
%   values are added at the start and the end, filled with 0, or with the first or last kept value if the end is not
%   zero crossed and use_first or use_last. Tapers are cosine halves of taper_beginning and taper_end seconds. comments is a
%   cellstr with the text lines Fortran appends to its comment array. y must hold the series in y(1:npts_in).
y = single(y(:));
small = single(1.0e-10);
pi_ = smsim.f32_pi();
sps = single(sps);
comments = {};
avg_before = single(0); avg_after = single(0);
n_start_before = 0; n_stop_before = 0; n_start_after = 0; n_stop_after = 0;
if remove_mean_before
    n_start = 1; n_stop = npts_in;
    avg_before = smsim.get_avg(y, n_start, n_stop, npts_in, sps, 0);
    y(n_start:n_stop) = y(n_start:n_stop) - single(avg_before);
    n_start_before = n_start; n_stop_before = n_stop;
end
[ymin, ymax] = smsim.mnmaxidx(y(1:npts_in));
peak_mtn = ymax;
if abs(ymin) > abs(ymax), peak_mtn = ymin; end
smidge = small * abs(peak_mtn);

if zcross_l
    izcl = -1;
    if abs(y(1)) < smidge
        izcl = 1;
    else
        for i = 2:npts_in
            if y(i) * y(1) < 0
                if abs(y(i)) < abs(y(i - 1))
                    izcl = i;
                else
                    izcl = i - 1;
                    if use_first && abs(y(i - 1)) > abs(y(1)), izcl = 1; end
                end
                break
            end
        end
    end
else
    izcl = 1;
end
if zcross_t
    izct = -1;
    if abs(y(npts_in)) < smidge
        izct = npts_in;
    else
        for i = npts_in - 1:-1:1
            if y(i) * y(npts_in) < 0
                if abs(y(i)) < abs(y(i + 1))
                    izct = i;
                else
                    izct = i + 1;
                    if use_last && abs(y(i + 1)) > abs(y(npts_in)), izct = npts_in; end
                end
                break
            end
        end
    end
else
    izct = npts_in;
end

if replace_discarded_data_with_zeros
    nlznew = nlz + izcl - 1;
    ntznew = ntz + npts_in - izct;
else
    nlznew = nlz; ntznew = ntz;
end
npts_snip = izct - izcl + 1;
work = y(izcl:izcl + npts_snip - 1);
npts_out = npts_snip + nlznew + ntznew;
n_start = nlznew + 1; n_stop = npts_snip + nlznew;
if remove_mean_after
    avg_after = smsim.get_avg(work, 1, npts_snip, npts_snip, sps, 1);
    work = work - single(avg_after);
    n_start_after = n_start; n_stop_after = n_stop;
end

ntaper_beginning = smsim.ifix(single(taper_beginning) * sps);
if ntaper_beginning > 0
    i = (1:ntaper_beginning + 1).';
    ishift = i - (1 - ntaper_beginning);
    arg = pi_ * single(ishift) / single(ntaper_beginning);
    taper = single(0.5) * (single(1) + smsim.cosf(arg));
    work(i) = taper .* work(i);
end
ntaper_end = smsim.ifix(single(taper_end) * sps);
if ntaper_end > 0
    i = (npts_snip - ntaper_end:npts_snip).';
    ishift = i - (npts_snip - ntaper_end);
    arg = pi_ * single(ishift) / single(ntaper_end);
    taper = single(0.5) * (single(1) + smsim.cosf(arg));
    work(i) = taper .* work(i);
end

if numel(y) < npts_out, y(npts_out, 1) = single(0); end
y(nlznew + 1:nlznew + npts_snip) = work;
pad_value_l = single(0);
if nlznew > 0
    if ~zcross_l && use_first, pad_value_l = work(1); else, pad_value_l = single(0); end
    y(1:nlznew) = pad_value_l;
end
pad_value_t = single(0);
if ntznew > 0
    if ~zcross_t && use_last, pad_value_t = work(npts_snip); else, pad_value_t = single(0); end
    y(npts_snip + nlznew + 1:npts_snip + nlznew + ntznew) = pad_value_t;
end

es = @(x, w, d) smsim.td_fortran_es(double(x), w, d, 2);
tf = @(b) char('F' + (b ~= 0) * ('T' - 'F'));
comments{end + 1} = '| Added pads:';
if remove_mean_before
    comments{end + 1} = ['| Using icorr_cumavg = 0, determined and removed the mean ' es(avg_before, 11, 4)];
    comments{end + 1} = ['| between indices ' smsim.i_(5, n_start_before) ' and ' smsim.i_(5, n_stop_before) ' before padding with pad_value'];
else
    comments{end + 1} = '| No mean removed before adding pad';
end
if remove_mean_after
    comments{end + 1} = ['| Using icorr_cumavg = 1, determined and removed the mean ' es(avg_after, 11, 4)];
    comments{end + 1} = ['| between indices ' smsim.i_(5, n_start_after) ' and ' smsim.i_(5, n_stop_after) ' after padding with pad_value'];
else
    comments{end + 1} = '| No mean removed after adding pads';
end
if ntaper_beginning > 0
    comments{end + 1} = ['| Taper beginning ' smsim.i_(7, ntaper_beginning) ' points before adding leading pad'];
end
if ntaper_end > 0
    comments{end + 1} = ['| Taper last ' smsim.i_(7, ntaper_end) ' points before adding trailing pad'];
end
if replace_discarded_data_with_zeros
    comments{end + 1} = ['| The program replaced ' smsim.i_(7, izcl - 1) ' points from start of record with pad value'];
else
    comments{end + 1} = ['| The program discarded ' smsim.i_(7, izcl - 1) ' points from the start of the record'];
end
comments{end + 1} = ['|   and added ' smsim.i_(7, nlz) ' leading values ( ' smsim.f_(7, 3, single(nlz) / sps) ' s), using'];
comments{end + 1} = ['|   zcross_l = ' tf(zcross_l) ' and use_first = ' tf(use_first)];
comments{end + 1} = ['|   and pad_value = ' es(pad_value_l, 10, 3)];
if replace_discarded_data_with_zeros
    comments{end + 1} = ['| The program replaced ' smsim.i_(7, npts_in - izct) ' points from end of record with pad_value'];
else
    comments{end + 1} = ['| The program discarded ' smsim.i_(7, npts_in - izct) ' points from the end of the record'];
end
comments{end + 1} = ['|   and added ' smsim.i_(7, ntz) ' trailing values, using'];
comments{end + 1} = ['|   zcross_t = ' tf(zcross_t) ' and use_last = ' tf(use_last)];
comments{end + 1} = ['|   and pad_value = ' es(pad_value_t, 10, 3)];
comments{end + 1} = ['| The total number of points in the input time series = ' smsim.i_(7, npts_in)];
comments{end + 1} = ['| The total number of points in the pad-stripped series = ' smsim.i_(7, npts_out - nlz - ntz)];
comments = comments(:);
end
