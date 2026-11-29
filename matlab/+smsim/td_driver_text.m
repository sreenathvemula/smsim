function varargout = td_driver_text(fn, varargin)
%TD_DRIVER_TEXT  Text helpers shared by the time-domain driver programs (ports of the text parts of driver_io.py).
%   x = smsim.td_driver_text(name, ...) with name one of
%     'is_blank4', s          the test f(1:4) .eq. '    ' on a blank-padded character variable
%     'upper1', s             first character of s in upper case (a blank if s is empty)
%     'place', buf, a, b, txt buf(a:b) = txt (1-based, inclusive), padding or truncating txt to b-a+1 characters
%     'index_last_dot', s, d  position (1-based) of the last '.' in s, or d if there is none
%     'stem_head', prefix, f_col, width, last_dot
%                             column head: character*width = prefix // f_col(1:nstem) // '________', nstem =
%                             min0(8, index(f_col,'.') - 1); with last_dot the dot is the last one (1 if none)
%     'mag_dist_name', f_params, indexp, template, amag, rval, slots
%                             file-name suggestion: f_params(1:indexp-1)//template with the magnitude (F4.2) at
%                             indexp+2 ... indexp+5 and rval at the first slot [upper, a, b, w, d] whose upper
%                             limit exceeds rval (Inf for the else branch), written Fw.d into indexp+a ... indexp+b
%     'tag_out_of', tag       the last four characters of the column tag, padded on the left with underscores
%     'date_lines', date, time_start     the ' Date:' and ' Time Start:' lines the drivers write (cellstr)
%     'stop_line', time_stop             the ' Time Stop:' line
%   Every REAL value is a MATLAB single or a double holding a single.
switch fn
    case 'is_blank4'
        s = varargin{1};
        varargout{1} = strcmp([s(1:min(4, numel(s))) repmat(' ', 1, max(0, 4 - numel(s)))], '    ');
    case 'upper1'
        s = varargin{1};
        if isempty(s), varargout{1} = ' '; else, varargout{1} = upper(s(1)); end
    case 'place'
        buf = varargin{1}; a = varargin{2}; b = varargin{3}; txt = varargin{4};
        n = b - a + 1;
        txt = txt(1:min(n, numel(txt)));
        txt = [txt repmat(' ', 1, n - numel(txt))];
        if numel(buf) < b, buf = [buf repmat(' ', 1, b - numel(buf))]; end
        buf(a:b) = txt;
        varargout{1} = buf;
    case 'index_last_dot'
        s = varargin{1}; d = varargin{2};
        k = find(s == '.', 1, 'last');
        if isempty(k), varargout{1} = d; else, varargout{1} = k; end
    case 'stem_head'
        prefix = varargin{1}; f_col = varargin{2}; width = varargin{3};
        last_dot = nargin > 4 && varargin{4};
        if last_dot
            dot = smsim.td_driver_text('index_last_dot', f_col, 1);
        else
            dot = find(f_col == '.', 1);
            if isempty(dot), dot = 0; end
        end
        nstem = min(8, dot - 1);
        if nstem > 0, stem = f_col(1:nstem); else, stem = ''; end
        t = [prefix stem '________'];
        t = t(1:min(width, numel(t)));
        varargout{1} = [t repmat(' ', 1, width - numel(t))];
    case 'mag_dist_name'
        f_params = varargin{1}; indexp = varargin{2}; template = varargin{3};
        amag = varargin{4}; rval = varargin{5}; slots = varargin{6};
        s = [f_params(1:indexp - 1) template];
        s = smsim.td_driver_text('place', s, indexp + 2, indexp + 5, smsim.f_(4, 2, amag));
        for k = 1:size(slots, 1)
            lim = slots(k, 1);
            if isinf(lim) || rval < lim
                s = smsim.td_driver_text('place', s, indexp + slots(k, 2), indexp + slots(k, 3), ...
                    smsim.f_(slots(k, 4), slots(k, 5), rval));
                break
            end
        end
        varargout{1} = smsim.trim_text(s);
    case 'tag_out_of'
        tag = varargin{1};
        nc_stop = min(numel(tag), 4);
        if nc_stop > 0, t = ['____' tag(1:nc_stop)]; else, t = '____'; end
        varargout{1} = t(end - 3:end);
    case 'date_lines'
        date = varargin{1}; time_start = varargin{2};
        varargout{1} = {[' Date: ' date(1:4) '/' date(5:6) '/' date(7:8)], ...
            [' Time Start: ' time_start(1:2) ':' time_start(3:4) ':' time_start(5:10)]};
    case 'stop_line'
        t = varargin{1};
        varargout{1} = [' Time Stop: ' t(1:2) ':' t(3:4) ':' t(5:10)];
    otherwise
        error('smsim:td_driver_text:name', 'unknown helper %s', fn);
end
end
