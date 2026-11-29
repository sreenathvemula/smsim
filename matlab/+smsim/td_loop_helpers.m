function varargout = td_loop_helpers(fn, varargin)
%TD_LOOP_HELPERS  Pieces shared by tmrsk_loop_td_drvr and fmrsk_loop_fas_drvr (ports of the loop parts of looprv.py).
%   p = smsim.td_loop_helpers('stress_from_control', p, stress)   what the drivers do for a stress taken from the control
%                                                                 file: stress model 1, stressc = stress, no magnitude dependence
%   p = smsim.td_loop_helpers('update_stressc', p, amag)          the stressc that spect_scale leaves in COMMON for stress
%                                                                 models 3 and 4 (and for source 13, which forces model 4);
%                                                                 sources 3 to 10 give stressc = 0 and dlsdm = 0
%   smsim.td_loop_helpers('write_case_h4', fid, case, m1, h1, c1, c2, c3, m2, h2)   the '!' line after 'Parameter file:'
%                                                                 (SELECT CASE (case_h4rjb2rrup)); case other than 0, 1, 2
%                                                                 stops with the Fortran message
%   Params are structs, so the changed p is returned. Not Fortran routines of their own: these are the statements of
%   the Fortran drivers that change COMMON.
switch fn
    case 'stress_from_control'
        p = varargin{1};
        p.istress_model = 1;
        p.stressc = double(single(varargin{2}));
        p.dlsdm = 0;
        varargout{1} = p;
    case 'update_stressc'
        p = varargin{1}; amag = varargin{2};
        if p.numsource == 13, model = 4; else, model = p.istress_model; end
        if p.numsource >= 3 && p.numsource <= 10
            % sources 3 to 10 set stressc = 0 and dlsdm = 0 after the stress model
            p.stressc = 0;
            p.dlsdm = 0;
        elseif model == 3 || model == 4
            q = p; q.numsource = 1; q.istress_model = model;
            sc = smsim.spect_scale(q, amag);
            p.stressc = double(single(sc.stress));
        end
        varargout{1} = p;
    case 'write_case_h4'
        fid = varargin{1}; cs = varargin{2};
        m1 = varargin{3}; h1 = varargin{4}; c1 = varargin{5}; c2 = varargin{6}; c3 = varargin{7};
        m2 = varargin{8}; h2 = varargin{9};
        if cs == 0
            fprintf(fid, '%s\n', '! No Rjb to Rrup conversion');
        elseif cs == 1
            fprintf(fid, '%s\n', ['! Parameters for Rjb2Rrup conversion: m1, h1, c1, c2, c3, m2, h2 = ' ...
                smsim.ffmt('(7(1x,es10.3))', m1, h1, c1, c2, c3, m2, h2)]);
        elseif cs == 2
            fprintf(fid, '%s\n', '! Use CY14 Ztor as h4rjb2rrup in Rjb to Rrup conversion');
        else
            smsim.fstop('! Invalid value of case_h4rjb2rrup; QUITTING');
        end
    otherwise
        error('smsim:td_loop_helpers:name', 'unknown helper %s', fn);
end
end
