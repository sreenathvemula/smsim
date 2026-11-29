function write_dur_header(fid)
%WRITE_DUR_HEADER  Header line of <stem>_hypo_info_dur_75_05.out.
fprintf(fid, '%s\n', exsim.fmt_('(2x,a, 1x,a, 2x,a, 2x,a, 9x,a, 1x,a, 1x,a)', 'isite', 'ihyp', 'i0', 'j0', 'Rhyp', ...
    'dur_75_05', 'arias(cm/s)'));
end
