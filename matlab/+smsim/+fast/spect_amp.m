function a = spect_amp(f, run, spinsf_branch)
%SPECT_AMP  Fourier amplitude spectrum A(f) of ground motion in double precision on a whole array f (Hz). Fast spect_amp.
%   a = smsim.fast.spect_amp(f, run) returns what smsim.spect_amp returns (same run struct, same units, same size as f),
%   evaluated in double without the single-precision emulation and the C-runtime calls of smsim.Spect32: the factor
%   functions of smsim.components on the whole array, multiplied in one expression chain (smsim.rv_spect_double). The
%   value differs from the bit-exact one by float32 rounding, a few 1e-7 relative (4.2e-6 at most against the gfortran
%   spectra in reference/data, see TestFastSpect). A run with an option that stops the Fortran program (numsource,
%   itype_hcfilt or i_gsprd_option out of range) and the iaorins = 5 branch (spinsf_branch true) take smsim.spect_amp,
%   which raises the stop or evaluates the branch. Port of smsim.fast.spectrum.spect_amp_fast (Python).
if nargin < 3, spinsf_branch = false; end
if spinsf_branch || ~smsim.Spect32.supported(run)
    a = smsim.spect_amp(f, run, spinsf_branch);
    return
end
a = smsim.rv_spect_double(f, run);
end
