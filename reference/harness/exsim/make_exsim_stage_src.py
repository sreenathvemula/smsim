"""Write build/exsim_dmb_stage.for: a copy of exsim_dmb.for that also dumps the stages of the simulation.

Usage: python make_exsim_stage_src.py OUT.for
The original is read, never edited. Statements are inserted (all calls of the external routines stg_*
that are appended at the end) and the module my_subs is moved in front of the main program, which
gfortran needs. The dumps go to the file stages.txt, one record per line, 'tag values ...' (REAL as
es17.9e3, INTEGER as i12), in the order of the calls:

  site0     f0, NumberOfActiveSubs, subFaultMoment, risetime, SubFaultDepth (before the site loop)
  dist      subfaultDistance, dur_path, dur_sub of a site;   ravg  Ravg
  hyp       isite ihypo i0 j0 nptsTotalWave npw2TotalWave; hypt  t_arrive_min, t_end_max, risetime_max;
            t_arrive, delay (nl x nw)
  noise     real part of the windowed noise of a subfault (iFFTsub values, before the FFT)
  scal      ScalingFactor, c4taper, fc4taper of a subfault;  avamp
  wave      the accelerogram of a subfault (iFFTsub values)
  ints      isite ihypo isim i j nsubsource iFFTsub ishift nhigh;  stut  stutter, t_arrive, delay, dur_sub
  total     totalWave before MavroPapa;  total2  after it
  husid     husid of the simulation
  simsc     pga pgv j05 j75 husid_end of the simulation
  psa, fa   psa(1:nfreq) and FA(1:nfreq) of the simulation (psa after the zeroing of the tail)
  accum     accum_fas(1:nfreq), then nnFA(1:nfreq) as 'nnfa'
  avg       averagePSA(1:nfreq), averageFA(1:nfreq) at the end of the hypocentre, as avgpsa and avgfa
  site1     avgavgPSA, avgavgFAS (1:nfreq), avgavgPSA_out, avgavgFAS_out (1:nfout), PGA, PGV, R, fi2
"""
import os
import sys
from pathlib import Path

EX = Path(os.environ.get("EXSIM_FORTRAN_DIR") or Path(__file__).resolve().parents[4] / "05_boore_software" / "exsim_dmb") / "exsim_dmb.for"

# (anchor line stripped, 'before' or 'after', inserted statements)
INSERTS = [
    ("nu_Read_Params = 99", "after", ["open(70,file='stages.txt',status='unknown')"]),
    ("! transform to frequency domain", "before", ["call stg_cplx('noise', iFFTsub, s)"]),
    ("avamp=sqrt(avamp2)", "after", ["call stg_r3('avamp', avamp, 0.0, 0.0)"]),
    ("fc4taper = f0/sqrt(c4taper)", "after", ["call stg_r3('scal', ScalingFactor, c4taper, fc4taper)"]),
    ("! NOTE: The length of wave is iFFTsub; this is passed through common /par/", "after",
     ["call stg_real('wave', iFFTsub, wave)"]),
    ("nhigh = min(iFFTsub, npw2TotalWave - ishift)", "after",
     ["call stg_ints('ints', isite, ihypo, isim, i, j, nsubsource, iFFTsub, ishift, nhigh)",
      "call stg_r4('stut', stutter, t_arrive(i,j), delay(i,j), dur_sub(i,j))"]),
    ("if( int(iPapaFlag)==1)then", "before", ["call stg_real('total', npw2TotalWave, totalWave)"]),
    ("pga=findPeakValue(npw2TotalWave,totalWave)", "before", ["call stg_real('total2', npw2TotalWave, totalWave)"]),
    ("call locate(husid,npw2TotalWave,0.75,j75)", "after",
     ["call stg_real('husid', npw2TotalWave, husid)",
      "call stg_simsc(pga, pgv, j05, j75, husid_end)"]),
    ("call computeResponse(totalWave,dt,dur,damp,nfreq,freq,psa)", "after", ["call stg_real('psa', nfreq, psa)"]),
    ("call computeFACCN(totalWave,npw2TotalWave,dt,nfreq,freq,FA)", "after", ["call stg_real('fa', nfreq, FA)"]),
    ("DEALLOCATE(totalWave)", "before", ["call stg_real('accum', nfreq, accum_fas)",
                                          "call stg_ints1('nnfa', nfreq, nnFA)"]),
    ("dur_75_05 = 10.0**(accum_dur_75_05/real(nsims))", "before",
     ["call stg_real('avgpsa', nfreq, averagePSA)", "call stg_real('avgfa', nfreq, averageFA)",
      "call stg_r3('avgpg', averagePGA, averagePGV, accum_dur_75_05)"]),
    ("call get_npw2(nptsTotalWave,signnpw2,npw2TotalWave)", "after",
     ["call stg_hyp(isite, ihypo, i0, j0, nptsTotalWave, npw2TotalWave, t_arrive_min, t_end_max, risetime_max,"
      " nl, nw, t_arrive, delay)"]),
    ("call avg_std(invRijSq, nsubfaults, AvgInvRijSq, std, 1)", "before",
     ["call stg_dist(nl, nw, subfaultDistance, dur_path, dur_sub)"]),
    ("Ravg = 1.0/sqrt(AvgInvRijSq)", "after", ["call stg_r3('ravg', Ravg, AvgInvRijSq, 0.0)"]),
    ("call DATE_AND_TIME( datx, time_stop )", "before",
     ["call stg_site1(nfreq, avgavgPSA, avgavgFAS, nfout, avgavgPSA_out, avgavgFAS_out, avgavgPGA, avgavgPGV, R, fi2)"]),
]

WRITERS = r"""
      subroutine stg_real(tag, n, x)
      character*(*) tag
      integer n, i
      real x(*)
      write(70,'(a,*(1x,es17.9e3))') trim(tag), (x(i), i=1,n)
      return
      end
      subroutine stg_cplx(tag, n, x)
      character*(*) tag
      integer n, i
      complex x(*)
      write(70,'(a,*(1x,es17.9e3))') trim(tag), (real(x(i)), i=1,n)
      return
      end
      subroutine stg_ints1(tag, n, k)
      character*(*) tag
      integer n, i, k(*)
      write(70,'(a,*(1x,i12))') trim(tag), (k(i), i=1,n)
      return
      end
      subroutine stg_r3(tag, a, b, c)
      character*(*) tag
      write(70,'(a,*(1x,es17.9e3))') trim(tag), a, b, c
      return
      end
      subroutine stg_r4(tag, a, b, c, d)
      character*(*) tag
      write(70,'(a,*(1x,es17.9e3))') trim(tag), a, b, c, d
      return
      end
      subroutine stg_ints(tag, i1, i2, i3, i4, i5, i6, i7, i8, i9)
      character*(*) tag
      write(70,'(a,*(1x,i12))') trim(tag), i1, i2, i3, i4, i5, i6, i7, i8, i9
      return
      end
      subroutine stg_simsc(pga, pgv, j05, j75, husid_end)
      integer j05, j75
      write(70,'(a,*(1x,es17.9e3))') 'simsc', pga, pgv, real(j05), real(j75), husid_end
      return
      end
      subroutine stg_hyp(isite, ihypo, i0, j0, npts, npw2, tmin, tendmax, rmax, nl, nw, ta, dl)
      integer isite, ihypo, i0, j0, npts, npw2, nl, nw, i
      real ta(*), dl(*)
      write(70,'(a,*(1x,i12))') 'hyp', isite, ihypo, i0, j0, npts, npw2
      write(70,'(a,*(1x,es17.9e3))') 'hypt', tmin, tendmax, rmax
      write(70,'(a,*(1x,es17.9e3))') 'tarr', (ta(i), i=1,nl*nw)
      write(70,'(a,*(1x,es17.9e3))') 'dely', (dl(i), i=1,nl*nw)
      return
      end
      subroutine stg_dist(nl, nw, sd, dp, ds)
      integer nl, nw, i
      real sd(*), dp(*), ds(*)
      write(70,'(a,*(1x,es17.9e3))') 'sdist', (sd(i), i=1,nl*nw)
      write(70,'(a,*(1x,es17.9e3))') 'dpath', (dp(i), i=1,nl*nw)
      write(70,'(a,*(1x,es17.9e3))') 'dsub', (ds(i), i=1,nl*nw)
      return
      end
      subroutine stg_site1(nfreq, ap, af, nfout, apo, afo, pga, pgv, r, fi2)
      integer nfreq, nfout, i
      real ap(*), af(*), apo(*), afo(*)
      write(70,'(a,*(1x,es17.9e3))') 'avgavgpsa', (ap(i), i=1,nfreq)
      write(70,'(a,*(1x,es17.9e3))') 'avgavgfas', (af(i), i=1,nfreq)
      write(70,'(a,*(1x,es17.9e3))') 'avgavgpsa_out', (apo(i), i=1,nfout)
      write(70,'(a,*(1x,es17.9e3))') 'avgavgfas_out', (afo(i), i=1,nfout)
      write(70,'(a,*(1x,es17.9e3))') 'site1', pga, pgv, r, fi2
      return
      end
"""

SITE0 = ("loop over number of sites: DO isite=1,numberOfSites   ! Loop on Sites around the Fault", "before")


def main(out):
    lines = EX.read_text().splitlines()
    n_mod = next(k for k, ln in enumerate(lines) if ln.strip().upper() == "MODULE MY_SUBS")
    # Count matches: each anchor must occur exactly once (the second DEALLOCATE of totalWave does not exist)
    patched = list(lines)
    plan = []
    for anchor, where, stmts in INSERTS:
        hits = [k for k, ln in enumerate(lines) if ln.strip() == anchor]
        if len(hits) != 1:
            raise SystemExit(f"anchor {anchor!r} found {len(hits)} times")
        plan.append((hits[0], where, stmts))
    # the site-loop dump
    hits = [k for k, ln in enumerate(lines) if ln.strip().startswith("loop over number of sites: DO isite")]
    assert len(hits) == 1
    plan.append((hits[0], "before", ["call stg_real('f0', nl*nw, f0)", "call stg_ints1('nact', nl*nw, NumberOfActiveSubs)",
                                     "call stg_real('smom', nl*nw, subFaultMoment)",
                                     "call stg_real('rise', nl*nw, risetime)", "call stg_real('sdep', nw, SubFaultDepth)"]))
    for k, where, stmts in sorted(plan, key=lambda t: -t[0]):
        new = ["      " + s for s in stmts]
        if where == "before":
            patched[k:k] = new
        else:
            patched[k + 1:k + 1] = new
    # find the module in the patched text: program part is before it
    mod_start = next(k for k, ln in enumerate(patched) if ln.strip().upper() == "MODULE MY_SUBS")
    # the MODULE line is preceded by comment lines; take from there to the end, then the program
    text = "\n".join(patched[mod_start - 1:] + patched[:mod_start - 1]) + "\n" + WRITERS
    Path(out).write_text(text)


if __name__ == "__main__":
    main(sys.argv[1])
