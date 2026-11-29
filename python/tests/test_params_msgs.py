"""The screen messages and stops of get_params, against the original (driver: harness/test_params_msgs.for,
built by build_closeout.sh into reference/data/params_msgs/<case>.out).

Where Fortran writes a message and executes STOP, read_params prints the same lines and raises an exception that
is a FortranStop and also a ValueError (outdated date, bad nlines_f_ff, bad itype_hcfilt) or a FileNotFoundError
(missing Trms4osc pars file). An nslope that is not a multiple of 4 is reset with a message, as in Fortran.
nm or nr above the table size of bt12osc.fi is not checked in Fortran (it overwrites memory), so Python
raises ValueError for it; there is no Fortran output to compare.
"""

import warnings

import pytest

from _ref import REF, RUN_ENA, SMSIM
from smsim.fortran_io import FortranStop
from smsim.params import ParamsStop, ParsFileMissing, read_params

OUT = REF / "params_msgs"
HARNESS = REF.parent / "harness"


def fortran(case):
    return (OUT / f"{case}.out").read_text().splitlines()


def variant_path(case, folder="../data/variants"):
    """The file name exactly as the Fortran driver received it (it appears in the date message): relative to reference/harness,
    the working folder of the run (conftest.py), or relative to the copy of run_ena for the cases that run there."""
    return f"{folder}/{case}.params"


@pytest.mark.parametrize("case,exc", [("co_date_old", ParamsStop), ("co_nlines7", ParamsStop),
                                      ("co_hcut3", ParamsStop)])
def test_stops_with_message(case, exc, capsys):
    with pytest.raises(exc) as err:
        read_params(variant_path(case), tdflag=True)
    assert isinstance(err.value, FortranStop) and isinstance(err.value, ValueError)
    got = capsys.readouterr().out.splitlines()
    want = fortran(case)
    assert [g.split() for g in got] == [w.split() for w in want]
    assert got == want  # also the blanks


@pytest.mark.parametrize("case", ["co_wna_missing", "co_ena_missing"])
def test_missing_pars_file(case, capsys, monkeypatch):
    monkeypatch.chdir(RUN_ENA)
    with pytest.raises(ParsFileMissing) as err:
        read_params(variant_path(case, "../../variants"), tdflag=False)
    assert isinstance(err.value, FileNotFoundError) and isinstance(err.value, FortranStop)
    assert capsys.readouterr().out.splitlines() == fortran(case)


@pytest.mark.parametrize("case,nslope", [("co_nslope2", 4), ("co_nslope6", 4), ("co_nslope12", 12)])
def test_nslope_reset(case, nslope, capsys):
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        p = read_params(variant_path(case), tdflag=True)
    assert p.nslope == nslope and p.norder == nslope // 2
    want = [ln for ln in fortran(case) if ln.strip() != "get_params returned"]
    assert capsys.readouterr().out.splitlines() == want
    assert len(w) == len(want)  # a Python warning for each message
