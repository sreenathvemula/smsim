"""Files that a Fortran program opens and never closes: what is in them when the program ends.

gm_td_drvr.for and fas_td_drvr.for open the time-series file (unit nuacc) for every magnitude and distance and never close
it. gfortran buffers a unit and writes the last part of its buffer only when the program ends. A second unit opened on the
same file name truncates the file, so after two or more saved series the file holds the second series with, at the place
where the buffer of the first unit is written at the end, records of the first series, or zeros between two parts of the
file. smsim.fast and the exact port have to reproduce this to equal the files that gfortran writes.

What is modelled (measured with gfortran 16.2 on Windows; the audit cases c02 and c05 of fas_td_drvr and
reference/data/audit/smsim_unclosed, see tests/test_exact_audit_fixes.py):

  Buffer. A unit collects records and writes them when the buffer holds 4096 bytes or more, after the record that reaches
  that size. A file that exists and is not empty when it is opened is truncated, and the first record is then written at
  once, before the regular 4096-byte rule applies. These rules reproduce every time-series file of 187 random runs with
  two to five series, except for the order of the final writes described next.
  Exit. The buffers of the open units are written when the program ends, one unit after the other, in the order in which
  libgfortran closes its units. That order decides which series wins where two buffers overlap. It comes from the tree of
  units inside libgfortran (a treap: a search tree on the unit number with a pseudo-random priority per unit, the unit at
  the root is closed first, so the order is that of falling priority). This module takes the priority of a unit from the
  generator x = (22611 x + 10) mod 55001 (start 5341), one value per unit that the program creates, and repeats the
  creation and closing of the units of the driver (get_lun takes the highest free number from 99 down). The generator and
  the number of values drawn before the first unit of the driver (the constant DRAWS_BEFORE_DRIVER_UNITS) were not taken
  from the libgfortran source. The constant was fitted to the files that the gfortran executables of fas_td_drvr and
  gm_td_drvr wrote in 187 random runs (two to five magnitude and distance pairs with series of 4096 or 8192 samples,
  with and without response spectra, with and without the pga/pgv/pgd file, and with series saved in only some of the
  runs). The model gives the whole layout of the file (which series is where) in 160 of the 187 runs and in both audit
  cases. In the other 27 runs it puts a different series where the buffers of two or three units overlap.

Not modelled: records of another length than 50 bytes were tested only for the buffer rule (not for two units on one file),
and other operating systems and compilers were not tested.
"""

import os
from pathlib import Path

BUFFER_BYTES = 4096
DRAWS_BEFORE_DRIVER_UNITS = 406
_EOL = os.linesep.encode()


class _Node:
    __slots__ = ("u", "pri", "left", "right")

    def __init__(self, u, pri):
        self.u, self.pri, self.left, self.right = u, pri, None, None


def _rot_right(t):
    n = t.left
    t.left, n.right = n.right, t
    return n


def _rot_left(t):
    n = t.right
    t.right, n.left = n.left, t
    return n


def _insert(new, t):
    if t is None:
        return new
    if new.u < t.u:
        t.left = _insert(new, t.left)
    elif new.u > t.u:
        t.right = _insert(new, t.right)
    if t.left is not None and t.pri < t.left.pri:
        t = _rot_right(t)
    if t.right is not None and t.pri < t.right.pri:
        t = _rot_left(t)
    return t


def _delete_root(t):
    if t.left is None:
        return t.right
    if t.right is None:
        return t.left
    if t.left.pri > t.right.pri:
        tmp = _rot_right(t)
        tmp.right = _delete_root(t)
    else:
        tmp = _rot_left(t)
        tmp.left = _delete_root(t)
    return tmp


def _delete(u, t):
    if t is None:
        return None
    if u < t.u:
        t.left = _delete(u, t.left)
    elif u > t.u:
        t.right = _delete(u, t.right)
    else:
        return _delete_root(t)
    return t


class FortranUnits:
    """The logical units of one run of a driver, for the files that the driver never closes.

    A driver makes one object, calls open_unit() at each `call get_lun(n); open(unit=n, ...)` and close_unit(n) at each
    `close(unit=n)` (the order of these calls decides the unit numbers and the priorities), writes the series with
    series_file(), and calls finish() when the program ends (a STOP included): the buffers that are still open are written.
    """

    def __init__(self, draws_before=DRAWS_BEFORE_DRIVER_UNITS):
        self._x = 5341
        self._root = None
        self._open = set()
        self._pending = []  # (unit, path, offset, bytes) of the buffers not yet written
        for u in (5, 6, 0):  # the preconnected units
            self._create(u)
        for _ in range(draws_before):
            self._rnd()

    def _rnd(self):
        self._x = (22611 * self._x + 10) % 55001
        return self._x

    def _create(self, u):
        self._root = _insert(_Node(u, self._rnd()), self._root)
        self._open.add(u)

    def open_unit(self):
        """get_lun followed by open: the highest unit number from 99 down that is free, now connected. Returns it."""
        for u in range(99, 9, -1):
            if u not in self._open:
                self._create(u)
                return u
        return -1

    def close_unit(self, u):
        """close(unit=u) of a unit whose file is written completely by the program (nothing is left in a buffer)."""
        self._root = _delete(u, self._root)
        self._open.discard(u)

    def series_file(self, u, path):
        """File object for the unit u opened on path: write() the text, leave the with-block (not a close of the unit)."""
        return _UnclosedFile(self, u, Path(path))

    def finish(self):
        """The program ends: write the buffers of the units that are still open, in the order libgfortran closes them."""
        order = []
        while self._root is not None:
            order.append(self._root.u)
            self._root = _delete_root(self._root)
        self._open.clear()
        pending, self._pending = self._pending, []
        for u in order:
            for unit, path, offset, data in pending:
                if unit == u:
                    _write_at(path, offset, data)


def _write_at(path, offset, data):
    with open(path, "r+b") as fh:
        fh.seek(0, os.SEEK_END)
        size = fh.tell()
        if offset > size:
            fh.write(b"\0" * (offset - size))
        fh.seek(offset)
        fh.write(data)


class _UnclosedFile:
    """Collects the text of one series; on exit writes the part that gfortran has written and keeps the rest."""

    def __init__(self, units, u, path):
        self.units, self.u, self.path = units, u, path
        self.parts = []

    def write(self, text):
        self.parts.append(text)

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        if exc[0] is not None:
            return False
        text = "".join(self.parts)
        lines = text.split("\n")
        if text.endswith("\n"):
            lines = lines[:-1]
        records = [r.encode("latin-1") + _EOL for r in lines]
        existing = self.path.exists() and self.path.stat().st_size > 0
        flushed, ndirty = 0, 0
        for i, r in enumerate(records):
            ndirty += len(r)
            if (i == 0 and existing) or ndirty >= BUFFER_BYTES:
                flushed += ndirty
                ndirty = 0
        data = b"".join(records)
        self.path.write_bytes(data[:flushed])  # the open truncates the file, the written buffers follow
        if flushed < len(data):
            self.units._pending.append((self.u, self.path, flushed, data[flushed:]))
        return False
