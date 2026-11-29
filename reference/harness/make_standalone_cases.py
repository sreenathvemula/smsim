"""Write the input files of the test_standalone_* Fortran drivers to ../data.

Run by build_standalone.sh before the drivers are compiled. The pytest files read the same files.
Inputs that Fortran leaves undefined (an all-blank string given to RCC/RCF/RCI) are not written.
"""

import random
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "data"
sys.path.insert(0, str(HERE.parents[1] / "python"))

from smsim.util import rcc  # noqa: E402  (only to drop inputs on which Fortran is undefined)


def w(name, lines):
    with open(DATA / name, "w", newline="") as fh:
        for ln in lines:
            fh.write(ln + "\n")


def rc_cases():
    hand = [
        "1.0 2.0 3.0", "  1.0   2.0   3.0  ", "1,2,3", "1, 2, 3", "1 ,2 ,3", "a>1.5 b>2.5",
        "name=5 7", "1\t2\t3", "\t1.5\t\t2.5", "1,,3", ",1,2", "1,2,,", ",,3", "1 , , 3",
        "3.7 2.8", "-1.3E+02 +0.5 .25 5. 1d2 1.5q2 1+3", "abc def ghi", "1.5abc 2", "1e 2e+ 3",
        "123456789012345678 x", "12345678901 1234567890123 -2147483648 2147483648",
        "1234567890.12345678 0.123456789012345678901", ">", "> >", "a>b>c d", ">5 >6", "x> y",
        "0.1 0.2 0.3 0.4 0.5 0.6", "inf nan -Infinity +NaN", ". + - e5 +-1", "1.5.2 3..4", "5",
        "5 ", " 5", "  5,", "1.5E3", "1.5e-3,2", "1_0", "0x10 1e999 1e-999", "T F",
        "item1,item2,item3", "100 200,300 400", "1;2", "3.14159265358979 2.71828182845905",
        "9999999999999999999999 1", "-0 +0 -0.0", "007 08 09", "1.2.3.4",
    ]
    rng = random.Random(20260328)
    alphabet = "0123456789012345678901234567890123456789+-.eEdD   ,,\t>x"
    n_hand = len(hand)
    for _ in range(450):
        n = rng.randint(1, 26)
        hand.append("".join(rng.choice(alphabet) for _ in range(n)))
    out = []
    dropped = 0
    for idx, s in enumerate(hand):
        for kparm in range(1, 6):
            for mode in (0, 1):
                ncstr = len(s) if mode == 0 else max(1, len(s) - 3)
                if idx >= n_hand and (kparm > 4 or rng.random() > 0.5):
                    continue
                if s[:ncstr].strip(" \t,") == "":
                    dropped += 1
                    continue
                try:
                    rcc(kparm, s, ncstr)
                except ValueError:
                    dropped += 1
                    continue
                out.append(f"{kparm:4d}{ncstr:5d} {s}")
    # warning branches: more than 500 / 1000 characters
    long_s = ("1.5 " * 300)[:1100]
    out.append(f"{1:4d}{510:5d} {long_s}")
    out.append(f"{1:4d}{1010:5d} {long_s}")
    out.append(f"{2:4d}{600:5d} {long_s}")
    return out


def str_cases():
    s = [
        "abc", "  abc", "abc  ", "  abc  ", "a b c", "\tabc", "abc\t", "\t abc \t", " \t a\tb \t ",
        "", "    ", "x", " x", "x ", "AbC-dEf_123 xyz{|}[]`@", "wa", "WwSsN-sp", " usgs-sp ",
        "!comment", "|bar", "  !c", "a" * 55, "  " + "b" * 50, "mixed Case\tTAB",
        "az AZ 09 /:@[`{~",
    ]
    out = []
    for i, t in enumerate(s):
        t = t[:60]
        for nchar in (0, 1, 3, 60):
            out.append(f"{nchar:3d} {t}")
    return out


def sk_files():
    w("standalone_sk1.txt", [
        "first line, taken whatever it is", "! comment 1", "|bar comment", "  ! indented comment",
        "! " + "x" * 90, "", "! after blank", "data line one", "data line two", "! late comment",
        "!c", "  data after comments", "! trailing 1", "| trailing 2", "last data",
    ])
    w("standalone_sk2.txt", ["head", "! c1", "! c2", "! c3"])
    w("standalone_sk3.txt", ["data first", "! c1", "data", "!c2", "|c3", "!c4", "end"])
    w("standalone_sk4.txt", ["", "!c", "", "x"])
    w("standalone_sk5.txt", ["only"])


def distaz_cases():
    pts = [
        (34.0, -118.0, 37.0, -122.0), (0.0, 0.0, 0.0, 10.0), (0.0, 0.0, 10.0, 0.0),
        (10.0, 20.0, 10.0, 20.0), (0.0, 0.0, 0.0, 180.0), (89.0, 10.0, -89.0, -170.0),
        (45.0, 0.0, 45.0, 90.0), (-33.0, 151.0, 35.0, 139.0), (60.0, -150.0, 61.0, -149.0),
        (14.7, 2.5, 31.9, 0.0), (10.0, 10.0, 10.0, 10.001), (-10.0, 175.0, -12.0, -175.0),
        (51.5, -0.1, 40.7, -74.0), (35.0, 139.0, 35.0, 140.0), (0.0, 0.0, 1.0, 1.0),
        (0.0, 0.0, -1.0, -1.0), (0.0, 0.0, 1.0, -1.0), (0.0, 0.0, -1.0, 1.0),
    ]
    rng = random.Random(7)
    for _ in range(40):
        pts.append((rng.uniform(-80, 80), rng.uniform(-180, 180), rng.uniform(-80, 80),
                    rng.uniform(-180, 180)))
    out = []
    for a, b, c, d in pts:
        for sgn in (1.0, -1.0):
            out.append(f"{sgn:5.1f} {a:12.6f} {b:12.6f} {c:12.6f} {d:12.6f}")
    return out


def time_cases():
    pairs = [
        ("120000.000", "120000.500"), ("091530.250", "101545.750"), ("235959.999", "235959.999"),
        ("000000.000", "235959.999"), ("101010.101", "101010.100"), ("121212.345", "111111.111"),
        ("0000000.00", "120000.000"), ("123456.789012", "123456.790012"),
        ("120000.000", "120100.000"),
    ]
    return [f"{a} {b}" for a, b in pairs]


def main():
    DATA.mkdir(exist_ok=True)
    w("standalone_rc_cases.txt", rc_cases())
    w("standalone_str_cases.txt", str_cases())
    sk_files()
    w("standalone_distaz_cases.txt", distaz_cases())
    w("standalone_time_cases.txt", time_cases())


if __name__ == "__main__":
    main()
