"""Writes crt_ref.bin: arguments and results of the single-precision C runtime functions (ucrtbase.dll, the library the
gfortran executables of the reference runs call) for TestF32math. Not a gfortran run: the values are what the C library
returns, which is what a gfortran executable gets from powf, expf, ... on Windows.
Layout, all little-endian float32: for each of the functions powf, expf, logf, log10f, cosf, sinf, atanf, tanhf, coshf, tanf
the arguments x (N values) then, for powf, y (N values), then the results (N values); then the special-value block for
every function (NS x NS pairs for powf, NS values otherwise) and its results.
Run: python make_crt_ref.py   (needs numpy; Windows).
"""
import ctypes
import numpy as np

N, NS = 20000, 17
lib = ctypes.CDLL("ucrtbase")
fl = ctypes.c_float
names = ["expf", "logf", "log10f", "cosf", "sinf", "atanf", "tanhf", "coshf", "tanf"]
for n in names:
    f = getattr(lib, n)
    f.restype = fl
    f.argtypes = [fl]
lib.powf.restype = fl
lib.powf.argtypes = [fl, fl]
rng = np.random.default_rng(12345)
SPECIAL = np.array([0.0, -0.0, 1e-40, 1e-30, 1e-3, 0.5, 1.0, 1.0000001, 2.0, 10.0, 1e3, 1e30, 3e38, np.inf, -1.0, -np.inf, np.nan], dtype=np.float32)
assert len(SPECIAL) == NS
chunks = []
x = (10.0 ** rng.uniform(-6, 6, N)).astype(np.float32)
y = rng.uniform(-10, 10, N).astype(np.float32)
y[: N // 3] = rng.choice(np.array([0.25, 0.75, 2, 4, 8, 1.3, 0.5, -0.2], dtype=np.float32), N // 3)
chunks += [x, y, np.array([lib.powf(a, b) for a, b in zip(x, y)], dtype=np.float32)]
a, b = np.meshgrid(SPECIAL, SPECIAL)
a, b = a.ravel(), b.ravel()
chunks += [a, b, np.array([lib.powf(u, v) for u, v in zip(a, b)], dtype=np.float32)]
args = {"expf": rng.uniform(-90, 80, N), "logf": x, "log10f": x, "cosf": rng.uniform(-8, 8, N), "sinf": rng.uniform(-8, 8, N),
        "atanf": rng.uniform(-50, 50, N), "tanhf": rng.uniform(-8, 8, N), "coshf": rng.uniform(-8, 8, N), "tanf": rng.uniform(-8, 8, N)}
for n in names:
    arg = np.asarray(args[n], dtype=np.float32)
    fn = getattr(lib, n)
    chunks += [arg, np.array([fn(v) for v in arg], dtype=np.float32), SPECIAL, np.array([fn(v) for v in SPECIAL], dtype=np.float32)]
np.concatenate(chunks).astype("<f4").tofile("crt_ref.bin")
