"""C++ interval scoring with floating-point query centers."""

import ctypes as ct
from pathlib import Path
import numpy as np

lib = ct.CDLL(str(Path("score.so").resolve()))
lib.run_nested.argtypes = [ct.c_int] * 4 + [ct.c_void_p] + [ct.c_double] * 3 + [ct.c_void_p] * 3
lib.run_nested.restype = None


def nested(c, y, x, s=1.0, e=1.0, a=0.01):
    y = np.ascontiguousarray(y, dtype=np.float64)
    x = np.ascontiguousarray(x, dtype=np.int32)
    n, b, g = y.shape
    assert x.shape == y.shape and np.isfinite(y).all()
    c = np.ascontiguousarray(c, dtype=np.float64).reshape(g, -1)
    # Beyond either extreme all Laplace likelihoods have a common exponential factor.
    # Remove it before exponentiation, especially on the control at scale 201.
    assert np.all(np.diff(c, axis=1) > 0)
    y = np.ascontiguousarray(np.clip(y, c[:, 0], c[:, -1]))
    k = c.shape[1] - 1
    assert 1 <= k <= 256 and x.min() >= 0 and x.max() <= k
    z = np.zeros((n, b, 2))
    lib.run_nested(k, n, b, g, c.ctypes.data, s, e, a, y.ctypes.data, x.ctypes.data, z.ctypes.data)
    assert (
        np.isfinite(z).all() and z.min() >= 0 and z.max() <= 1 and (z[:, :, 0] >= z[:, :, 1]).all()
    )
    return z[:, :, 0], z[:, :, 1]


