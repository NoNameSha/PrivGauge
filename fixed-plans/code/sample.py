from hashlib import sha256
from pathlib import Path
import tempfile,os
import numpy as np

ROOT=Path.cwd()
N,B=1024,16

def _means(x, groups):
    mu = np.empty(x.shape[:3], np.int64)
    for j, (sizes, _, _, c, _, _) in enumerate(groups):
        idx = np.zeros(x.shape[:2], np.int64)
        start = 0
        for s in sizes:
            idx *= s + 1
            idx += x[:, :, j, start:start+s].sum(axis=-1, dtype=np.int64)
            start += s
        mu[:, :, j] = c[idx]
    return mu


def _sample(task, a, groups, digest, dst):
    import grid_study as gs
    seed = int.from_bytes(sha256(('epsilon-one-v1/' + task).encode()).digest()[:8], 'big')
    rng = np.random.default_rng(seed)
    x = rng.integers(0, 2, size=(N, B, a['g'], a['k']), dtype=np.uint8)
    center = _means(x, groups)
    y = center + gs.noise(a['delta'], center.shape)
    scratch = ROOT / 'tmp' / 'older'
    scratch.mkdir(exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=scratch, suffix='.npz') as f:
        np.savez(f, X=x, Y=y, scale=a['delta'], epsilon=1., task=task,
                 digest=digest, seed=np.uint64(seed), centered=True)
        f.flush()
        os.fsync(f.fileno())
        try:
            os.link(f.name, dst)
        except FileExistsError:
            # Another worker already published its complete cache.
            pass


