"""Parallel helpers shared by the Monte Carlo and fetch scripts.

pmap         run a top-level function over items in worker processes (one per core by
             default), each at below-normal priority. Results come back in input order.
galaxy_perihelion_par
             simulate.galaxy_perihelion with the samples split across processes. Each chunk
             carries its own copy of the Sun, so the answer is identical to the serial call.
             Small jobs (samples x steps < BIG) stay serial: vectorised numpy does 5,000 draws
             over 1,000 steps in 0.7 s, less than the cost of shipping them to workers.

Measured on 16 cores: 'all known effects', 2,000 draws, 1,000 steps: 4.2 s serial, 0.5 s parallel.
perihelia_par
             effects.perihelia with the draws split across processes; chunk k uses the random
             stream default_rng([seed, k]), so results depend on the seed, not on the core count.
query_many   several Gaia@AIP queries at once (threads; the server does the work).

Set GAIA_DR4_WORKERS to change the number of processes.
"""
import os
import sys
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor

import numpy as np
from pathlib import Path

_ROOT = Path(__file__).resolve().parent
for _p in (_ROOT, _ROOT.parent / "encounters-100pc"):
    if str(_p) not in sys.path:
        sys.path.append(str(_p))

WORKERS = int(os.environ.get("GAIA_DR4_WORKERS", os.cpu_count() or 4))
CHUNKS = 16                       # fixed, so random streams do not depend on WORKERS
BIG = 3e7                         # samples x steps above which splitting the Galaxy integration pays


def _init():
    import simulate as S
    S.below_normal_priority()


_POOL = None


def pool():
    """One pool per run, created on first use (worker start-up imports astropy, so reuse it)."""
    global _POOL
    if _POOL is None:
        import atexit
        _POOL = ProcessPoolExecutor(max_workers=WORKERS, initializer=_init)
        atexit.register(_POOL.shutdown)
    return _POOL


def pmap(fn, items):
    items = list(items)
    if WORKERS <= 1 or len(items) <= 1:
        return [fn(i) for i in items]
    return list(pool().map(fn, items))


def _gal(args):
    import simulate as S
    x, v, xs, vs, kw = args
    return S.galaxy_perihelion(x, v, xs, vs, **kw)


def galaxy_perihelion_par(x, v, xs, vs, track_n=0, **kw):
    """Same return values as simulate.galaxy_perihelion; tracks come from the first track_n samples."""
    n = len(x)
    steps = kw.get("t_end", 3.5) / kw.get("dt", 0.002)
    if n * steps < BIG:                 # vectorised numpy already does this in a few seconds
        import simulate as S
        return S.galaxy_perihelion(x, v, xs, vs, track_n=track_n, **kw)
    parts = np.array_split(np.arange(n), CHUNKS)
    jobs = [(x[p], v[p], xs, vs, dict(kw, track_n=track_n if k == 0 else 0)) for k, p in enumerate(parts)]
    res = pmap(_gal, jobs)
    t = np.concatenate([r[0] for r in res])
    dx = np.concatenate([r[1] for r in res])
    dv = np.concatenate([r[2] for r in res])
    if track_n:
        return t, dx, dv, res[0][3]
    return t, dx, dv


def _eff(args):
    import effects as E
    tab, n, seed, t_end, kw = args
    return E.perihelia(tab[0], n, np.random.default_rng(seed), t_end, **kw)


def perihelia_par(row, n, seed, t_end, chunks=CHUNKS, **kw):
    """effects.perihelia(row, n, ...) split into `chunks` independent pieces.

    seed: an int or a tuple of ints (e.g. (SEED, source_id, k)). With full=True the extras
    are concatenated and the tracks (track_n of them) come from the first chunk.
    """
    seed = tuple(np.atleast_1d(seed).tolist())
    tab = row.table[row.index:row.index + 1] if hasattr(row, "table") else row   # a Row pickles badly
    sizes = [len(a) for a in np.array_split(np.arange(n), chunks)]
    track_n = kw.pop("track_n", 0)
    jobs = [(tab, m, seed + (k,), t_end, dict(kw, track_n=track_n if k == 0 else 0))
            for k, m in enumerate(sizes) if m]
    res = pmap(_eff, jobs)
    if not kw.get("full"):
        return np.concatenate([r[0] for r in res]), np.concatenate([r[1] for r in res])
    d = np.concatenate([r[0] for r in res])
    t = np.concatenate([r[1] for r in res])
    dx = np.concatenate([r[2] for r in res])
    extra = {"v_rel0": np.concatenate([r[3]["v_rel0"] for r in res])}
    if track_n:
        extra["track_t"], extra["track_d"] = res[0][3]["track_t"], res[0][3]["track_d"]
    return d, t, dx, extra


def query_many(adqls, queue="5m", workers=2):
    """Gaia@AIP seems to run one user's jobs largely in turn and answers 504 under load, so keep
    this small; the gain is overlapping network and queue waits, not server compute."""
    from fetch import query
    with ThreadPoolExecutor(max_workers=workers) as ex:
        return list(ex.map(lambda q: query(q, queue=queue), adqls))
