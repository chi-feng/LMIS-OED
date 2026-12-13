"""Seeded, parallel replication of an estimator, and the summary statistics the figures plot.

Replicate r of a run with master seed s uses the r-th child of numpy.random.SeedSequence(s), so
results do not depend on the number of worker processes or on scheduling.
"""
from __future__ import annotations

import hashlib
import multiprocessing as mp
import os
import pickle
import time
from functools import partial

import numpy as np

# Workers are single-threaded: the parallelism is over replicates.
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
os.environ.setdefault("PYTHONDONTWRITEBYTECODE", "1")


def default_procs() -> int:
    env = os.environ.get("LMIS_PROCS")
    if env:
        return max(1, int(env))
    return max(1, min(16, (os.cpu_count() or 2) - 2))


def _call(task, seed_seq):
    with np.errstate(all="ignore"):
        return np.atleast_1d(np.asarray(task(np.random.default_rng(seed_seq)), dtype=float))


def run_replicates(task, reps: int, seed: int, procs: int | None = None, label: str = "",
                   quiet: bool = False) -> np.ndarray:
    """Run `task(rng)` for `reps` independent seeded replicates; returns an array (reps, n_out).

    `task` must be picklable (a functools.partial of a module-level function).
    """
    procs = default_procs() if procs is None else procs
    seeds = np.random.SeedSequence(seed).spawn(reps)
    t0 = time.time()
    if procs <= 1 or reps == 1:
        out = [_call(task, s) for s in seeds]
    else:
        with mp.get_context("spawn").Pool(min(procs, reps)) as pool:
            out = pool.map(partial(_call, task), seeds, chunksize=1)
    if not quiet:
        print(f"  [{label or 'run'}] {reps} replicates, seed {seed}, {time.time() - t0:.1f} s",
              flush=True)
    return np.stack(out)


_JOB = "job "   # cache entry "job " + repr(label): what the array stored under repr(label) is the result of


def _job_id(task, seed) -> str:
    """Hash the pickled seed and task, including any arguments bound by functools.partial."""
    return hashlib.sha256(pickle.dumps((seed, task), protocol=4)).hexdigest()


def run_many(jobs, procs: int | None = None, quiet: bool = False, cache=None, reuse: bool = False):
    """Run (label, task, reps, seed) jobs and return an array of shape (reps, n_out) per label.

    Use distinct labels. Each job uses the same seeding scheme as run_replicates.
    With a `cache` path, tasks must be picklable. The .npz file stores each result under
    repr(label). With reuse=True, a cache hit requires the same key, replicate count and
    hash of the pickled seed and task. Recomputed jobs replace their own entries only.

    Pickle identifies a module-level function by module and qualified name. Two scripts
    defining __main__.task can share a cache key even when their functions differ. Give
    each script its own cache file. Use reuse=False after changing code, global variables
    or function defaults. The hash includes arguments bound with functools.partial.
    """
    procs = default_procs() if procs is None else procs
    if len({label for label, _, _, _ in jobs}) != len(jobs):
        raise ValueError("job labels must be distinct")
    stored, ids = {}, {}
    if cache is not None:
        cache = os.fspath(cache)
        ids = {label: _job_id(task, seed) for label, task, _, seed in jobs}
        if os.path.exists(cache):
            # always read what is there, so that a run without reuse replaces only its own jobs and
            # never drops the stored results of other option sets
            with np.load(cache) as data:
                stored = {k: data[k] for k in data.files}
    have = {} if not reuse else {label: stored[repr(label)] for label, _, reps, _ in jobs
                                 if repr(label) in stored and len(stored[repr(label)]) == reps
                                 and str(stored.get(_JOB + repr(label))) == ids[label]}
    todo = [j for j in jobs if j[0] not in have]
    if have and not quiet:
        print(f"  [reusing {len(have)} of {len(jobs)} jobs from {cache}]", flush=True)
    stale = sum(repr(j[0]) in stored for j in todo) if reuse else 0
    if stale and not quiet:
        print(f"  [{stale} stored jobs do not match the seed, task and number of replicates asked for: "
              "running them again]", flush=True)
    items = []
    for label, task, reps, seed in todo:
        for r, s in enumerate(np.random.SeedSequence(seed).spawn(reps)):
            items.append((label, r, task, s))
    t0 = time.time()
    results = {label: [None] * reps for label, _, reps, _ in todo}
    if procs <= 1:
        for label, r, task, s in items:
            results[label][r] = _call(task, s)
    elif items:
        with mp.get_context("spawn").Pool(min(procs, len(items))) as pool:
            handles = [(label, r, pool.apply_async(_call, (task, s))) for label, r, task, s in items]
            for label, r, h in handles:
                results[label][r] = h.get()
    if todo and not quiet:
        print(f"  [{len(todo)} jobs, {len(items)} runs] {time.time() - t0:.1f} s", flush=True)
    out = dict(have)
    out.update({k: np.stack(v) for k, v in results.items()})
    if cache is not None and todo:
        os.makedirs(os.path.dirname(cache) or ".", exist_ok=True)
        stored.update({repr(k): v for k, v in out.items()})
        stored.update({_JOB + repr(k): np.array(ids[k]) for k in out})
        tmp = cache + ".tmp.npz"
        np.savez_compressed(tmp, **stored)
        os.replace(tmp, cache)
    return {label: out[label] for label, _, _, _ in jobs}


def summarize(est: np.ndarray, exact: float, exact_se: float = 0.0) -> dict:
    """Bias, variance and mean squared error of replicate estimates, with standard errors.

    exact_se (the standard error of the reference value, if it is itself estimated) is folded
    into the standard error of the bias and of the MSE.
    """
    est = np.asarray(est, dtype=float)
    n = est.size
    mean = est.mean()
    var = est.var(ddof=1) if n > 1 else np.nan
    d = est - mean
    m4 = np.mean(d**4)
    var_se = np.sqrt(max(m4 - var**2 * (n - 3) / (n - 1), 0.0) / n) if n > 3 else np.nan
    bias = mean - exact
    bias_se = np.sqrt(var / n + exact_se**2)
    sq = (est - exact) ** 2
    mse = sq.mean()
    mse_se = np.sqrt(sq.var(ddof=1) / n + (2.0 * bias * exact_se) ** 2) if n > 1 else np.nan
    return dict(n=n, mean=mean, bias=bias, bias_se=bias_se, var=var, var_se=var_se, mse=mse,
                mse_se=mse_se)
