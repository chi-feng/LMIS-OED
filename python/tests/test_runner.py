"""The raw-replicate cache of runner.run_many: what may be served from it and what may not."""
import os
import subprocess
import sys
from functools import partial
from pathlib import Path

import numpy as np
import pytest

from lmis import PRINTED, LinearGaussian
from lmis.runner import run_many, run_replicates
from lmis.tasks import eig_task

CALLS = []


def _draw(rng, scale=1.0, model=None, opts=None):
    """A cheap task that records every call (these tests run it in the test process)."""
    CALLS.append(scale)
    return scale * rng.random(2)


def _counted(run, *job):
    """Result of one job under the label "a", and the number of times its task was called."""
    n = len(CALLS)
    out = run([("a",) + job])["a"]
    return out, len(CALLS) - n


uncached = partial(run_many, procs=1, quiet=True)


def test_cache_serves_a_job_only_for_the_same_seed_and_task(tmp_path):
    run = partial(run_many, procs=1, quiet=True, cache=str(tmp_path / "raw.npz"), reuse=True)
    first, calls = _counted(run, _draw, 3, 1)
    assert calls == 3
    again, calls = _counted(run, _draw, 3, 1)
    assert calls == 0 and np.array_equal(again, first)                    # served from the file
    # same label and number of replicates, another seed: computed, and it replaces the entry
    other, calls = _counted(run, _draw, 3, 2)
    assert calls == 3 and not np.array_equal(other, first)
    assert np.array_equal(other, _counted(uncached, _draw, 3, 2)[0])
    back, calls = _counted(run, _draw, 3, 1)
    assert calls == 3 and np.array_equal(back, first)
    # same seed, another argument of the task
    doubled, calls = _counted(run, partial(_draw, scale=2.0), 3, 1)
    assert calls == 3 and np.array_equal(doubled, 2.0 * first)
    # equal arguments built a second time are the same job; another model is not
    tasks = [partial(_draw, model=LinearGaussian(4, d), opts=PRINTED) for d in (0.8, 0.8, 0.5)]
    assert [_counted(run, task, 2, 7)[1] for task in tasks] == [2, 0, 2]


def test_cache_is_not_reused_for_another_model_or_estimator(tmp_path):
    run = partial(run_many, procs=1, quiet=True, cache=str(tmp_path / "raw.npz"), reuse=True)
    tasks = [partial(eig_task, model=LinearGaussian(4, d), method=method, N=60, M=6)
             for d, method in ((0.8, "lmis"), (0.2, "lmis"), (0.2, "prior"))]
    res = [run([("x", task, 2, 5)])["x"] for task in tasks]
    for task, r in zip(tasks, res):
        assert np.array_equal(r, uncached([("x", task, 2, 5)])["x"])
    assert not np.array_equal(res[0], res[1]) and not np.array_equal(res[1], res[2])


def test_cache_file_without_job_records_is_not_reused(tmp_path):
    # a file holding only repr(label) -> array does not say which seed or task made the array
    cache = tmp_path / "raw.npz"
    np.savez_compressed(cache, **{repr("a"): np.full((3, 2), 9.0), repr("other"): np.ones((1, 1))})
    run = partial(run_many, procs=1, quiet=True, cache=cache, reuse=True)
    out, calls = _counted(run, _draw, 3, 1)
    assert calls == 3 and np.array_equal(out, _counted(uncached, _draw, 3, 1)[0])
    again, calls = _counted(run, _draw, 3, 1)
    assert calls == 0 and np.array_equal(again, out)                      # recorded by the run above
    with np.load(cache) as data:
        assert np.array_equal(data[repr("other")], np.ones((1, 1)))       # other entries are kept


def test_cache_path_may_be_a_bare_file_name_or_a_path_object(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    for cache in ("bare.npz", Path("sub") / "dir" / "raw.npz", tmp_path / "abs.npz"):
        run = partial(run_many, procs=1, quiet=True, cache=cache, reuse=True)
        out, calls = _counted(run, _draw, 2, 1)
        assert calls == 2 and os.path.isfile(cache)
        again, calls = _counted(run, _draw, 2, 1)
        assert calls == 0 and np.array_equal(again, out)


def test_job_labels_must_be_distinct():
    # two jobs under one label would come back, and be stored, as a single array
    with pytest.raises(ValueError, match="label"):
        uncached([("a", _draw, 2, 1), ("a", _draw, 2, 2)])
    assert set(uncached([("a", _draw, 2, 1), ("b", _draw, 2, 2)])) == {"a", "b"}


def test_cache_written_by_one_process_is_found_by_another(tmp_path):
    # the stored replicates are meant to be reused by a later run of the same script
    code = "\n".join([
        "import sys",
        "from functools import partial",
        "from lmis import PRINTED, Mossbauer",
        "from lmis.runner import run_many",
        "from lmis.tasks import eig_task",
        "model = Mossbauer((-1.3, 0.0, 1.3), 'center')",
        "task = partial(eig_task, model=model, method='lmis', N=8, M=3, opts=PRINTED)",
        "label = ('fig', 1, 'lmis')",
        "out = run_many([(label, task, 2, int(sys.argv[2]))], procs=1, cache=sys.argv[1], reuse=True)",
        "print(out[label].tolist())"])

    path = os.pathsep.join([str(Path(__file__).resolve().parents[1])] + sys.path)     # to find lmis

    def run(seed, hash_seed):
        env = dict(os.environ, PYTHONPATH=path, PYTHONHASHSEED=str(hash_seed), PYTHONDONTWRITEBYTECODE="1")
        done = subprocess.run([sys.executable, "-c", code, str(tmp_path / "raw.npz"), str(seed)], env=env,
                              capture_output=True, text=True, check=True)
        return done.stdout.splitlines()

    first, second, other_seed = run(5, 1), run(5, 2), run(6, 3)
    assert not any("reusing" in line for line in first + other_seed)
    assert any("reusing 1 of 1 jobs" in line for line in second)
    assert first[-1] == second[-1] != other_seed[-1]


def _divide(rng):
    return np.ones(2) / np.zeros(2) + rng.random()        # infinite, with floating-point errors ignored


def test_serial_run_restores_the_floating_point_error_state():
    # with procs=1 the tasks run in the calling process: its numpy error handling must come back
    with np.errstate(divide="raise", over="warn", under="ignore", invalid="print"):
        before = np.geterr()
        assert np.isinf(run_replicates(_divide, 2, seed=1, procs=1, quiet=True)).all()
        assert np.geterr() == before
        assert np.isinf(run_many([("a", _divide, 2, 1)], procs=1, quiet=True)["a"]).all()
        assert np.geterr() == before
