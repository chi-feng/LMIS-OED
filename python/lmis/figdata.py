"""Read-only access to the plotted data of the paper's figures, when present, and the sample
allocations that the published runs used (recovered from the evaluation counts stored with the
data).
"""
from __future__ import annotations

from math import floor, sqrt
from pathlib import Path

import numpy as np

CODE_DIR = Path(__file__).resolve().parents[1]
PAPER_DIR = CODE_DIR.parent
FIGURE_DATA = PAPER_DIR / "figure-data"


def read_csv(path) -> dict[str, np.ndarray]:
    """Read a pgfplots table (comma- or whitespace-separated, one header line) into columns."""
    path = Path(path)
    with open(path) as fh:
        header = fh.readline().strip()
    delim = "," if "," in header else None
    names = [h.strip() for h in header.split(delim)]
    data = np.atleast_2d(np.genfromtxt(path, delimiter=delim, skip_header=1))
    return {n: data[:, j] for j, n in enumerate(names) if j < data.shape[1]}


def published(rel: str) -> dict[str, np.ndarray]:
    return read_csv(FIGURE_DATA / rel)


def write_csv(path, columns: dict, fmt: str = "%.8g") -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    names = list(columns)
    arr = np.column_stack([np.asarray(columns[n], dtype=float) for n in names])
    np.savetxt(path, arr, delimiter=",", header=",".join(names), comments="", fmt=fmt)


# ---- sample allocations ---------------------------------------------------------------------
def evals(N: int, M: int, focused: bool = True) -> int:
    """Model evaluations of one estimate: N outer + N M1 + N M2 (M1 = M2 = M)."""
    return N * (1 + (2 if focused else 1) * M)


def alloc_fixed_ratio(n: float, ratio: float) -> tuple[int, int]:
    """Allocation of Fig. 7 (fixed N : M ratio), recovered from the stored evaluation counts.

    ratio = N / M. The real-valued solution of  N (1 + 2 M) = n,  N = ratio * M  is truncated:
    for ratio >= 1,  M = int(m), N = int(ratio * m);  for ratio < 1 (prior sampling, M = N / ratio),
    N = int(x), M = int(x / ratio) with x the real-valued N.
    """
    if ratio >= 1:
        m = (-1.0 + sqrt(1.0 + 8.0 * n / ratio)) / 4.0
        return int(ratio * m), int(m)
    r = 1.0 / ratio
    x = (-1.0 + sqrt(1.0 + 8.0 * r * n)) / (4.0 * r)
    return int(x), int(r * x)


FIG7_BUDGETS_4D = np.logspace(3, 6, 7)
FIG7_BUDGETS_8D = np.sort(np.concatenate([np.logspace(3, 6, 7), [4500, 7000, 12000, 15000, 20000]]))


def alloc_ratio_fig6(n: float, ratio: float) -> tuple[int, int]:
    """Allocation of Fig. 6: M = round(sqrt(n / (2 r))), N = round(r sqrt(n / (2 r))).

    The manuscript prints floors; the plotted evaluation counts 2 N M are reproduced by rounding
    (as in the 2015 script mse_ratio.py), not by the floors.
    """
    m = sqrt(n / (2.0 * ratio))
    return int(np.round(m * ratio)), int(np.round(m))


FIG6_BUDGETS = np.logspace(3, 6, 8)[2:]
FIG6_RATIOS = (0.01, 0.1, 1.0, 10.0, 100.0)

# Fig. 14 (Mossbauer convergence); allocations inferred from the stored counts.
FIG14_PRIOR = [(7, 71), (13, 126), (22, 224), (40, 398), (71, 707), (126, 1257), (224, 2236)]
FIG14_LMIS = [(100, 5), (178, 9), (316, 16), (562, 28), (1000, 50), (1778, 89), (3162, 158)]
