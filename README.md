<a href="https://github.com/chi-feng/LMIS-OED/actions?query=workflow%3A%22C%2B%2B+build+and+tests%22">![C++ build and tests](https://github.com/chi-feng/LMIS-OED/workflows/C++%20build%20and%20tests/badge.svg)</a>

# A layered multiple importance sampling scheme for focused optimal Bayesian experimental design

Code for [arXiv:1903.11187](https://arxiv.org/abs/1903.11187) by Chi Feng and Youssef M. Marzouk.

The code uses nested Monte Carlo to estimate expected information gain (EIG) for all model
parameters (*joint* EIG) or for a subset after integrating out the rest (*focused* EIG).
The inner estimators use prior sampling, single importance sampling or layered multiple
importance sampling (LMIS).

| Folder | Implementation |
|---|---|
| [`python/`](python) | NumPy [estimators](python/lmis/estimators.py) with [tests](python/tests). |
| [`cpp-2026/`](cpp-2026) | Multithreaded C++20 with Eigen, tested against Python. |
| [`src/`](src) | Original C++ with scripts in [`runs/`](runs), [`analysis/`](analysis) and [`expdesign/`](expdesign). |

The [linear-Gaussian model](python/lmis/models.py) has a closed-form EIG in any dimension.
The examples below use the Mössbauer spectroscopy model. For this design and noise level,
the focused EIG for the line center is about 1.54 nats. Start each example in the repository root.

## Python

Use Python 3.11 or newer.

```bash
cd python
python -m pip install -r requirements.txt
python -m pytest  # optional
```

```python
import numpy as np
from lmis import Mossbauer, lmis

model = Mossbauer(design=(-1.3, 0.0, 1.3), poi="center", noise_sd=0.1)
rng = np.random.default_rng(1)
print(lmis(model, N=1000, M1=100, M2=100, rng=rng).eig)  # about 1.58 with this seed
```

`N` is the outer sample size. `M1` and `M2` are the inner sample sizes for the marginal and
conditional likelihoods. For joint EIG, pass `focused=False`. See the [Python guide](python/README.md).

## C++

Use a C++20 compiler and standard library with `std::format`, CMake 3.20 or newer and
Eigen 3.4 or newer (`brew install eigen` or `apt install libeigen3-dev`).

```bash
cmake -S cpp-2026 -B cpp-2026/build -DCMAKE_BUILD_TYPE=Release
cmake --build cpp-2026/build
ctest --test-dir cpp-2026/build  # optional
./cpp-2026/build/lmis-eig --model mossbauer --design -1.3,0,1.3 --poi center --noise 0.1 \
                          --N 1000 --M 100 --reps 8 --threads 4
```

`--M` sets both inner sample sizes. The JSON `summary` reports the mean EIG and its standard
error. See `./cpp-2026/build/lmis-eig --help` or the [C++ guide](cpp-2026/README.md).

## Original code

Build from a Git clone with CMake and a C++20 compiler. `build.sh` fetches the Eigen and
NLopt submodules and builds NLopt in `build/`.

```bash
./build.sh
(cd build && ctest --output-on-failure)  # optional, three regression tests
./build/Driver -experiment mossbauer -dim 3 -index 0 -poi 1 -sigeps 0.1 -design -1.3,0,1.3 \
               -N 1000 -M1 100 -M2 100 -useMIS 1 -seed 1
```

`-index 0 -poi 1` selects the line center. Most scripts expect `./build/Driver` in the repository root.
They use Python 2.7, NumPy and Matplotlib. Many need small changes for Python 3.

Commits after `ba36162` make positive `-seed` values take effect and fix two bugs in how LMIS
selects earlier biasing distributions for reuse and weights samples to estimate posterior
moments. The bugs increased finite-sample bias and variance without affecting consistency.
Further fixes cover `M1 != M2`, `N = 1` and repeated calls to `Evaluate`. Keep sample sizes
and `useMIS` fixed per estimator. Each call draws fresh noise even with `reusePriorSamples`.

## Citation

```bibtex
@article{feng2019layered,
  title   = {A layered multiple importance sampling scheme for focused optimal {B}ayesian experimental design},
  author  = {Feng, Chi and Marzouk, Youssef M.},
  journal = {arXiv preprint arXiv:1903.11187},
  year    = {2019}
}
```

## License

[MIT](LICENSE)
