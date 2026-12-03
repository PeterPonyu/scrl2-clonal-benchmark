"""The level figures of section 7 (notes/benchmark/PROTOCOL.md), by simulation with no effect, seed 0:
1. the weighted summary beside the test (REML, Hartung-Knapp, no floor) against the one-sample t-test, at a nominal
   0.05/3 one-sided, with between-dataset variance 0.01: four datasets of variances 0.001, 0.001, 0.1 and 0.1, and six
   of variances 0.001 (three) and 0.05 (three); 20,000 trials each;
2. datasets of one source (plan, section 33): six datasets of which four come in two pairs whose effects are
   correlated (0.3, 0.5, 0.8 within a pair), equal variances; the t-test over the six datasets and over the four
   source means (a source's effect the mean of its datasets'), at a nominal 0.05/3 one-sided; 400,000 trials each.
Writes results/benchmark/stagec/levels.json and prints the figures.
Usage  env/matrix/bin/python -I benchmark/stagec/levels.py
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'benchmark'))
import stats as BS  # noqa: E402

ALPHA = 0.05 / 3


def summary_level(v, trials, rng, tau2=0.01):
    v = np.asarray(v, float)
    y = rng.normal(0, np.sqrt(v + tau2), (trials, len(v)))
    t = BS.t_test(y)['p_greater'] < ALPHA
    re = np.array([BS.random_effects(row, v)['p_greater'] < ALPHA for row in y])
    return dict(variances=v.tolist(), trials=trials, t_test=float(t.mean()), summary=float(re.mean()))


def sources_level(rho, trials, rng):
    """Six datasets: two pairs (one source each) whose effects correlate rho within the pair, and two of their own."""
    z = rng.standard_normal((trials, 6))
    y = z.copy()
    for a, b in ((0, 1), (2, 3)):
        y[:, b] = rho * z[:, a] + np.sqrt(1 - rho ** 2) * z[:, b]
    datasets = BS.t_test(y)['p_greater'] < ALPHA
    means = np.stack([(y[:, 0] + y[:, 1]) / 2, (y[:, 2] + y[:, 3]) / 2, y[:, 4], y[:, 5]], 1)
    src = BS.t_test(means)['p_greater'] < ALPHA
    return dict(rho=rho, trials=trials, datasets=float(datasets.mean()), source_means=float(src.mean()))


def main():
    rng = np.random.default_rng(0)
    out = dict(seed=0, nominal=ALPHA,
               summary=[summary_level([0.001, 0.001, 0.1, 0.1], 20000, rng),
                        summary_level([0.001] * 3 + [0.05] * 3, 20000, rng)],
               sources=[sources_level(r, 400000, rng) for r in (0.0, 0.3, 0.5, 0.8)])
    with open(os.path.join(ROOT, 'results', 'benchmark', 'stagec', 'levels.json'), 'w') as fh:
        json.dump(out, fh, indent=1)
    for s in out['summary']:
        print(f"variances {s['variances']}: the summary rejects in {s['summary']:.4f}, the t-test in {s['t_test']:.4f}")
    for s in out['sources']:
        print(f"within-pair correlation {s['rho']}: datasets {s['datasets']:.4f}, source means {s['source_means']:.4f}")


if __name__ == '__main__':
    main()
