"""Run from the checkout with python -m benchmarks.negative_chord > /dev/null."""

import argparse
import sys
from time import perf_counter
from types import SimpleNamespace

import numpy as np

from sora.extra import ChiSquare
from sora.occultation.tests._negative_reference import _filter_negative_chord_reference
from sora.occultation.utils import filter_negative_chord


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--solutions', type=int, default=1_000_000)
    parser.add_argument('--points', type=int, default=101)
    parser.add_argument('--threads', type=int, default=4)
    parser.add_argument('--block-size', type=int, default=100_000)
    args = parser.parse_args()
    rng = np.random.default_rng(42)
    n = args.solutions
    path = (np.linspace(-500, 500, args.points), np.full(args.points, 90.))
    chord = SimpleNamespace(name='synthetic', path=lambda **kwargs: path)
    # Unique row identifiers allow exact mask and order comparisons.
    solutions = ChiSquare(np.arange(n), 12, center_f=rng.normal(0, 20, n), center_g=rng.normal(0, 20, n),
                          equatorial_radius=rng.uniform(80, 120, n), oblateness=rng.uniform(0, 0.3, n),
                          position_angle=rng.uniform(0, 180, n))
    start = perf_counter()
    expected = _filter_negative_chord_reference(chord, solutions)
    baseline = perf_counter() - start
    print(f'Reference: {baseline:.3f} s, kept {len(expected.data["chi2"])}/{n}', file=sys.stderr, flush=True)
    for workers in (1, args.threads):
        start = perf_counter()
        actual = filter_negative_chord(chord, solutions, threads=workers, block_size=args.block_size)
        elapsed = perf_counter() - start
        for key in expected.data:
            np.testing.assert_array_equal(actual.data[key], expected.data[key])
        print(f'{workers} worker(s): {elapsed:.3f} s, {baseline/elapsed:.2f}x, exact match', file=sys.stderr, flush=True)


if __name__ == '__main__':
    main()
