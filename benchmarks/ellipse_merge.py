"""Measure the merge alone on Linux or macOS with python -m benchmarks.ellipse_merge.

The default reference run needs about 14 GB of RAM. Use --rows 100000 for
a smaller run. Each method runs in a fresh process with identical inputs.
"""

import argparse
import multiprocessing
import resource
import sys
from time import perf_counter

import numpy as np

from sora.occultation.fitting import _merge_ellipse_results
from sora.occultation.tests._ellipse_merge_reference import _merge_ellipse_results_reference


def peak_gib():
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return rss / (2**30 if sys.platform == 'darwin' else 2**20)


def measure(merge, workers, rows):
    # Distinct values for each worker, column and row. Touch every input page.
    inputs = [[np.arange((6*i + j)*rows, (6*i + j + 1)*rows, dtype=np.float64) for j in range(6)]
              for i in range(workers)]
    before = peak_gib()
    start = perf_counter()
    result = merge(inputs)
    seconds = perf_counter() - start
    peak = peak_gib()

    assert len(result) == 6
    for j, column in enumerate(result):
        assert column.shape == (workers*rows,)
        for i, worker in enumerate(inputs):
            assert column.dtype == worker[j].dtype
            assert np.array_equal(column[i*rows:(i+1)*rows], worker[j])
    print(f'{merge.__name__}: {seconds:.3f} s, peak RSS {peak:.3f} GiB '
          f'(before merge {before:.3f} GiB), all six columns verified', flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--rows', type=int, default=10_000_000, help='solutions per worker')
    parser.add_argument('--workers', type=int, default=4)
    args = parser.parse_args()
    if args.rows < 1 or args.workers < 1:
        parser.error('rows and workers must be positive')
    ctx = multiprocessing.get_context('spawn')
    for merge in (_merge_ellipse_results_reference, _merge_ellipse_results):
        process = ctx.Process(target=measure, args=(merge, args.workers, args.rows))
        process.start()
        process.join()
        if process.exitcode:
            raise SystemExit(f'{merge.__name__} failed with exit code {process.exitcode}')
