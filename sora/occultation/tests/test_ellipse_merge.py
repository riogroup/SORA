import multiprocessing
from contextlib import nullcontext
from types import SimpleNamespace

import numpy as np
import pytest

from sora.occultation import Occultation, fitting
from sora.occultation.tests._ellipse_merge_reference import _merge_ellipse_results_reference


@pytest.mark.parametrize('sizes', [(5,), (3, 7), (0, 4, 0, 2), (0, 0)])
def test_merge_ellipse_results(sizes):
    rng = np.random.default_rng(42)
    workers = [[rng.normal(size=n) for _ in range(6)] for n in sizes]
    expected = _merge_ellipse_results_reference(workers)
    actual = fitting._merge_ellipse_results(workers)
    assert len(actual) == 6
    for column, reference in zip(actual, expected):
        np.testing.assert_array_equal(column, reference, strict=True)


@pytest.mark.parametrize('threads', [1, 2, 4])
@pytest.mark.parametrize('dchi_min', [None, 2.0])
def test_fastchi_merge(monkeypatch, threads, dchi_min):
    # Run the real workers in-process so the seeded generator also works on spawn platforms.
    rng = np.random.RandomState(42)
    workers = []

    def starmap(func, args):
        with monkeypatch.context() as patch:
            patch.setattr(np.random, 'RandomState', lambda: rng)
            workers.extend(func(*arg) for arg in args)
        return workers

    monkeypatch.setattr(multiprocessing, 'Pool', lambda processes: nullcontext(SimpleNamespace(starmap=starmap)))
    occ = Occultation.__new__(Occultation)
    occ._chords = {'test': SimpleNamespace(
        status=lambda: 'positive', is_able={'immersion': True, 'emersion': True},
        lightcurve=SimpleNamespace(immersion_err=0.1, emersion_err=0.1),
        get_fg=lambda time, vel: (-80. if time == 'immersion' else 80., 60., 20., 0.))}

    result = fitting.fit_ellipse(occ, method='fastchi', threads=threads, loop=128, number_chi=1,
                                 equatorial_radius=100., dequatorial_radius=5., dcenter_f=5., dcenter_g=5.,
                                 oblateness=0.1, doblateness=0.05, dposition_angle=20.,
                                 dchi_min=dchi_min, verbose=False)
    assert len(workers) == threads
    assert result.npts == 2
    keys = ('chi2', 'center_f', 'center_g', 'equatorial_radius', 'oblateness', 'position_angle')
    assert tuple(result.data) == keys
    for key, reference in zip(keys, _merge_ellipse_results_reference(workers)):
        np.testing.assert_array_equal(result.data[key], reference, strict=True)
