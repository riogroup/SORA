from types import SimpleNamespace

import numpy as np
import pytest
from astropy.time import Time

from sora.extra import ChiSquare
from sora.extra.utils import _ellipse_radius, get_ellipse_points
from sora.occultation import utils
from sora.occultation.tests._negative_reference import _filter_negative_chord_reference


def make_chord():
    lightcurve = SimpleNamespace(exptime=1., time=np.array([0., 0.6, 3., 6.]), tref=Time('2020-01-01'))

    def path(segment, step):
        assert segment == 'full'
        f = np.arange(-150., 150., step * 20)
        return f, np.full_like(f, 80.)

    def get_fg(time):
        f = (time - lightcurve.tref).sec * 50 - 150
        return f, np.full_like(f, 80.)

    return SimpleNamespace(name='negative', path=path, lightcurve=lightcurve, get_fg=get_fg)


def solutions(n):
    rng = np.random.default_rng(814)
    data = ChiSquare(np.arange(n), 12, center_f=rng.normal(0, 15, n), center_g=rng.normal(0, 15, n),
                     equatorial_radius=rng.uniform(80, 120, n), oblateness=rng.uniform(0, 0.9, n),
                     position_angle=rng.uniform(-360, 360, n))
    data.data['center_f'][::10] = 1000  # No point inside the cut.
    return data


def check_filter(chord, data, step=1, sigma=0, **kwargs):
    expected = _filter_negative_chord_reference(chord, data, step, sigma)
    actual = utils.filter_negative_chord(chord, data, step, sigma, **kwargs)
    assert type(actual) is type(expected)
    assert (actual.npts, actual.nparam) == (expected.npts, expected.nparam)
    assert actual.data.keys() == expected.data.keys()
    # Each chi2 identifies one original row, even after successive filters.
    ids = data.data['chi2']
    np.testing.assert_array_equal(np.isin(ids, actual.data['chi2']), np.isin(ids, expected.data['chi2']))
    for key in expected.data:
        np.testing.assert_array_equal(actual.data[key], expected.data[key], strict=True)
    return actual


@pytest.mark.parametrize('step', [0.5, 'exposure'])
@pytest.mark.parametrize('sigma', [0, 3.5])
@pytest.mark.parametrize('threads', [1, 4])
@pytest.mark.parametrize('block_size', [497, 2001, 3000])
def test_filter_negative_chord(step, sigma, threads, block_size):
    result = check_filter(make_chord(), solutions(2001), step, sigma, threads=threads, block_size=block_size)
    assert 0 < len(result.data['chi2']) < 2001
    assert np.isin(np.arange(0, 2001, 10), result.data['chi2']).all()


def test_ellipse_radius():
    rng = np.random.default_rng(9)
    theta = rng.uniform(-np.pi, np.pi, (500, 7))
    a = rng.uniform(10, 200, (500, 1))
    ob = rng.uniform(0, 0.99, (500, 1))
    pa = rng.uniform(-360, 360, (500, 1))
    expected = [get_ellipse_points(t, r, o, position_angle=p)[2]
                for t, r, o, p in zip(theta, a[:, 0], ob[:, 0], pa[:, 0])]
    np.testing.assert_allclose(_ellipse_radius(theta, a, ob, pa), expected, rtol=1e-12, atol=0)


@pytest.mark.parametrize('f,g,a', [(4.3, 4.2, 6.010823570859487), (0., 100., 100.), (0., 150., 100.)])
def test_strict_boundaries(f, g, a):
    chord = SimpleNamespace(name='boundary', path=lambda **kw: (np.array([f]), np.array([g])))
    data = ChiSquare(np.arange(3), 5, center_f=np.zeros(3), center_g=np.zeros(3),
                     equatorial_radius=np.array([np.nextafter(a, 0), a, np.nextafter(a, np.inf)]),
                     oblateness=np.zeros(3), position_angle=np.zeros(3))
    check_filter(chord, data)
    if g == 150.:
        # Make inclusion in the strict cut observable.
        result = check_filter(chord, data, sigma=-60.)
        np.testing.assert_array_equal(result.data['chi2'], [0, 1])


def test_path_segments_and_successive_chords(monkeypatch):
    monkeypatch.setattr(utils, '_MAX_PAIRS', 7)
    data = check_filter(make_chord(), solutions(50))
    chord = SimpleNamespace(name='outside', path=lambda **kw: (np.array([1.e6]), np.array([0.])))
    assert len(check_filter(chord, data).data['chi2']) == len(data.data['chi2'])


def test_all_rejected():
    data = solutions(10)
    data.data['center_f'][:] = 0.
    data.data['center_g'][:] = 0.
    chord = SimpleNamespace(name='center', path=lambda **kw: (np.zeros(1), np.zeros(1)))
    with np.errstate(invalid='ignore'), pytest.warns(RuntimeWarning):
        assert len(check_filter(chord, data).data['chi2']) == 0


@pytest.mark.parametrize('kwargs', [{'threads': 0}, {'block_size': -1}])
def test_invalid_sizes(kwargs):
    with pytest.raises(ValueError, match='positive'):
        utils.filter_negative_chord(make_chord(), solutions(3), **kwargs)


def test_curved_path_and_progress(monkeypatch):
    from sora.config import visuals

    progress = []

    def track(blocks, prefix):
        for start in blocks:
            progress.append(start)
            yield start

    monkeypatch.setattr(visuals, 'progressbar', track)
    t = np.linspace(-np.pi, np.pi, 111)
    chord = SimpleNamespace(name='curve', path=lambda **kw: (150*np.cos(t), 65*np.sin(3*t)))
    data = solutions(1001)
    expected = _filter_negative_chord_reference(chord, data)
    progress.clear()
    actual = utils.filter_negative_chord(chord, data, block_size=500)
    np.testing.assert_array_equal(actual.data['chi2'], expected.data['chi2'])
    assert progress == [0, 500, 1000]


def test_degenerate_ellipse_outside_cut():
    # A zero polar radius would give 0/0 at theta=0, but only outside the cut.
    data = ChiSquare(np.arange(2), 5, center_f=np.array([0., 200.]), center_g=np.zeros(2),
                     equatorial_radius=np.full(2, 10.), oblateness=np.array([1., 0.]),
                     position_angle=np.zeros(2))
    chord = SimpleNamespace(name='far', path=lambda **kw: (np.array([201.]), np.array([0.])))
    with np.errstate(invalid='raise'):
        check_filter(chord, data)
