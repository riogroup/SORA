import warnings

import numpy as np
import pytest
from astropy.time import Time

from sora.lightcurve import LightCurve


TREF = '2024-01-01 00:00:00'


@pytest.mark.parametrize('julian_dates', [False, True])
def test_filters_and_sorts_aligned_rows(julian_dates):
    time = [4, 1, np.nan, 3, 0, np.inf, 2, 5, 6]
    flux = [-1, 0, np.nan, -np.inf, 10, 6, 8, 9, np.nan]
    dflux = [0.4, 0.1, 0.9, 0.3, 0.05, 0.8, np.inf, np.nan, 0.6]
    kwargs = {'tref': TREF}
    if julian_dates:
        time = Time(TREF).jd + np.array(time) / 86400
        kwargs = {}

    with pytest.warns(UserWarning, match=r'Removed 6 light curve point'):
        lc = LightCurve(time=time, flux=flux, dflux=dflux, exptime=0.5, **kwargs)

    np.testing.assert_allclose(lc.time, [0, 1, 4], atol=5e-5)
    np.testing.assert_array_equal(lc.flux, [10, 0, -1])
    np.testing.assert_array_equal(lc.flux_obs, lc.flux)
    np.testing.assert_array_equal(lc.dflux, [0.05, 0.1, 0.4])
    np.testing.assert_array_equal(lc.model, [1, 1, 1])
    assert lc.exptime == 0.5
    assert (lc.end_time - lc.initial_time).sec == pytest.approx(4, abs=5e-5)


def test_filters_masked_astropy_time_and_flux():
    time = Time(np.ma.array([2460310.5, 2460310.6, 2460310.7, 2460310.8], mask=[0, 1, 0, 0]), format='jd')
    flux = np.ma.array([3, 6, 7, 0], mask=[0, 0, 1, 0])

    with pytest.warns(UserWarning, match=r'Removed 2 light curve point'):
        lc = LightCurve(time=time, flux=flux, exptime=0.5)

    np.testing.assert_array_equal(lc._time.jd, [2460310.5, 2460310.8])
    np.testing.assert_array_equal(lc.flux, [3, 0])
    assert lc.dflux is None


@pytest.mark.parametrize(('contents', 'options', 'expect_dflux'), [
    ('# comment line\n\n2 -1\n1 8\nnan 6\n0 0\n3 nan\n', {'tref': TREF}, None),
    ('ignored header\n2 0.3 -1\n1 inf 8\nnan 0.2 6\n0 0.1 0\n3 0.4 nan\n',
     {'tref': TREF, 'skiprows': 1, 'usecols': [0, 2, 1]}, [0.1, 0.3]),
])
def test_filters_rows_from_files(tmp_path, contents, options, expect_dflux):
    path = tmp_path / 'lightcurve.dat'
    path.write_text(contents)

    expected_removed = 2 if expect_dflux is None else 3
    with pytest.warns(UserWarning, match=rf'Removed {expected_removed} light curve point'):
        lc = LightCurve(file=path, exptime=0.5, **options)

    if expect_dflux is None:
        np.testing.assert_allclose(lc.time, [0, 1, 2], atol=1e-8)
        np.testing.assert_array_equal(lc.flux, [0, 8, -1])
        assert lc.dflux is None
    else:
        np.testing.assert_allclose(lc.time, [0, 2], atol=1e-8)
        np.testing.assert_array_equal(lc.flux, [0, -1])
        np.testing.assert_array_equal(lc.dflux, expect_dflux)


def test_masked_array_inputs_unwrap_to_plain_ndarray():
    flux = np.ma.array([1.0, 99.0, 0.0], mask=[False, True, False])
    dflux = np.ma.array([0.1, 0.2, 0.3], mask=[False, False, False])
    with pytest.warns(UserWarning, match=r'Removed 1 light curve point'):
        lc = LightCurve(time=[0, 1, 2], flux=flux, dflux=dflux, tref=TREF, exptime=0.5)
    assert type(lc.flux) is np.ndarray
    assert type(lc.dflux) is np.ndarray
    np.testing.assert_array_equal(lc.flux, [1.0, 0.0])


def test_set_flux_reload_clears_stale_normalization_cache():
    t = np.arange(10, dtype=float)
    f = np.ones(10, dtype=float)
    lc = LightCurve(time=t, flux=f, tref=TREF, exptime=0.5)
    lc.normalize(poly_deg=0, mask=np.ones(10, dtype=bool))
    assert hasattr(lc, 'normalizer_flux')
    lc.set_flux(time=[0, 1, 2], flux=[2.0, 2.0, 2.0], exptime=0.5)
    assert not hasattr(lc, 'normalizer_flux')
    assert not hasattr(lc, 'normalizer_mask')


def test_reloading_flux_discards_old_uncertainties_and_keeps_state_on_invalid_reload(tmp_path):
    lc = LightCurve(time=[0, 1], flux=[1, 2], dflux=[0.1, 0.2], tref=TREF, exptime=0.5)
    with pytest.warns(UserWarning, match=r'Removed 2 light curve point'):
        with pytest.raises(ValueError, match='No valid light curve points remain'):
            lc.set_flux(time=[0, 1], flux=[np.nan, np.inf], exptime=0.25)

    np.testing.assert_array_equal(lc.flux, [1, 2])
    np.testing.assert_array_equal(lc.dflux, [0.1, 0.2])
    assert lc.exptime == 0.5

    path = tmp_path / 'lightcurve.dat'
    path.write_text('1 0\n0 3\n')
    lc.set_flux(file=path, exptime=0.25)
    np.testing.assert_array_equal(lc.flux_obs, [3, 0])
    assert lc.dflux is None
    assert lc.exptime == 0.25


@pytest.mark.parametrize('kwargs', [
    {'time': [0], 'flux': [1, 2]},
    {'time': [0, 1], 'flux': [1, 2], 'dflux': [0.1]},
])
def test_refuses_misaligned_inputs(kwargs):
    with pytest.raises(ValueError, match='same length'):
        LightCurve(tref=TREF, exptime=0.5, **kwargs)


def test_single_retained_point_cannot_be_normalized():
    with pytest.warns(UserWarning, match=r'Removed 1 light curve point'):
        lc = LightCurve(time=[0, 1], flux=[0, np.nan], tref=TREF, exptime=0.5)

    np.testing.assert_array_equal(lc.flux, [0])
    with pytest.raises(ValueError, match='two distinct light curve times'):
        lc.normalize()


@pytest.mark.parametrize('scale', [1., 1e-12])
def test_normalization_preserves_total_occultation_and_negative_flux(scale):
    flux = scale * np.array([2., 2., 0., -0.1, 2., 2.])
    with warnings.catch_warnings(record=True) as caught:
        lc = LightCurve(time=np.arange(len(flux)), flux=flux, tref=TREF, exptime=0.5)
    assert not any('Removed' in str(warning.message) for warning in caught)

    lc.normalize(poly_deg=0, mask=np.array([True, True, False, False, True, True]))
    np.testing.assert_allclose(lc.flux, [1, 1, 0, -0.05, 1, 1])
    lc.reset_flux()
    np.testing.assert_array_equal(lc.flux, flux)


def test_all_zero_baseline_cannot_be_normalized():
    lc = LightCurve(time=[0, 1, 2], flux=[0, 0, 0], tref=TREF, exptime=0.5)

    with pytest.raises(ValueError, match='nonzero flux baseline'):
        lc.normalize()


def test_automatic_normalization_detects_total_occultation_after_filtering():
    time = np.arange(32)
    flux = 2 + 0.02 * np.sin(time)
    flux[12:16] = [0, -0.02, 0, 0]
    flux[2] = np.nan
    with pytest.warns(UserWarning, match=r'Removed 1 light curve point'):
        lc = LightCurve(time=time, flux=flux, dflux=np.full(32, 0.05), tref=TREF, exptime=0.5)

    lc.normalize(poly_deg=0)

    occultation = lc.flux_obs <= 0
    assert np.count_nonzero(occultation) == 4
    assert not np.any(lc.normalizer_mask[occultation])
    np.testing.assert_array_equal(lc.flux[lc.flux_obs == 0], 0)
    assert lc.flux[lc.flux_obs < 0].item() < 0
    np.testing.assert_allclose(lc.flux[~occultation], 1, atol=0.02)


@pytest.mark.parametrize('intercept', [0., np.finfo(float).eps, np.inf, np.nan])
def test_normalization_rejects_unusable_fitted_baseline(monkeypatch, intercept):
    lc = LightCurve(time=[0, 1, 2], flux=[0, 2, 3], tref=TREF, exptime=0.5)
    monkeypatch.setattr('sora.lightcurve.utils.fit_pol', lambda x, y, degree: ([1., intercept], None))

    with pytest.raises(ValueError, match='fitted flux baseline'):
        lc.normalize(poly_deg=1, mask=np.array([False, True, True]))
    np.testing.assert_array_equal(lc.flux, [0, 2, 3])
