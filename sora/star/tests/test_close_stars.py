import warnings
from unittest.mock import Mock

import astropy.units as u
import numpy as np
import pytest
from astropy.table import MaskedColumn, Table

from sora.star import Star


TARGET_ID = 6866068176906069248
BRIGHT_NEIGHBOR_ID = 6866068176908546176


@pytest.fixture
def target():
    star = Star(catalogue='gaiadr2', code=str(TARGET_ID), ra=0, dec=0, epoch='J2015.5',
                local=True, nomad=False)
    star.set_magnitude(G=13.3)
    return star


def test_close_stars_offline_geometry_and_phoebe_blend(target, monkeypatch):
    query = Mock(side_effect=AssertionError('unexpected catalogue query'))
    monkeypatch.setattr(target.catalogue, 'search_region', query)
    table = Table({
        'Source': [BRIGHT_NEIGHBOR_ID, TARGET_ID, TARGET_ID + 1, TARGET_ID + 2],
        'RA_ICRS': [359.99916666666667, 0, 0, 0],
        'DE_ICRS': [0, 0.3 / 3600, 0.05 / 3600, 6 / 3600],
        'Gmag': [8.1, 13.3, 14.3, 10.0],
    })

    with pytest.warns(UserWarning, match=r'2 close catalogue source.*flux dilution') as recorded:
        neighbors = target.check_close_stars(table=table)

    query.assert_not_called()
    assert len(recorded) == 1
    assert list(neighbors['Source']) == [TARGET_ID + 1, BRIGHT_NEIGHBOR_ID]
    np.testing.assert_allclose(neighbors['separation'], [0.05, 3])
    np.testing.assert_allclose(neighbors['position_angle'], [0, 270])
    np.testing.assert_allclose(neighbors['delta_G'], [1, -5.2])
    assert 0.94 * (1 - neighbors['flux_dilution'][1]) == pytest.approx(0.00775, abs=1e-5)
    assert neighbors['separation'].unit == u.arcsec
    assert neighbors['position_angle'].unit == u.deg
    assert neighbors['delta_G'].unit == u.mag
    assert neighbors['flux_dilution'].unit == u.one
    assert table.colnames == ['Source', 'RA_ICRS', 'DE_ICRS', 'Gmag']
    assert len(table) == 4


@pytest.mark.parametrize('missing_id', ['target', 'column', 'value'])
def test_close_stars_uses_separation_when_id_unavailable(target, missing_id):
    table = Table({'Source': [TARGET_ID, BRIGHT_NEIGHBOR_ID],
                   'RA_ICRS': [0, 0], 'DE_ICRS': [0.05 / 3600, 1 / 3600]})
    if missing_id == 'target':
        target.code = ''
    elif missing_id == 'column':
        table.remove_column('Source')
    else:
        table['Source'] = MaskedColumn([TARGET_ID + 1, BRIGHT_NEIGHBOR_ID], mask=[True, False])

    with pytest.warns(UserWarning, match='1 close catalogue source'):
        neighbors = target.check_close_stars(table=table)

    assert list(neighbors['separation']) == pytest.approx([1])
    assert neighbors['delta_G'].mask.all()
    assert neighbors['flux_dilution'].mask.all()


@pytest.mark.parametrize('target_g', [True, False])
def test_close_stars_handles_missing_photometry(target, target_g):
    if not target_g:
        target.mag.clear()
    table = Table({'RA_ICRS': [0, 0], 'DE_ICRS': [1 / 3600, 2 / 3600],
                   'Gmag': MaskedColumn([12, 14], mask=[False, True])})

    with pytest.warns(UserWarning, match='2 close catalogue source'):
        neighbors = target.check_close_stars(table=table)

    for column in ('delta_G', 'flux_dilution'):
        assert list(neighbors[column].mask) == [not target_g, True]


@pytest.mark.parametrize('catalogue', ['gaiadr3', 'gaiadr3_linea'])
def test_close_stars_queries_configured_catalogue(catalogue, monkeypatch):
    star = Star(catalogue=catalogue, code=TARGET_ID, ra=0, dec=0, epoch='J2016', local=True, nomad=False)
    catalog = star.catalogue
    table = Table({catalog.code: [TARGET_ID, BRIGHT_NEIGHBOR_ID], catalog.ra: [0, 0],
                   catalog.dec: [0, 2 / 3600], catalog.band['G']: [13.3, 8.1]})
    query = Mock(return_value=[table])
    monkeypatch.setattr(catalog, 'search_region', query)

    with pytest.warns(UserWarning, match='1 close catalogue source'):
        neighbors = star.check_close_stars(radius=0.05 * u.arcmin)

    query.assert_called_once_with(star.coord, radius=3 * u.arcsec,
                                  columns=[catalog.code, catalog.ra, catalog.dec, catalog.band['G']],
                                  row_limit=10000)
    assert list(neighbors[catalog.code]) == [BRIGHT_NEIGHBOR_ID]


def test_close_stars_no_results(target, monkeypatch):
    query = Mock(return_value=[])
    monkeypatch.setattr(target.catalogue, 'search_region', query)
    outside_radius = Table({'RA_ICRS': [0], 'DE_ICRS': [3 / 3600]})

    with warnings.catch_warnings():
        warnings.simplefilter('error', UserWarning)
        for table in (Table(), outside_radius, None):
            neighbors = target.check_close_stars(2, table=table)
            assert len(neighbors) == 0
            assert neighbors.colnames[-4:] == ['separation', 'position_angle', 'delta_G', 'flux_dilution']
    query.assert_called_once()
    assert query.call_args.kwargs['radius'] == 2 * u.arcsec


@pytest.mark.parametrize('radius', [0, -1, np.nan, np.inf, [1, 2]])
def test_close_stars_rejects_invalid_radius(target, radius, monkeypatch):
    query = Mock(side_effect=AssertionError('unexpected catalogue query'))
    monkeypatch.setattr(target.catalogue, 'search_region', query)

    with pytest.raises(ValueError, match='radius must be a finite positive angle'):
        target.check_close_stars(radius)

    query.assert_not_called()


def test_check_close_stars_warn_false_and_missing_columns():
    target = Star(catalogue='gaiadr3', code='111', ra=10.0 * u.deg, dec=-20.0 * u.deg, local=True, nomad=False)
    target.set_magnitude(G=13.0)
    bad_tbl = Table({'ra': [10.0], 'dec': [-20.0]})
    with pytest.raises(ValueError, match='missing required coordinate column'):
        target.check_close_stars(radius=5, table=bad_tbl)

    cat = target.catalogue
    tbl = Table(
        {
            cat.code: [' 111 ', '222'],
            cat.ra: [10.0, 10.0],
            cat.dec: [-20.0, -20.0 + 2.0 / 3600.0],
            cat.band['G']: [13.0, 11.0],
        }
    )
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter('always')
        neighbors = target.check_close_stars(radius=(5.0 / 3600.0) * u.deg, table=tbl, warn=False)
    assert len(rec) == 0
    assert len(neighbors) == 1
    assert str(neighbors[cat.code][0]).strip() == '222'


def test_check_close_stars_no_code_and_3d_parallax():
    target = Star(
        coord='00 40 00.0 -20 00 00.0',
        parallax=10.0,
        local=True,
        nomad=False,
        verbose=False,
    )
    target.set_magnitude(G=12.0)
    cat = target.catalogue
    tbl = Table(
        {
            cat.code: ['100', '200'],
            cat.ra: [target.coord.ra.deg, target.coord.ra.deg],
            cat.dec: [target.coord.dec.deg, target.coord.dec.deg + 3.0 / 3600.0],
            cat.band['G']: [12.0, 12.0],
        }
    )
    neighbors = target.check_close_stars(radius=5.0, table=tbl, warn=False)
    assert len(neighbors) == 1
    assert np.isclose(neighbors['separation'][0], 3.0, atol=1e-3)
    assert np.isclose(neighbors['flux_dilution'][0], 0.5, atol=1e-4)


def test_check_close_stars_linea_timeout_fallback(monkeypatch):
    target = Star(
        catalogue='gaiadr3_linea', code='111', ra=10.0 * u.deg, dec=-20.0 * u.deg, local=True, nomad=False
    )
    target.set_magnitude(G=13.0)
    monkeypatch.setattr(
        target.catalogue, 'search_region', Mock(side_effect=TimeoutError('LIneA TAP timed out'))
    )
    fallback_cat = target._Star__get_fallback_catalogue(target.catalogue, TimeoutError('timed out'))
    assert fallback_cat is not None
    fb_tbl = Table(
        {
            fallback_cat.code: ['111', '333'],
            fallback_cat.ra: [10.0, 10.0],
            fallback_cat.dec: [-20.0, -20.0 + 1.5 / 3600.0],
            fallback_cat.band['G']: [13.0, 12.0],
        }
    )
    monkeypatch.setattr(fallback_cat, 'search_region', Mock(return_value=[fb_tbl]))
    monkeypatch.setattr(target, '_Star__get_fallback_catalogue', Mock(return_value=fallback_cat))

    neighbors = target.check_close_stars(radius=5.0, warn=False)
    assert len(neighbors) == 1
    assert str(neighbors[fallback_cat.code][0]) == '333'
