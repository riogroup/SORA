import matplotlib
matplotlib.use('Agg')

import matplotlib.pyplot as plt
import pytest
from astropy.time import Time

from sora.prediction.occmap import plot_occ_map
from sora.prediction.table import PredictionTable


def _capture_render(monkeypatch):
    """Capture figure and axes text strings plus rendered pixel bounding boxes."""
    captured = {
        'fig_texts': [],
        'ax_texts': [],
        'footer_bbox': None,
        'labelx_bbox': None,
        'canvas_w': None,
        'canvas_h': None,
    }
    orig_savefig = plt.savefig

    def _spy_savefig(*args, **kwargs):
        fig = plt.gcf()
        fig.canvas.draw()
        renderer = fig.canvas.get_renderer()
        fig_bb = fig.get_window_extent(renderer=renderer)
        captured['canvas_w'] = fig_bb.width
        captured['canvas_h'] = fig_bb.height
        captured['fig_texts'] = [t.get_text() for t in fig.texts]
        for t in fig.texts:
            if 'Ephemeris:' in t.get_text() or 'Prediction date:' in t.get_text():
                captured['footer_bbox'] = t.get_window_extent(renderer=renderer)
        for ax in fig.axes:
            for t in ax.texts:
                captured['ax_texts'].append(t.get_text())
                if 'year-m-d' in t.get_text():
                    captured['labelx_bbox'] = t.get_window_extent(renderer=renderer)
        return orig_savefig(*args, **kwargs)

    monkeypatch.setattr(plt, 'savefig', _spy_savefig)
    return captured


def _base_kwargs(tmp_path):
    return dict(
        name='Chariklo',
        radius=125.0,
        coord='18 55 15.6525 -31 31 21.670',
        time='2017-06-22 21:18:44.0',
        ca=0.05,
        pa=120.0,
        vel=-20.0,
        dist=15.0,
        mag=14.0,
        longi=-45.0,
        resolution=3,
        states=False,
        path=str(tmp_path),
        nameimg='test_map',
        dpi=60,
    )


def test_plot_occ_map_no_footer_by_default(tmp_path, monkeypatch):
    cap = _capture_render(monkeypatch)
    plot_occ_map(**_base_kwargs(tmp_path))
    assert cap['fig_texts'] == []


def test_plot_occ_map_footer_not_clipped_and_no_overlap(tmp_path, monkeypatch):
    cap = _capture_render(monkeypatch)
    plot_occ_map(
        **_base_kwargs(tmp_path),
        ephem='CHARIKLO_NIMAv9/DE440',
        prediction_date=Time('2026-12-01 00:00:00', scale='utc'),
    )
    assert cap['fig_texts'] == ['Ephemeris: CHARIKLO_NIMAv9/DE440 | Prediction date: 2026-12-01']
    assert cap['footer_bbox'] is not None
    assert cap['labelx_bbox'] is not None
    assert cap['footer_bbox'].y0 >= 0.0
    assert cap['footer_bbox'].y1 <= cap['labelx_bbox'].y0


def test_plot_occ_map_footer_zoom_and_sequence_ephem(tmp_path, monkeypatch):
    cap = _capture_render(monkeypatch)
    plot_occ_map(
        **_base_kwargs(tmp_path),
        zoom=2,
        ephem=['de440.bsp', 'nimav9.bsp'],
        prediction_date=True,
    )
    assert len(cap['fig_texts']) == 1
    assert cap['fig_texts'][0].startswith('Ephemeris: de440.bsp/nimav9.bsp | Prediction date: ')
    assert cap['footer_bbox'].y0 >= 0.0
    assert cap['footer_bbox'].y1 <= cap['labelx_bbox'].y0


def test_plot_occ_map_footer_non_default_sizes_and_long_ephem(tmp_path, monkeypatch):
    long_ephem = '/'.join(['de440_long_kernel_name_{}.bsp'.format(i) for i in range(6)])

    cap_narrow = _capture_render(monkeypatch)
    plot_occ_map(
        **_base_kwargs(tmp_path),
        mapsize=[25.0, 38.0],
        ephem=long_ephem,
        prediction_date='2026-12-01',
    )
    assert 'Prediction date: 2026-12-01' in cap_narrow['fig_texts'][0].splitlines()
    assert cap_narrow['footer_bbox'].x0 >= 0.0
    assert cap_narrow['footer_bbox'].x1 <= cap_narrow['canvas_w']
    assert cap_narrow['footer_bbox'].y0 >= 0.0
    assert cap_narrow['footer_bbox'].y1 <= cap_narrow['labelx_bbox'].y0

    cap_short = _capture_render(monkeypatch)
    plot_occ_map(
        **_base_kwargs(tmp_path),
        mapsize=[46.0, 15.0],
        zoom=2,
        ephem=long_ephem,
        prediction_date='2026-12-01',
    )
    assert cap_short['footer_bbox'].y0 >= 0.0
    assert cap_short['footer_bbox'].y1 <= cap_short['labelx_bbox'].y0


def test_plot_occ_map_omits_footer_when_disabled_or_blank(tmp_path, monkeypatch):
    cap = _capture_render(monkeypatch)
    plot_occ_map(**_base_kwargs(tmp_path), labels=False, ephem='DE440', prediction_date='2026-12-01')
    assert cap['fig_texts'] == []

    cap2 = _capture_render(monkeypatch)
    plot_occ_map(**_base_kwargs(tmp_path), ephem='   ', prediction_date=False)
    assert cap2['fig_texts'] == []


def test_plot_occ_map_invalid_footer_args_raise(tmp_path):
    with pytest.raises(TypeError, match='ephem'):
        plot_occ_map(**_base_kwargs(tmp_path), ephem=123)
    with pytest.raises(ValueError, match='ephem=True'):
        plot_occ_map(**_base_kwargs(tmp_path), ephem=True)
    with pytest.raises(ValueError, match='scalar'):
        plot_occ_map(**_base_kwargs(tmp_path), prediction_date=Time(['2026-12-01', '2026-12-02']))
    with pytest.raises(TypeError, match='prediction_date'):
        plot_occ_map(**_base_kwargs(tmp_path), prediction_date=123)


def test_predict_row_resolves_or_warns_without_fabricating_date(monkeypatch):
    called = {}

    def _fake_plot(*args, **kwargs):
        called.clear()
        called.update(kwargs)

    monkeypatch.setattr('sora.prediction.occmap.plot_occ_map', _fake_plot)
    tbl = PredictionTable(
        time=['2017-06-22 21:18:44.0'],
        coord_star=['18 55 15.6525 -31 31 21.670'],
        coord_obj=['18 55 15.6525 -31 31 21.670'],
        ca=[0.05],
        pa=[120.0],
        vel=[-20.0],
        dist=[15.0],
        mag=[14.0],
        long=[-45.0],
        meta={'name': 'Chariklo', 'radius': 125.0, 'ephem': 'DE440', 'prediction_date': '2026-12-01'},
    )
    tbl[0].plot_occ_map(ephem=True, prediction_date=True)
    assert called['ephem'] == 'DE440'
    assert called['prediction_date'] == '2026-12-01'

    # Table missing ephem / prediction_date (e.g. from_praia) must warn and omit, not stamp today's date
    tbl_old = PredictionTable(
        time=['2017-06-22 21:18:44.0'],
        coord_star=['18 55 15.6525 -31 31 21.670'],
        coord_obj=['18 55 15.6525 -31 31 21.670'],
        ca=[0.05],
        pa=[120.0],
        vel=[-20.0],
        dist=[15.0],
        mag=[14.0],
        long=[-45.0],
        meta={'name': 'Chariklo', 'radius': 125.0},
    )
    with pytest.warns(UserWarning, match='metadata is not available'):
        tbl_old[0].plot_occ_map(ephem=True, prediction_date=True)
    assert called['ephem'] is None
    assert called['prediction_date'] is None
