import numpy as np
import astropy.constants as const
import astropy.units as u

from sora.body import Body
from sora.ephem import EphemHorizons

__all__ = ['filter_negative_chord', 'positionv', 'add_arrow']


def positionv(star, ephem, observer, time):
    """Calculates the position and velocity of the occultation shadow relative
    to the observer.

    Parameters
    ----------
    star : `sora.Star`
        The coordinate of the star in the same reference frame as the ephemeris.
        It must be a Star object.

    ephem : `sora.Ephem`
        The object ephemeris. It must be an Ephemeris object.

    observer : `sora.Observer`
        The Observer information. It must be an Observer object.

    time : `astropy.time.Time`
        Reference instant to calculate position and velocity. It can be a string
        in the ISO format (yyyy-mm-dd hh:mm:ss.s) or an astropy Time object.

    Returns
    -------
    f, g, vf, vg : `float`
        The orthographic projection of the shadow relative to the observer.
        ``'f'`` is in the x-axis (East-West direction; East positive).
        ``'g'`` is in the y-axis (North-South direction; North positive).
        ``vf`` and ``vg`` are the corresponding velocities, in km/s.
    """
    from sora.ephem import EphemPlanete, EphemJPL, EphemKernel, EphemHorizons
    from sora.observer import Observer
    from sora.star import Star
    from astropy.time import Time

    if type(star) != Star:
        raise ValueError('star must be a Star object')
    if type(ephem) not in [EphemPlanete, EphemJPL, EphemKernel, EphemHorizons]:
        raise ValueError('ephem must be an Ephemeris object')
    if type(observer) != Observer:
        raise ValueError('observer must be an Observer object')
    time = Time(time)

    coord = star.geocentric(time)
    dt = 0.1*u.s

    if type(ephem) == EphemPlanete:
        ephem.fit_d2_ksi_eta(coord, verbose=False)
    ksio1, etao1 = observer.get_ksi_eta(time=time, star=coord)
    ksie1, etae1 = ephem.get_ksi_eta(time=time, star=coord)

    f = ksio1-ksie1
    g = etao1-etae1

    ksio2, etao2 = observer.get_ksi_eta(time=time+dt, star=coord)
    ksie2, etae2 = ephem.get_ksi_eta(time=time+dt, star=coord)

    nf = ksio2-ksie2
    ng = etao2-etae2

    vf = (nf-f)/0.1
    vg = (ng-g)/0.1

    return f, g, vf, vg


# Bound temporary arrays even for densely sampled paths. A float64 array
# of this size uses 12 MB. Several coordinate arrays coexist.
_MAX_PAIRS = 1_500_000


def _outside_ellipses(f, g, sigma, center_f, center_g, radius, oblateness, angle):
    """Test every solution against one path segment."""
    from sora.extra.utils import _ellipse_radius

    df = f[None, :] - center_f[:, None]
    dg = g[None, :] - center_g[:, None]
    # Preserve rounding at tangencies: hypot can change the strict test.
    r = np.sqrt(df**2 + dg**2)
    cut = r < 1.5 * radius[:, None]
    theta = np.arctan2(dg, df)
    model = _ellipse_radius(theta, radius[:, None], oblateness[:, None], angle[:, None], where=cut)
    return np.all((r - model + sigma > 0) | ~cut, axis=1)


def _negative_chord_block(args):
    """Prune distant points and reject obvious crossings before the full test."""
    f, g, sigma, center_f, center_g, radius, oblateness, angle = args
    params = center_f, center_g, radius, oblateness, angle
    keep = np.ones(len(radius), dtype=bool)
    for start in range(0, len(f), _MAX_PAIRS):
        path = slice(start, start + _MAX_PAIRS)
        fp, gp = f[path], g[path]
        # The distance to the rectangle enclosing all centers is a lower
        # bound on the distance to every center, even for a curved path.
        df = fp - np.clip(fp, np.fmin.reduce(center_f), np.fmax.reduce(center_f))
        dg = gp - np.clip(gp, np.fmin.reduce(center_g), np.fmax.reduce(center_g))
        near = np.sqrt(df**2 + dg**2) < 1.5 * np.fmax.reduce(radius)
        if not near.any():
            continue
        fp, gp = fp[near], gp[near]

        # A single failed point rejects a solution. Try a likely crossing
        # first, without assuming the path is straight or evenly sampled.
        i = np.argmin((fp - center_f.mean())**2 + (gp - center_g.mean())**2)
        keep &= _outside_ellipses(fp[i:i + 1], gp[i:i + 1], sigma, *params)
        if not keep.any():
            break
        if len(fp) > 1:
            keep[keep] = _outside_ellipses(fp, gp, sigma, *(x[keep] for x in params))
    return keep


def filter_negative_chord(chord, chisquare, step=1, sigma=0, *, block_size=100_000, threads=1):
    """Filters ellipse solutions that are incompatible with a negative chord.

    Parameters
    ----------
    chord : `sora.occultation.Chord`
        Chord object, must be associated to an Occultation to work.

    chisquare : `sora.extra.ChiSquare`
        ChiSquare object returned by `fit_ellipse`.

    step : `int`, `float`, `str`
        If a number, it corresponds to the step, in seconds, for each point of
        the chord path. The step can also be equal to ``'exposure'``. In this
        case, the chord path will consider the LightCurve individual times and
        exptime.

    sigma : `int`, `float`, default=0
        Uncertainty of the expected ellipse, in km.

    block_size : `int`, default=100000
        Maximum solutions per block. Blocks are reduced automatically to
        process at most 1,500,000 solution and path point pairs at a time
        per worker. Longer paths are split into segments.

    threads : `int`, default=1
        Number of worker processes. The default runs in the calling process.
        Temporary memory scales with the number of active workers.

    Returns
    -------
    filtered_chisquare : `sora.extra.ChiSquare`
        ChiSquare object containing only the ellipse solutions compatible with
        the negative chord. Blocking and parallel execution preserve the
        original selection and row order.
    """
    from multiprocessing import Pool
    from operator import index

    from sora.config.visuals import progressbar
    from sora.extra import ChiSquare

    block_size, threads = index(block_size), index(threads)
    if block_size < 1 or threads < 1:
        raise ValueError('block_size and threads must be positive')
    if step == 'exposure':
        try:
            step = chord.lightcurve.exptime/10.
        except AttributeError:
            raise AttributeError('Chord.lightcurve does not have "exptime"')
        time_all = np.arange(chord.lightcurve.time.min(), chord.lightcurve.time.max(), step)
        time_exposure = np.array([])
        for i in range(len(chord.lightcurve.time)):
            event_model = (time_all > chord.lightcurve.time[i] - chord.lightcurve.exptime/2.) & (
                        time_all < chord.lightcurve.time[i] + chord.lightcurve.exptime/2.)
            time_exposure = np.append(time_exposure, time_all[event_model])
            f_all, g_all = chord.get_fg(time=time_exposure*u.s + chord.lightcurve.tref)
    else:
        f_all, g_all = chord.path(segment='full', step=step)

    f_all, g_all = np.atleast_1d(f_all, g_all)
    block_size = min(block_size, max(1, _MAX_PAIRS // max(1, len(f_all))))
    n = len(chisquare.data['chi2'])
    starts = range(0, n, block_size)
    keep = np.empty(n, dtype=bool)
    keys = ('center_f', 'center_g', 'equatorial_radius', 'oblateness', 'position_angle')
    blocks = ((f_all, g_all, sigma, *(chisquare.data[key][i:i + block_size] for key in keys))
              for i in starts)

    def collect(masks):
        for i in progressbar(starts, 'Filter chord: {}'.format(chord.name)):
            keep[i:i + block_size] = next(masks)

    if threads == 1 or len(starts) <= 1:
        collect(map(_negative_chord_block, blocks))
    else:
        with Pool(processes=min(threads, len(starts))) as pool:
            collect(pool.imap(_negative_chord_block, blocks))

    filtered_chisquare = ChiSquare(chisquare.data['chi2'][keep], chisquare.npts,
                                   center_f=chisquare.data['center_f'][keep],
                                   center_g=chisquare.data['center_g'][keep],
                                   equatorial_radius=chisquare.data['equatorial_radius'][keep],
                                   oblateness=chisquare.data['oblateness'][keep],
                                   position_angle=chisquare.data['position_angle'][keep])
    return filtered_chisquare


def calc_geometric_albedo(equivalent_radius, H_obj, equivalent_radius_error=0, H_obj_error=0, H_sun=-26.74, verbose=True):
    """Calculates the geometric albedo.

    Parameters
    ----------
    equivalent_radius : `float`, `int`
        Equivalent radius of the occulting body, in km.

    H_obj : `float`, `int`
        Occulting body's absolute magnitude.

    equivalent_radius_error : `float`, `int`, default=0
        Equivalent radius uncertainty of the occulting body, in km.

    H_obj_error : `float`, `int`, default=0
        Occulting body's absolute magnitude uncertainty.

    H_sun : `float`, `int`, default=-26.74
        Sun absolute magnitude.

    verbose : `bool`, default=True
        If True, prints the calculated albedo.

    Returns
    -------
    geometric_albedo : `float`
        Geometric albedo.

    delta_albedo : `float`
        Geometric albedo uncertainty.
    """
    geometric_albedo = (10**(0.4*(H_sun - H_obj))) * ((u.au.to('km')/equivalent_radius)**2)
    H_obj_error = np.absolute(H_obj_error)
    equivalent_radius_error = np.absolute(equivalent_radius_error)
    albedo_error_p = (10**(0.4*(H_sun - H_obj+H_obj_error))) * ((u.au.to('km')/(equivalent_radius+equivalent_radius_error))**2)    
    albedo_error_m = (10**(0.4*(H_sun - H_obj-H_obj_error))) * ((u.au.to('km')/(equivalent_radius-equivalent_radius_error))**2)
    delta_albedo = np.absolute(albedo_error_p - albedo_error_m)
    if verbose:
        if (H_obj_error != 0) or (equivalent_radius_error != 0):
            print('geometric albedo: {:.3f} +/- {:.3f} \n'.format(geometric_albedo, delta_albedo))
        else:
            print('geometric albedo: {:.3f} \n'.format(geometric_albedo))
    return geometric_albedo, delta_albedo


def add_arrow(line, position=None, direction='right', size=15, color=None):
    """Adds an arrow to a chord.

    Parameters
    ----------
    line : `matplotlib.lines.Line2D`
        Line2D object that receives the arrow.

    position : `float`, `int`, optional
        x-position of the arrow. If None, mean of xdata is taken.

    direction : `str`, default='right'
        Arrow direction. It can be ``'left'`` or ``'right'``.

    size : `float`, `int`, default=15
        Size of the arrow in font-size points.

    color : `str`, optional
        Arrow color. If None, the line color is used.

    See Also
    --------
    https://stackoverflow.com/a/34018322/3137585
    """

    if color is None:
        color = line.get_color()

    xdata = line.get_xdata()
    ydata = line.get_ydata()

    if position is None:
        position = xdata.mean()
    # find closest index
    start_ind = np.argmin(np.absolute(xdata - position))
    if direction == 'right':
        end_ind = start_ind + 1
    else:
        end_ind = start_ind - 1

    line.axes.annotate('',
                       xytext=(xdata[start_ind], ydata[start_ind]),
                       xy=(xdata[end_ind], ydata[end_ind]),
                       arrowprops=dict(arrowstyle="->", color=color),
                       size=size
                       )


def calc_sun_dif_ld(body_coord, star_coord, time, observer="geocenter"):
    """Computes differential light deflection of star and body caused by the Sun.

    Parameters
    ----------
    body_coord : `astropy.coordinates.SkyCoord`
        The astrometric coordinate of the body at the given time.

    star_coord : `astropy.coordinates.SkyCoord`
        The astrometric coordinate of the star at the given time.

    time : `astropy.time.Time`
        Time for computing the light deflection and the position of the Sun.

    observer : `str`, `sora.Observer`, `sora.Spacecraft`, default='geocenter'
        Observer used to compute the position of the Sun.

    Returns
    -------
    ld_ra, ld_dec : `astropy.coordinates.Angle`
        The offsets in right ascension and declination of the object relative
        to the star, considering the light deflection caused by the Sun.
    """
    import erfa
    from astropy.coordinates import SkyCoord

    sun = Body(name='Sun', spkid='10', ephem=EphemHorizons(name='Sun', spkid=10, id_type='majorbody'),
               GM=const.G * (1 * u.M_sun), database=None)
    pos_sun = sun.get_position(time=time, observer=observer)
    bm = 1  # Sun Mass in Solar Masses

    e = -(pos_sun.cartesian.xyz / pos_sun.cartesian.norm()).value  # unitary vector Sun -> observer
    em = pos_sun.distance.to(u.AU).value  # distance Sun -> observer in AU

    pbody = (body_coord.cartesian.xyz / body_coord.cartesian.norm()).value  # unitary vector observer -> body
    pbs = (body_coord.cartesian - pos_sun.cartesian)  # vector Sun -> body
    q = (pbs.xyz / pbs.norm()).value  # unitary vector Sun -> body

    # computes the gravitational light deflection, return new normalized vector observer -> body
    ds_body = erfa.ld(bm, pbody, q, e, em, 0)

    os_body = SkyCoord(*ds_body * body_coord.cartesian.norm(), representation_type='cartesian')
    dra_b, ddec_b = body_coord.spherical_offsets_to(os_body)  # computes offset between corrected and astrometric

    pstar = (star_coord.cartesian.xyz / star_coord.cartesian.norm()).value  # unitary vector observer -> star
    pbs = (star_coord.cartesian - pos_sun.cartesian)  # vector Sun -> star
    q = (pbs.xyz / pbs.norm()).value  # unitary vector Sun -> star

    # computes the gravitational light deflection, return new normalized vector observer -> body
    ds_star = erfa.ld(bm, pstar, q, e, em, 0)

    os_star = SkyCoord(*ds_star * star_coord.cartesian.norm(), representation_type='cartesian')
    dra_s, ddec_s = star_coord.spherical_offsets_to(os_star)  # computes offset between corrected and astrometric

    return dra_b - dra_s, ddec_b - ddec_s
