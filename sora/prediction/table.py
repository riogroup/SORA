import glob
import os
import warnings

import astropy.units as u
import numpy as np
from astropy.coordinates import SkyCoord, get_body
from astropy.table import Table, Row, Column
from astropy.time import Time
from astropy.utils.exceptions import AstropyWarning

from sora.config import input_tests

__all__ = ['PredictionTable']


class PredictRow(Row):
    """Astropy Row object modified for prediction purposes."""

    def plot_occ_map(self, **kwargs):
        """Plots an occultation map for this prediction row.

        Parameters
        ----------
        radius : `int`, `float`, optional
            The radius of the shadow. If not given it uses saved value.

        nameimg : `str`, optional
            Change the name of the image saved.

        path : `str`, default='.'
            Path to a directory where to save map.

        resolution : `int`, optional
            Cartopy feature resolution. When omitted, uses the configured value.
            ``1`` means a resolution of "10m"; ``2`` means "50m"; and ``3``
            means "100m".

        states : `bool`, optional
            If True, plots the states borders of the countries. The states
            of some countries will only be shown depending on the resolution.
            When omitted, uses the configured value.

        zoom : `int`, `float`
            Zooms in or out of the map.

        centermap_geo : `list`, default=None
            Center the map given coordinates in longitude and latitude. It must be
            a list with two numbers.

        centermap_delta : `list`, default=None
            Displace the center of the map by a displacement in X and Y, in km.
            It must be a list with two numbers.

        centerproj : `list`, optional
            Rotates the Earth to show occultation with the center projected at a
            given longitude and latitude. It must be a list with two numbers.

        labels : `bool`, optional
            Plots text above and below the map with the occultation parameters.
            When omitted, uses the configured value.

        meridians : `int`, `float`, optional
            Plots lines representing the meridians for the given interval, in
            degrees. When omitted, uses the configured value.

        parallels : `int`, `float`, optional
            Plots lines representing the parallels for the given interval, in
            degrees. When omitted, uses the configured value.

        sites : `dict`, `str`, optional
            Plots site positions in map. It must be a python dictionary where the
            key is the `name` of the site, and the value is a list with `longitude`,
            `latitude`, `delta_x`, `delta_y`, `color` and `marker`. `delta_x` and
            `delta_y` are displacement, in km, from the point position of the site
            in the map and the `name`. `color` is the color of the point. `marker` is
            the symbols used for each station following matplotlib.pyplot properties.

        site_name : `bool`, optional
            If True, plots the names of the given sites. Otherwise, plots only
            the points. When omitted, uses the configured value.

        site_box_alpha : `int`, `float`, optional
            Sets the transparency of a box surrounding each station name. 0 is
            transparent and 1 is opaque. When omitted, uses the configured
            value.

        countries : `dict`, `str`, optional
            Plots the names of countries. It must be a python dictionary where the
            key is the name of the country and the value is a list with longitude
            and latitude of the lower left part of the text.

        offset : `list`, default=[0.0, 0.0]
            Applies an offset to the ephemeris, calculating new CA and instant of
            CA. It is a pair of `delta_RA*cosDEC` and `delta_DEC`.

        mapstyle : `int`, optional
            Define the color style of the map. When omitted, uses the configured
            value. ``1`` is the black and white scale; ``2`` is a colored map.

        error : `int`, `float`
            Ephemeris error in mas. It plots a dashed line representing radius + error.

        ercolor : `str`
            Changes the color of the lines of the error bar.

        ring : `int`, `float`
            Plots a dashed line representing the location of a ring. It is given
            in km, from the center.

        rncolor : `str`
            Changes the color of ring lines.

        atm : `int`, `float`
            Plots a dashed line representing the location of an atmosphere. It is
            given in km, from the center.

        atcolor : `str`
            Changes the color of atm lines.

        chord_delta : `list`
            List with distances from center to plot chords.

        chord_geo : `2d-list`
            List with pairs of coordinates to plot chords.

        chcolor : `str`, default='grey'
            Color of the line of the chords.

        heights : `list`, optional
            It plots a circular dashed line showing the locations where the observer
            would observe the occultation at a given height above the horizons.
            This must be a list.

        hcolor : `str`
            Changes the color of the height lines.

        mapsize : `list`, optional
            The size of the figure, in cm. When omitted, uses the configured
            value. It must be a list with two values.

        cpoints : `int`, `float`, optional
            Interval for the small points marking the center of shadow, in seconds.
            When omitted, uses the configured value.

        ptcolor : `str`
            Change the color of the center points.

        alpha : `float`, optional
            The transparency of the night shade, where 0.0 is full transparency and
            1.0 is full black. When omitted, uses the configured value.

        fmt : `str`, optional
            The format used to save the image. When omitted, uses the configured
            value. It is parsed directly by `matplotlib.pyplot`.

        dpi : `int`, optional
            Resolution in "dots per inch". When omitted, uses the configured
            value.

        lncolor : `str`
            Changes the color of the line that represents the limits of the shadow
            over Earth.

        outcolor : `str`
            Changes the color of the lines that represents the limits of the shadow
            outside Earth.

        nscale : `int`, `float`, optional
            Arbitrary scale for the size of the name of the site. When omitted,
            uses the configured value.

        cscale : `int`, `float`, optional
            Arbitrary scale for the name of the country. When omitted, uses the
            configured value.

        sscale : `int`, `float`, optional
            Arbitrary scale for the size of point of the site. When omitted,
            uses the configured value.

        pscale : `int`, `float`, optional
            Arbitrary scale for the size of the points that represent the center of
            the shadow. When omitted, uses the configured value.

        arrow : `bool`, optional
            If True, it plots the arrow with the occultation direction. When
            omitted, uses the configured value.

        ephem : `str`, `list` of `str`, `bool`, optional
            Ephemeris version or kernel identifier(s) to print in the map footer
            when ``labels=True``. If ``True``, reads ``self.meta['ephem']``
            when present (warns and omits if absent). Pass ``False`` or ``None``
            to omit.

        prediction_date : `str`, `astropy.time.Time`, `bool`, optional
            Date of prediction to print in the map footer when ``labels=True``.
            If ``True``, reads ``self.meta['prediction_date']`` when present
            (warns and omits if absent, rather than substituting today's date).
            Also accepts a scalar ``Time`` or free-form string. Pass ``False``
            or ``None`` to omit.


        Notes
        -----
        Only one of centermap_geo and centermap_delta can be given.
        """
        import warnings
        from .occmap import plot_occ_map

        radius = kwargs.pop('radius', self.meta['radius'])
        if kwargs.get('ephem') is True:
            ephem_meta = self.meta.get('ephem', None)
            if not ephem_meta:
                warnings.warn("ephem metadata is not available; omitting ephemeris from map.", UserWarning)
                kwargs['ephem'] = None
            else:
                kwargs['ephem'] = ephem_meta
        if kwargs.get('prediction_date') is True:
            pred_meta = self.meta.get('prediction_date', None)
            if not pred_meta:
                warnings.warn(
                    "prediction_date metadata is not available; omitting prediction date from map.",
                    UserWarning,
                )
                kwargs['prediction_date'] = None
            else:
                kwargs['prediction_date'] = pred_meta
        mag = 0
        for col in self.colnames:
            if self.columns[col].unit == u.mag:
                mag = self[col]
                break
        mag20 = mag + 2.5 * np.log10(np.absolute(self['Vel']) / 20.0)
        plot_occ_map(self.meta['name'], radius, coord=self['ICRS Star Coord at Epoch'], time=self['Epoch'],
                     ca=float(self['C/A']), pa=float(self['P/A']), vel=float(self['Vel']), dist=float(self['Dist']),
                     mag=mag20, band=col, longi=float(self['long']), **kwargs)


class PredictionTable(Table):
    """Astropy Table object modified for prediction purposes."""
    Row = PredictRow

    def __init__(self, *args, **kwargs):
        if 'time' in kwargs:
            values = {}
            time = Time(kwargs['time'])
            time.delta_ut1_utc = 0.0
            time.format = 'iso'
            if time.isscalar:
                time = Time([time])
            values['Epoch'] = Column(time)

            def coord_fmt(value):
                return value.to_string('hmsdms', precision=5, sep=' ')

            coord = SkyCoord(kwargs['coord_star'], unit=(u.hourangle, u.deg))
            values['ICRS Star Coord at Epoch'] = Column(coord, format=coord_fmt)
            try:
                coord_geo = SkyCoord(kwargs['coord_obj'])
            except:
                coord_geo = SkyCoord(kwargs['coord_obj'], unit=(u.hourangle, u.deg))
            values['Geocentric Object Position'] = Column(coord_geo, format=coord_fmt)
            values['C/A'] = Column(kwargs['ca'], format='5.3f', unit='arcsec')
            values['P/A'] = Column(kwargs['pa'], format='6.2f', unit='deg')
            values['Vel'] = Column(kwargs['vel'], format='-6.2f', unit='km/s')
            values['Dist'] = Column(kwargs['dist'], format='7.3f', unit='AU')
            del(kwargs['time'], kwargs['coord_star'], kwargs['coord_obj'], kwargs['ca'],
                kwargs['pa'], kwargs['vel'], kwargs['dist'])
            if 'mag' not in kwargs.keys() and 'mag_20' not in kwargs.keys():
                raise ValueError('User must provide "mag" or "mag_20" parameters')
            if 'mag' in kwargs.keys():
                if not isinstance(kwargs['mag'], dict):
                    kwargs['mag'] = {'G': kwargs['mag']}
                for band, vals in kwargs['mag'].items():
                    values[band] = Column(np.array(vals, ndmin=1), format='6.3f', unit='mag')
                del kwargs['mag']
            if 'long' in kwargs.keys():
                values['long'] = Column(kwargs['long'], unit='deg', format='3.0f')
                del kwargs['long']
            else:
                values['long'] = Column((coord.ra - time.sidereal_time('mean', 'greenwich')).wrap_at(360*u.deg),
                                        unit='deg', format='3.0f')
            if 'loct' in kwargs.keys():
                values['loct'] = Column(kwargs['loct'], unit='hh:mm')
                del kwargs['loct']
            else:
                longi = (coord.ra - time.sidereal_time('mean', 'greenwich')).wrap_at(360*u.deg)
                ntime = time + longi.hour*u.hour
                values['loct'] = Column(['{}'.format(t.iso[11:16]) for t in ntime], unit='hh:mm')
            moon_pos = get_body('moon', time)
            values['M-G-T'] = Column(moon_pos.separation(coord, origin_mismatch="ignore"), unit='deg', format='3.0f')
            sun_pos = get_body('sun', time)
            values['S-G-T'] = Column(sun_pos.separation(coord, origin_mismatch="ignore"), unit='deg', format='3.0f')
            catalogue = kwargs.get('meta', {}).get('catalogue', '')
            if 'source' in kwargs.keys():
                values[f'{catalogue} Source ID'] = Column(kwargs['source'], dtype='str')
                del kwargs['source']
            else:
                values[f'{catalogue} Source ID'] = Column(np.repeat('', len(time)))
            super().__init__(values, **kwargs)
        else:
            super().__init__(*args, **kwargs)

    def __itens_by_epoch(self, date):
        """Gets the item list for all occultations that match the given date.

        Parameters
        ----------
        date : `str`
            Date to match.

        Returns
        -------
        item : `list`
            The list of occultations that match the date.
        """
        col = self['Epoch']
        arr = list([i for i, c in enumerate(col) if c.iso.startswith(date)])
        return arr

    def __getitem__(self, item):
        """Selects predictions by column, row, or ISO date prefix."""
        if isinstance(item, str) and item not in self.colnames:
            arr = self.__itens_by_epoch(item)
            if len(arr) == 0:
                raise KeyError('No prediction corresponds to time "{}"'.format(item))
            elif len(arr) > 1:
                return self[arr]
            else:
                return self.Row(self, arr[0])
        return super().__getitem__(item)

    @classmethod
    def from_praia(cls, filename, name, **kwargs):
        """Creates a PredictionTable by reading a PRAIA table.

        Parameters
        ----------
        filename : `str`
            Path to the PRAIA table file.

        name : `str`
            Name of the object of the prediction.

        radius : `int`, `float`, optional
            Object radius, in km.
            If not given, it is searched in online database.
            When not found online, the default is set to zero.

        Returns
        -------
        table : `sora.prediction.PredictionTable`
            A PredictionTable object.
        """
        from sora.body.utils import search_satdb, search_sbdb
        if not os.path.isfile(filename):
            raise IOError('File {} not found'.format(filename))
        input_tests.check_kwargs(kwargs, allowed_kwargs=['radius'])
        try:
            dados = np.loadtxt(
                filename, skiprows=41,
                usecols=(0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 25, 26, 27, 28, 29),
                dtype={'names': ('dia', 'mes', 'ano', 'hor', 'min', 'sec', 'afh', 'afm', 'afs', 'ded',
                                 'dem', 'des', 'afh2', 'afm2', 'afs2', 'ded2', 'dem2', 'des2', 'ca',
                                 'pa', 'vel', 'delta', 'mR', 'mK', 'long', 'loct', 'ora', 'ode'),
                       'formats': ('S30', 'S30', 'S30', 'S30', 'S30', 'S30', 'S20', 'S20', 'S20',
                                   'S20', 'S20', 'S20', 'S20', 'S20', 'S20', 'S20', 'S20', 'S20',
                                   'f4', 'f4', 'f4', 'f4', 'f4', 'f4', 'f4', 'S20', 'f4', 'f4')}, ndmin=1)
        except:
            raise IOError('{} is not in PRAIA format or does not have any occultation'.format(filename))

        f = open(filename, 'r')
        lines = f.readlines()
        f.close()

        max_ca = float(lines[14].split()[-2])*u.arcsec

        # reading coordinates
        coor = np.char.array(dados['afh'], unicode=True)
        for i in ['afm', 'afs', 'ded', 'dem', 'des']:
            coor = np.core.defchararray.add(coor, ' ')
            coor = np.core.defchararray.add(coor, np.char.array(dados[i], unicode=True))
        coord_star = SkyCoord(coor, frame='icrs', unit=(u.hourangle, u.degree))

        coor = np.char.array(dados['afh2'], unicode=True)
        for i in ['afm2', 'afs2', 'ded2', 'dem2', 'des2']:
            coor = np.core.defchararray.add(coor, ' ')
            coor = np.core.defchararray.add(coor, np.char.array(dados[i], unicode=True))
        coord_obj = SkyCoord(coor, frame='icrs', unit=(u.hourangle, u.degree))

        # reading time
        tim = np.char.array(dados['ano'], unicode=True)
        len_iso = ['-', '-', ' ', ':', ':']
        arr = ['mes', 'dia', 'hor', 'min', 'sec']
        for i in np.arange(len(arr)):
            tim = np.core.defchararray.add(tim, len_iso[i])
            tim = np.core.defchararray.add(tim, np.char.array(dados[arr[i]], unicode=True))
        time = Time(np.char.array(tim) + '000')

        # defining parameters
        try:
            data = search_satdb(name.lower())
            radius = data.get('diameter', 0) / 2
        except ValueError:
            try:
                data = search_sbdb(name.lower())
                radius = data.get('diameter', 0)/2
            except ValueError:
                radius = 0
        error_ra, error_dec = 0, 0
        radius = kwargs.get('radius', radius)*u.km
        meta = {'name': name, 'radius': radius, 'max_ca': max_ca, 'ephem': lines[17].split()[-1],
                'error_ra': error_ra*1000, 'error_dec': error_dec*1000}
        mag = dados['mR'] - 2.5 * np.log10(np.absolute(dados['vel']) / 20.0)
        return cls(time=time, coord_star=coord_star, coord_obj=coord_obj, ca=dados['ca'], pa=dados['pa'],
                   vel=dados['vel'], mag=mag, dist=dados['delta'],
                   long=dados['long'], loct=dados['loct'], meta=meta)

    def to_praia(self, filename):
        """Writes PredictionTable to PRAIA format.

        Parameters
        ----------
        filename : `str`
            Name of the file where the table will be saved.
        """
        from .values import praia_occ_head
        f = open(filename, 'w')
        f.write(praia_occ_head.format(max_ca=self.meta['max_ca'].to(u.arcsec), size=len(self),
                                      ephem=self.meta.get('ephem', 'ephem')))
        for time, coord, coord_geo, ca, pa, vel, dist, *mag, longi, loct, md, sd, source in self.iterrows():
            dmag = 2.5 * np.log10(np.absolute(vel) / 20.0)
            mag_20 = mag[0] + dmag
            f.write("\n {} {} {}  {}  {}   {}   {:5.3f}  {:6.2f} {:-6.2f} {:5.2f} {:4.1f} "
                    "{:-4.1f} {:-4.1f} {:-4.1f}   {:3.0f}. {}       0.0      0.0 ok g2 0    0    0    0    0".
                    format(time.iso[8:10], time.iso[5:7], time.iso[:4], time.iso[11:21].replace(':', ' '),
                           coord.to_string('hmsdms', precision=4, sep=' '), coord_geo.to_string('hmsdms', precision=4, sep=' '),
                           ca, pa, vel, dist, mag_20, dmag, dmag, dmag, longi, loct))
        f.close()

    def to_ow(self, ow_des, mode='append'):
        """Writes PredictionTable to OccultWatcher feeder update file format.

        Tables will be saved in two files: "tableOccult_update.txt" and "LOG.dat".

        Parameters
        ----------
        ow_des : `str`
            Occult Watcher designation for the object.

        mode : `str`, default='append'
            Use ``'append'`` to append table to already existing file and
            ``'restart'`` to overwrite existing file.
        """
        from .values import ow_occ_head
        modes = {'append': 'a+', 'restart': 'w'}
        if mode not in modes.keys():
            raise ValueError('mode param must be "append" or "restart".')

        f = open('tableOccult_update.txt', modes[mode])
        if self.meta['radius'] == 0.0:
            warnings.warn('radius is 0.0, please update the value manually in "tableOccult_update.txt" '
                          'before submitting the file')
        if (self.meta['error_ra'] == 0.0) or (self.meta['error_ra'] == 0.0):
            warnings.warn('error_ra and/or error_dec is 0.0, please update the value manually in '
                          '"tableOccult_update.txt" before submitting the file')
        f.write(ow_occ_head.format(name=self.meta['name'], ephem=self.meta.get('ephem', 'ephem'),
                                   max_ca=self.meta['max_ca'].to(u.arcsec), size=len(self),
                                   radius=self.meta['radius'], ow_des=ow_des))
        for time, coord, coord_geo, ca, pa, vel, dist, *mag, longi, loct, md, sd, source in self.iterrows():
            dmag = 2.5 * np.log10(np.absolute(vel) / 20.0)
            mag_20 = mag[0] + dmag
            f.write('{} {} {}  {}   {}   {}   {:5.3f}  {:6.2f} {:-7.3f} {:7.3f} '
                    '{:4.1f} {:-4.1f}   {:3.0f}. {}  {:4.0f}  {:4.0f}\n'.
                    format(time.iso[8:10], time.iso[5:7], time.iso[:4], time.iso[11:20].replace(':', ' '),
                           coord.to_string('hmsdms', precision=4, sep=' ')[:-1],
                           coord_geo.to_string('hmsdms', precision=4, sep=' ')[:-1],
                           ca, pa, vel, dist, mag_20, dmag, longi, loct,
                           self.meta.get('error_ra', 0), self.meta.get('error_dec', 0))
                    )
        f.write(' '+'-'*148+'\n')
        f.close()

        f = open('LOG.dat', modes[mode])
        t = Time.now()
        for time in self['Epoch']:
            t0 = Time(time.isot.split('T')[0] + ' 00:00:00.0')
            dt = (time-t0).jd*24
            f.write('{} {:5s} {}-{:06.3f}\n'.format(t.isot[:-7], ow_des, time.isot.split('T')[0], dt))
        f.close()

    def plot_occ_map(self, **kwargs):
        from astropy.utils.exceptions import AstropyWarning
        with warnings.catch_warnings():
            warnings.simplefilter('ignore', AstropyWarning)
            basename = kwargs.get('nameimg', None)
            for i in range(len(self)):
                if basename and len(self) > 1:
                    kwargs['nameimg'] = f'{basename}_{i}'
                self[i].plot_occ_map(**kwargs)

    plot_occ_map.__doc__ = PredictRow.plot_occ_map.__doc__

    def remove_occ(self, date):
        """Removes stellar occultations from table.

        Parameters
        ----------
        date : `str`, `list`
            Date or list of dates of the occultation to be removed.
            The dates must be as shown in the 'Epoch' column. If the date is not
            complete, the function will select all occultations that match the
            given string. For instance, ``date='2020-06'`` will remove all
            occultations from the month of June 2020.
        """
        if type(date) == str:
            date = [date]
        itens = list(set([y for d in date for y in self.__itens_by_epoch(d)]))
        self.remove_rows(itens)

    def keep_from_selected_images(self, path='.'):
        """Keeps predictions whose images were not deleted in a given path.

        This function uses the name of the images to identify predictions.
        The name must be the automatic one generated by plot_occ_map().
        The format of the image is not relevant.

        Parameters
        ----------
        path : `str`, default='.'
            Path where images are located.
        """
        itens = []
        for i, tca in enumerate(self['Epoch']):
            name = '{}_{}'.format(self.meta['name'], tca.isot.replace(':', '_'))
            if not glob.glob(os.path.join(path, name)+'*'):
                itens.append(i)
        self.remove_rows(itens)
