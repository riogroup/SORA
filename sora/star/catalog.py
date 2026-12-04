from abc import ABCMeta, abstractmethod
from dataclasses import dataclass
from numbers import Real
import warnings

import astropy.units as u
import numpy as np
import pyvo
import requests
from astropy.coordinates import SkyCoord
from astropy.time import Time
from astroquery.vizier import Vizier
from astroquery.exceptions import EmptyResponseError, TableParseError

from sora.config.input_tests import SelectDefault


VIZIER_SERVERS = (
    "vizier.cfa.harvard.edu",
    "vizier.cds.unistra.fr",
)

# HTTP request timeouts in seconds, shared by Gaia, VizieR and NOMAD queries.
STAR_QUERY_TIMEOUT = 60
REGION_QUERY_TIMEOUT = 120


class _TimeoutSession(requests.Session):
    """Apply a finite timeout to the HTTP requests issued by PyVO."""

    def __init__(self, timeout):
        if (isinstance(timeout, (bool, np.bool_)) or not isinstance(timeout, Real)
                or not np.isfinite(timeout) or timeout <= 0):
            raise ValueError('timeout must be a positive finite number of seconds')
        super().__init__()
        self.request_timeout = timeout

    def request(self, method, url, **kwargs):
        if kwargs.get('timeout') is None:
            kwargs['timeout'] = self.request_timeout
        return super().request(method, url, **kwargs)

class VizierQueryError(ValueError):
    """A VizieR query failed on the attempted servers."""


def _vizier_failure(catalogue, failures, attempted):
    return VizierQueryError(
        f'VizieR query failed for {catalogue}. '
        f'Servers attempted: {", ".join(attempted)}.\n'
        + '\n'.join(failures)
    )


def _vizier_service_failure(error):
    """Retry only transport failures and selected HTTP service errors."""
    if isinstance(error, (requests.ConnectionError, requests.Timeout, TimeoutError)):
        return True
    if isinstance(error, requests.HTTPError) and error.response is not None:
        status = error.response.status_code
        return status in (404, 408, 429) or 500 <= status <= 599
    return False


def query_vizier_servers(factory, method, catalogue, client_options, query_options,
                         *, automatic=False):
    """Query VizieR, optionally using the internal order and warning on switches."""
    options = dict(client_options)
    if automatic and 'vizier_server' in options:
        raise ValueError('Configure the internal VIZIER_SERVERS order instead.')
    servers = VIZIER_SERVERS if automatic else (None,)
    attempted = []
    failures = []
    for index, server in enumerate(servers):
        client = factory(**options, **({'vizier_server': server} if server else {}))
        host = client.VIZIER_SERVER
        attempted.append(host)
        try:
            result = getattr(client, method)(catalog=catalogue, cache=False, **query_options)
        except (requests.RequestException, TimeoutError, TableParseError, EmptyResponseError) as error:
            failures.append(f'{host}: {error}')
            if index + 1 < len(servers) and _vizier_service_failure(error):
                warnings.warn(f'VizieR ({host}) failed for {catalogue}: {error}. '
                              f'Retrying on {servers[index + 1]}.')
                continue
            raise _vizier_failure(catalogue, failures, attempted) from error
        # A successful empty response ends the search, without contacting another host.
        tables = result.values() if hasattr(result, 'values') else result
        for table in tables:
            table.meta['vizier_server'] = host
        return result, host


@dataclass
class Catalogue(metaclass=ABCMeta):
    """Base class describing the columns and services used by a star catalogue."""

    name: str
    cat_path: str
    code: str
    ra: str
    dec: str
    epoch: (str, Time)
    pmra: str = None
    pmdec: str = None
    parallax: str = None
    rad_vel: str = None
    band: dict = None
    errors: list = None
    correlations: dict = None
    ruwe: str = None
    duplicated_source: str = None
    epoch_scale: str = None

    @property
    def _catalogue_service(self):
        """Returns the service used by the catalogue."""
        if hasattr(self, 'tap_url'):
            return 'TAP'
        return 'VizieR'

    @property
    def _catalogue_reference(self):
        """Returns the catalogue reference in its service."""
        return self.cat_path

    @property
    def _catalogue_description(self):
        """Returns a human-readable catalogue description."""
        return f'{self.name} ({self._catalogue_service}: {self._catalogue_reference})'

    @abstractmethod
    def search_star(self):
        """Searches for one star in the catalogue."""
        pass

    @abstractmethod
    def search_region(self, coord, radius=None, width=None, height=None, columns=None, verbose=False,
                      row_limit=10000000, timeout=REGION_QUERY_TIMEOUT, **kwargs):
        """Searches for stars in a sky region."""
        pass

    def parse_catalogue(self, table):
        """Parses a catalogue table into SORA star parameters.

        Parameters
        ----------
        table : `astropy.table.Table`
            Table with the parameters read from the catalogue server.

        Returns
        -------
        cat_info : `dict`
            Dictionary with catalogue parameters converted to SORA names and units.
        """
        output: dict = {'code': table[self.code].tolist()}
        params = ['ra', 'dec', 'pmra', 'pmdec', 'parallax', 'rad_vel']
        parameter_units = [
            u.deg, u.deg, u.mas / u.year, u.mas / u.year, u.mas, u.km / u.s
        ]
        uncertainty_units = [
            u.mas, u.mas, u.mas / u.year, u.mas / u.year, u.mas, u.km / u.s
        ]
        errors = {}
        if self.errors is None:
            self.errors = [None]*6
        for p, unit, err, err_unit in zip(params, parameter_units, self.errors, uncertainty_units):
            if not getattr(self, p, None):
                vals = np.zeros(len(table)) * unit
            else:
                vals = self._as_quantity(table, getattr(self, p), unit)
            vals[np.where(np.isnan(vals))] = 0 * unit
            output[p] = vals
            if err is not None and err in table.colnames:
                vals = self._as_quantity(table, err, err_unit)
                vals[np.where(np.isnan(vals))] = 0 * err_unit
                errors[p] = vals
        output['errors'] = errors
        if isinstance(self.epoch, Time):
            output['epoch'] = Time(np.repeat(self.epoch, len(table)))
        else:
            output['epoch'] = Time(self._as_array(table, self.epoch), format='jyear', scale=self.epoch_scale)
        if self.band is not None:
            bands = {}
            for keys, item in self.band.items():
                if item not in table.columns:
                    continue
                band_unit = u.Unit(table[item].unit) if table[item].unit is not None else u.mag
                bands[keys] = self._as_quantity(table, item, band_unit)
            output['band'] = bands
        return output

    @staticmethod
    def _column_name(column):
        """Returns a normalized table column name."""
        return column.replace('(', '_').replace(')', '_')

    def _as_array(self, table, column):
        """Returns a table column as a float array with masked values as NaN."""
        values = np.ma.asarray(table[self._column_name(column)])
        if np.ma.isMaskedArray(values):
            values = values.filled(np.nan)
        return np.asarray(values, dtype=float)

    def _as_quantity(self, table, column, unit):
        """Convert a column to ``unit``, assuming it only when no unit is given."""
        column_unit = getattr(table[self._column_name(column)], 'unit', None)
        source_unit = unit if column_unit is None else column_unit
        # TAP/VOTable readers may reject notation accepted by the generic parser.
        if isinstance(source_unit, u.UnrecognizedUnit):
            source_unit = u.Unit(str(source_unit))
        return (self._as_array(table, column) * u.Unit(source_unit)).to(unit)

    def get_simple_columns(self):
        """Returns the minimum set of columns required by SORA."""
        col_keys = ['code', 'ra', 'dec', 'pmra', 'pmdec', 'parallax', 'rad_vel', 'epoch']
        columns = [getattr(self, p) for p in col_keys if isinstance(getattr(self, p, None), str)]
        if self.band:
            columns.extend(self.band.values())
        return list(dict.fromkeys(columns))

    def get_choice_columns(self):
        """Returns the columns used when the user needs to choose one source."""
        columns = [self.ra, self.dec]
        if self.band:
            first_band = next(iter(self.band.values()), None)
            if first_band is not None:
                columns.append(first_band)
        return columns


class VizierCatalogue(Catalogue):
    """Defines parameters needed to download star information from VizieR.

    Parameters
    ----------
    name : `str`
        Name of the catalogue used by other processes.
    cat_path : `str`
        The path of the catalogue in the Vizier website.
        For instance, for GaiaEDR3, ``cat_path='I/350/gaiaedr3'``
    code : `str`
        Column name for the unique source identifier within the catalogue.
    ra : `str`
        Column name for right ascension within the catalogue.
    dec : `str`
        Column name for declination within the catalogue.
    epoch : `str`, `astropy.time.Time`
        The epoch of the catalogue. If it is defined in the catalogue, just pass
        the keyword within the catalogue. If the epoch is not present in the catalogue
        table, we must pass a Time object directly, for example ``epoch=Time('J2000')``,
        which defines the catalogue coordinates in J2000 TDB.
    pmra : `str`, optional
        Column name for the proper motion in RA*cos(DEC) within the catalogue.
        If not available, set it to None.
    pmdec : `str`, optional
        Column name for the proper motion in DEC within the catalogue.
        If not available, set it to None.
    parallax : `str`, optional
        Column name for parallax within the catalogue.
        If not available, set it to None.
    rad_vel : `str`, optional
        Column name for radial velocity within the catalogue.
    band : `dict` [`str`, `str`], optional
        A dictionary where the key is band name and the value is the
        keyword referring to the band within the catalogue.
        For instance, in Gaia: ``band={'G': 'Gmag'}``.
        If not available, set it to None.
    errors : `list` [`str`], optional
        A list with the 6 keywords that refer to the uncertainty parameters
        within the catalogue in the order: [ra, dec, pmra, pmdec, parallax, rad_vel].
        If some parameters are not available, please pass each one as None.
        Ex: ``errors=['eRA', 'eDEC', None, None, None, None]``, or ``errors=None`` if
        none of the errors is available.

    Examples
    --------

    To define the Gaia-EDR3 catalogue with `VizierCatalogue`, define an object like:

    >>> catalogue = VizierCatalogue(name='GaiaEDR3', cat_path='I/350/gaiaedr3', code='Source', ra='RA_ICRS', dec='DE_ICRS',
    >>>                             pmra='pmRA', pmdec='pmDE', epoch='Epoch', parallax='Plx', rad_vel='RVDR2', band={'G': 'Gmag'},
    >>>                             errors=['e_RA_ICRS', 'e_DE_ICRS', 'e_pmRA', 'e_pmDE', 'e_Plx', 'e_RVDR2'])

    """

    def __init__(self, **kwargs):
        """Initializes a VizierCatalogue object."""
        super(VizierCatalogue, self).__init__(**kwargs)

    @property
    def _catalogue_service(self):
        host = getattr(self, '_last_vizier_server', None)
        return f'VizieR ({host})' if host else 'VizieR'

    def search_star(self, code=None, coord=None, radius=None, *, timeout=STAR_QUERY_TIMEOUT):
        """Searches for a specific star in the catalogue.

        Parameters
        ----------
        code : `str`
            Unique source identifier of the star.
        coord : `str`, `astropy.coordinates.SkyCoord`
            Target coordinate to search. It may be specified as a string, in which
            case it is resolved using online services or as the appropriate astropy SkyCoord object.
            ICRS coordinates may also be entered as a string.
        radius : `number`
            Radius of the circular region to query.

        timeout : `number`, optional
            HTTP request timeout in seconds. Default: 60 s.

        Returns
        -------
        catalogue : `astroquery.utils.commons.TableList`
            Query result with catalogue information about the star.

        Raises
        ------
        ValueError
            Raised when ``code`` or (``coord``, ``radius``) are not provided.

        Notes
        -----
        This function must be called in one of the following ways:

            - Using ``code`` if the unique id of the star is known
            - Using ``coord`` **and** ``radius`` if the catalogue position is known.

            If both alternatives are provided, only the first is used.
        """
        if code is not None:
            kwargs = {self.code: code}
            catalogue, self._last_vizier_server = query_vizier_servers(
                Vizier, 'query_constraints', self.cat_path,
                dict(columns=['**'], timeout=timeout), kwargs,
                automatic=True)
        elif coord is not None:
            catalogue = self.search_region(coord=coord, radius=radius, timeout=timeout)
        else:
            raise ValueError('At least a code or coord should be given as input')
        # TODO(Implement choice star if necessary)
        return catalogue

    def search_region(self, coord, radius=None, width=None, height=None, columns=None,
                      row_limit=10_000_000, timeout=REGION_QUERY_TIMEOUT, **kwargs):
        """Searches the catalogue around a sky position.

        Parameters
        ----------
        coord : `str`, `astropy.coordinates.SkyCoord`
            Target around which to search. It may be specified as a string, in which
            case it is resolved using online services or as the appropriate astropy SkyCoord object.
            ICRS coordinates may also be entered as a string.
        radius : `number`
            Radius of the circular region to query.
        width : `number`
            Width of the square or rectangular region to query.
        height : `number`
            When set in addition to ``width``, the queried region becomes
            rectangular, with the specified ``width`` and ``height``.
        columns : `list`
            List of strings with the keywords to fetch from the catalogue.
            If ``columns=None`` it will download all the columns.
            If ``columns="simple"`` it will download only the columns for
            the code, epoch and astrometric parameters.
        row_limit : `int`
            Maximum number of rows that will be fetched from the result
            (set to -1 for unlimited). Default: ``row_limit=10_000_000``.
        timeout : `number`
            HTTP request timeout in seconds. Default: 120 s.
        **kwargs
            Additional keyword arguments passed to `astroquery.vizier.Vizier`.

        Returns
        -------
        catalogue : `astroquery.utils.commons.TableList`
            Query result with catalogue information about the stars.
        """
        if columns == 'simple':
            columns = self.get_simple_columns()
        elif columns is None:
            columns = ['**']
        catalogue, self._last_vizier_server = query_vizier_servers(
            Vizier, 'query_region', self.cat_path,
            dict(columns=columns, row_limit=row_limit, timeout=timeout, **kwargs),
            dict(coordinates=coord, radius=radius, width=width, height=height),
            automatic=True)
        return catalogue

    def __repr__(self):
        """Returns the object representation."""
        return self.__str__()

    def __str__(self):
        """Returns the printable catalogue description."""
        return f'<VizierCatalogue: {self.name} defined in https://vizier.cds.unistra.fr/viz-bin/VizieR-3?-source={self.cat_path}>'


class TAPCatalogue(Catalogue):
    """Catalogue served through TAP using ADQL and the shared HTTP timeouts."""

    _tap_query_options = {}
    _reject_overflow = False

    def __init__(self, tap_url, language=None, service='TAP', **kwargs):
        """Initialize a TAP catalogue without changing global client settings.

        Parameters
        ----------
        tap_url : `str`, optional
            URL of the TAP service.
        language : `str`, optional
            Query language passed to the TAP service.
        service : `str`, optional
            Service label used in reports and provenance metadata.
        **kwargs
            Catalogue metadata passed to `Catalogue`.
        """
        self.tap_url = tap_url
        self.language = language
        self.service = service
        super().__init__(**kwargs)

    @property
    def _catalogue_service(self):
        return self.service

    def _query_filters(self):
        """Additional restrictions for regional queries; IDs are queried directly."""
        return []

    def _region_filter(self, coord, radius, width, height):
        ra_deg = self._format_float(coord.ra.deg)
        dec_deg = self._format_float(coord.dec.deg)
        if radius is not None:
            radius_deg = self._format_float(u.Quantity(radius).to_value(u.deg))
            return (f"1=CONTAINS(POINT('ICRS', {self.ra}, {self.dec}), "
                    f"CIRCLE('ICRS', {ra_deg}, {dec_deg}, {radius_deg}))")
        if width is not None:
            width_deg = self._format_float(u.Quantity(width).to_value(u.deg))
            height_deg = self._format_float(u.Quantity(height if height is not None else width).to_value(u.deg))
            return (f"1=CONTAINS(POINT('ICRS', {self.ra}, {self.dec}), "
                    f"BOX('ICRS', {ra_deg}, {dec_deg}, {width_deg}, {height_deg}))")
        raise ValueError('At least a radius or width should be given as input')

    @staticmethod
    def _format_value(value):
        """Formats a value for use in a TAP query."""
        text = str(value).strip()
        if text.isdigit():
            return text
        return "'{}'".format(text.replace("'", "''"))

    def _run_query(self, query, timeout=STAR_QUERY_TIMEOUT):
        """Runs a TAP query and returns the resulting table."""
        with _TimeoutSession(timeout) as session:
            tap = pyvo.dal.TAPService(self.tap_url, session=session)
            options = dict(self._tap_query_options)
            if self.language is not None:
                options['language'] = self.language
            result = tap.run_sync(query, **options)
            if self._reject_overflow and str(result.query_status).upper() == 'OVERFLOW':
                raise RuntimeError(f'{self.name} query was truncated by {self.tap_url}; '
                                   'use a smaller region or more prediction divisions.')
            table = result.to_table()
            table.meta.update(catalogue=self.name, service=self._catalogue_service,
                              table=self.cat_path, tap_url=self.tap_url)
            return table

    @staticmethod
    def _format_float(value):
        """Formats a floating-point value for use in ADQL."""
        return f'{float(value):.16f}'

    def _format_columns(self, columns):
        """Formats selected columns for a TAP SELECT clause."""
        if columns == 'simple':
            columns = self.get_simple_columns()
        if columns is None:
            return '*'
        return ', '.join(dict.fromkeys(columns))

    def _format_column_filters(self, column_filters):
        """Formats column filters for a TAP WHERE clause."""
        if not column_filters:
            return []
        filters = []
        for column, expression in column_filters.items():
            filters.append(f'{column} {str(expression).strip()}')
        return filters

    def search_star(self, code=None, coord=None, radius=None, *, timeout=STAR_QUERY_TIMEOUT):
        """Searches for a specific star in the TAP catalogue.

        Parameters
        ----------
        code : `str`
            Unique source identifier of the star.
        coord : `str`, `astropy.coordinates.SkyCoord`
            Target coordinate used when searching by sky position.
        radius : `astropy.units.Quantity`, optional
            Radius of the circular region to query when ``coord`` is used.

        timeout : `number`, optional
            HTTP request timeout in seconds, for both ID and coordinate searches.
            Default: 60 s.

        Returns
        -------
        catalogue : `list`
            Empty list when no source is found, or a list containing one table.
        """
        if code is not None:
            query = f'SELECT * FROM {self.cat_path} WHERE {self.code} = {self._format_value(code)}'
            catalogue = self._run_query(query, timeout=timeout)
        elif coord is not None:
            catalogue = self.search_region(coord=coord, radius=radius, timeout=timeout)
        else:
            raise ValueError('At least a code or coord should be given as input')
        if isinstance(catalogue, list):
            return catalogue
        return [] if len(catalogue) == 0 else [catalogue]

    def search_region(self, coord, radius=None, width=None, height=None, columns=None,
                      row_limit=10_000_000, timeout=REGION_QUERY_TIMEOUT, column_filters=None, **kwargs):
        """Searches the TAP catalogue around a sky position.

        Parameters
        ----------
        coord : `str`, `astropy.coordinates.SkyCoord`
            Target around which to search.
        radius : `astropy.units.Quantity`, optional
            Radius of the circular region to query.
        width : `astropy.units.Quantity`, optional
            Width of the rectangular region to query.
        height : `astropy.units.Quantity`, optional
            Height of the rectangular region to query. If omitted, ``width`` is
            used for both dimensions.
        columns : `list`, `str`, optional
            Columns to retrieve. Use ``'simple'`` for the minimum SORA columns.
        row_limit : `int`, optional
            Maximum number of rows to fetch. Non-positive values remove the
            ``TOP`` clause.
        timeout : `number`, optional
            HTTP request timeout in seconds, applied to PyVO requests.
            Default: 120 s.
        column_filters : `dict`, optional
            Additional ADQL filter expressions keyed by column name.
        **kwargs
            Accepted for API compatibility with VizieR catalogues.

        Returns
        -------
        catalogue : `list`
            Empty list when no source is found, or a list containing one table.
        """
        del kwargs

        if not isinstance(coord, SkyCoord):
            coord = SkyCoord(coord, unit=('hourangle', 'deg'))
        coord = coord.icrs
        region_filter = self._region_filter(coord, radius, width, height)
        query_filters = [region_filter] + self._query_filters()
        query_filters.extend(self._format_column_filters(column_filters))
        top = f'TOP {int(row_limit)} ' if row_limit and row_limit > 0 else ''
        query = f"SELECT {top}{self._format_columns(columns)} FROM {self.cat_path} WHERE {' AND '.join(query_filters)}"
        catalogue = self._run_query(query, timeout=timeout)
        return [] if len(catalogue) == 0 else [catalogue]

    def __repr__(self):
        """Returns the object representation."""
        return self.__str__()

    def __str__(self):
        """Returns the printable catalogue description."""
        return f'<{type(self).__name__}: {self.name} defined in {self.tap_url} ({self.cat_path})>'


class LineaGaiaCatalogue(TAPCatalogue):
    """Gaia catalogue served by LIneA, preserving its existing API and defaults."""

    # Older pickles have no instance-level service attribute.
    service = 'LIneA TAP'

    def __init__(self, tap_url='https://userquery.linea.org.br/tap', language=None, **kwargs):
        super().__init__(tap_url=tap_url, language=language, service='LIneA TAP', **kwargs)


class GaiaDR4ESACatalogue(TAPCatalogue):
    """Standard Gaia DR4 astrometry from ESA; nonlinear models are unsupported."""

    _tap_query_options = {'maxrec': 10_000_000}
    _reject_overflow = True
    _solution_types = (31, 63, 95)
    _origins = ('all_source_astrometry', 'gaia_source_environment', 'crowded_field_source')

    def __init__(self, tap_url='https://gea.esac.esa.int/tap-server/tap', language=None, **kwargs):
        kwargs.setdefault('epoch_scale', 'tcb')
        super().__init__(tap_url=tap_url, language=language, service='Gaia ESA TAP', **kwargs)

    def _query_filters(self):
        origins = ', '.join(self._format_value(origin) for origin in self._origins)
        return ['astrometric_params IN (31, 63, 95)',
                f'astrometry_origin IN ({origins})',
                'ra IS NOT NULL', 'dec IS NOT NULL', 'parallax IS NOT NULL',
                'pmra IS NOT NULL', 'pmdec IS NOT NULL', 'ref_epoch IS NOT NULL']

    def _region_filter(self, coord, radius, width, height):
        region = super()._region_filter(coord, radius, width, height)
        if radius is None and width is not None:
            # An enclosing cone enables spatial indexing at ESA; BOX keeps the exact selection.
            bound = (u.Quantity(width) + u.Quantity(height if height is not None else width)) / 2
            if bound < 180 * u.deg:
                cone = super()._region_filter(coord, bound, None, None)
                return f'{cone} AND {region}'
        return region

    def get_simple_columns(self):
        return list(dict.fromkeys(super().get_simple_columns() + [
            'astrometric_params', 'astrometry_origin', 'unreliable_astrometry',
            'unreliable_g_photometry', 'ruwe']))

    def search_star(self, code=None, coord=None, radius=None, *, timeout=STAR_QUERY_TIMEOUT):
        if code is not None:
            text = str(code).strip()
            if not text.isascii() or not text.isdigit():
                raise ValueError('Gaia DR4 source_id must be an integer or a string of digits, not a float')
            code = text
        return super().search_star(code=code, coord=coord, radius=radius, timeout=timeout)

    def search_region(self, coord, radius=None, width=None, height=None, columns=None,
                      row_limit=10_000_000, timeout=REGION_QUERY_TIMEOUT, column_filters=None, **kwargs):
        tables = super().search_region(coord, radius=radius, width=width, height=height,
                                       columns=columns, row_limit=row_limit, timeout=timeout,
                                       column_filters=column_filters, **kwargs)
        if tables and row_limit and row_limit > 0 and len(tables[0]) >= row_limit:
            warnings.warn('Gaia DR4 query reached row_limit; use a smaller region or more prediction divisions.')
        return tables

    def parse_catalogue(self, table):
        for column in ('astrometric_params', 'astrometry_origin', self.ra, self.dec,
                       self.parallax, self.pmra, self.pmdec, self.epoch):
            if column not in table.colnames:
                raise ValueError(f'Gaia DR4 astrometry requires column {column!r}')
        solutions = np.ma.asarray(table['astrometric_params'])
        origins = np.ma.asarray(table['astrometry_origin'])
        supported = (np.isin(solutions.data, self._solution_types)
                     & np.isin(origins.data, self._origins)
                     & ~np.ma.getmaskarray(solutions) & ~np.ma.getmaskarray(origins))
        if not np.all(supported):
            raise ValueError('Unsupported Gaia DR4 astrometry: only standard solutions '
                             '(astrometric_params 31, 63 or 95) are supported; '
                             'incomplete, acceleration and orbital solutions are excluded.')
        for column in (self.ra, self.dec, self.parallax, self.pmra, self.pmdec, self.epoch):
            if not np.all(np.isfinite(self._as_array(table, column))):
                raise ValueError(f'Gaia DR4 astrometry contains missing or invalid {column!r}')
        if self.rad_vel not in table.colnames:
            table = table.copy(copy_data=False)
            table[self.rad_vel] = np.full(len(table), np.nan)
        for flag in ('unreliable_astrometry', 'unreliable_g_photometry'):
            if flag in table.colnames and np.any(np.ma.filled(table[flag], False)):
                warnings.warn(f'Gaia DR4 flags {flag}; inspect the catalogue quality indicators.')
        return super().parse_catalogue(table)


def is_timeout_error(exc):
    """Returns True when an exception indicates a timeout condition."""
    if isinstance(exc, (requests.exceptions.Timeout, TimeoutError)):
        return True
    text = str(exc).lower()
    return 'timed out' in text or 'timeout' in text


def should_fallback_to_gaiadr3(catalogue, exc):
    """Returns True when a LIneA TAP query should fall back to VizieR Gaia DR3."""
    return (isinstance(catalogue, LineaGaiaCatalogue)
            and catalogue.name == 'GaiaDR3' and is_timeout_error(exc))



gaiadr2 = VizierCatalogue(name='GaiaDR2', cat_path='I/345/gaia2', code='Source', ra='RA_ICRS', dec='DE_ICRS',
                          pmra='pmRA', pmdec='pmDE', epoch='Epoch', parallax='Plx', rad_vel='RV', band={'G': 'Gmag'},
                          errors=['e_RA_ICRS', 'e_DE_ICRS', 'e_pmRA', 'e_pmDE', 'e_Plx', 'e_RV'],
                          correlations={('ra', 'dec'): 'RADEcor', ('ra', 'parallax'): 'RAPlxcor',
                                        ('ra', 'pmra'): 'RApmRAcor', ('ra', 'pmdec'): 'RApmDEcor',
                                        ('dec', 'parallax'): 'DEPlxcor', ('dec', 'pmra'): 'DEpmRAcor',
                                        ('dec', 'pmdec'): 'DEpmDEcor', ('parallax', 'pmra'): 'PlxpmRAcor',
                                        ('parallax', 'pmdec'): 'PlxpmDEcor', ('pmra', 'pmdec'): 'pmRApmDEcor'},
                          ruwe='RUWE', duplicated_source='Dup')

gaiaedr3 = VizierCatalogue(name='GaiaEDR3', cat_path='I/350/gaiaedr3', code='Source', ra='RA_ICRS', dec='DE_ICRS',
                           pmra='pmRA', pmdec='pmDE', epoch='Epoch', parallax='Plx', rad_vel='RVDR2', band={'G': 'Gmag'},
                           errors=['e_RA_ICRS', 'e_DE_ICRS', 'e_pmRA', 'e_pmDE', 'e_Plx', 'e_RVDR2'],
                           correlations={('ra', 'dec'): 'RADEcor', ('ra', 'parallax'): 'RAPlxcor',
                                         ('ra', 'pmra'): 'RApmRAcor', ('ra', 'pmdec'): 'RApmDEcor',
                                         ('dec', 'parallax'): 'DEPlxcor', ('dec', 'pmra'): 'DEpmRAcor',
                                         ('dec', 'pmdec'): 'DEpmDEcor', ('parallax', 'pmra'): 'PlxpmRAcor',
                                         ('parallax', 'pmdec'): 'PlxpmDEcor', ('pmra', 'pmdec'): 'pmRApmDEcor'},
                           ruwe='RUWE', duplicated_source='Dup')

epoch = Time('J2016.0', scale='tdb')
gaiadr3 = VizierCatalogue(name='GaiaDR3', cat_path='I/355/gaiadr3', code='Source', ra='RA_ICRS', dec='DE_ICRS',
                          pmra='pmRA', pmdec='pmDE', epoch=epoch, parallax='Plx', rad_vel='RV', band={'G': 'Gmag'},
                          errors=['e_RA_ICRS', 'e_DE_ICRS', 'e_pmRA', 'e_pmDE', 'e_Plx', 'e_RV'],
                          correlations={('ra', 'dec'): 'RADEcor', ('ra', 'parallax'): 'RAPlxcor',
                                        ('ra', 'pmra'): 'RApmRAcor', ('ra', 'pmdec'): 'RApmDEcor',
                                        ('dec', 'parallax'): 'DEPlxcor', ('dec', 'pmra'): 'DEpmRAcor',
                                        ('dec', 'pmdec'): 'DEpmDEcor', ('parallax', 'pmra'): 'PlxpmRAcor',
                                        ('parallax', 'pmdec'): 'PlxpmDEcor', ('pmra', 'pmdec'): 'pmRApmDEcor'},
                          ruwe='RUWE', duplicated_source='Dup')

gaiadr3_linea = LineaGaiaCatalogue(name='GaiaDR3', cat_path='gaia_dr3.source', code='source_id', ra='ra', dec='dec',
                              pmra='pmra', pmdec='pmdec', epoch='ref_epoch', parallax='parallax',
                              rad_vel='radial_velocity',
                              band={'G': 'phot_g_mean_mag'},
                              errors=['ra_error', 'dec_error', 'pmra_error', 'pmdec_error',
                                      'parallax_error', 'radial_velocity_error'],
                              correlations={('ra', 'dec'): 'ra_dec_corr', ('ra', 'parallax'): 'ra_parallax_corr',
                                            ('ra', 'pmra'): 'ra_pmra_corr', ('ra', 'pmdec'): 'ra_pmdec_corr',
                                            ('dec', 'parallax'): 'dec_parallax_corr',
                                            ('dec', 'pmra'): 'dec_pmra_corr', ('dec', 'pmdec'): 'dec_pmdec_corr',
                                            ('parallax', 'pmra'): 'parallax_pmra_corr',
                                            ('parallax', 'pmdec'): 'parallax_pmdec_corr',
                                            ('pmra', 'pmdec'): 'pmra_pmdec_corr'},
                              ruwe='ruwe', duplicated_source='duplicated_source')

gaiadr4_esa = GaiaDR4ESACatalogue(
    name='GaiaDR4', cat_path='gaiadr4.gaia_source', code='source_id', ra='ra', dec='dec',
    pmra='pmra', pmdec='pmdec', epoch='ref_epoch', epoch_scale='tcb', parallax='parallax',
    rad_vel='radial_velocity', band={'G': 'phot_g_mean_mag'},
    errors=['ra_error', 'dec_error', 'pmra_error', 'pmdec_error', 'parallax_error', 'radial_velocity_error'],
    correlations=dict(gaiadr3_linea.correlations), ruwe='ruwe')

epoch_ubsc = Time('J1991.25', scale='tdb')
ubsc = VizierCatalogue(name='UBSC', cat_path='J/AJ/164/36/table2', code='HIP', ra='RA_ICRS', dec='DE_ICRS',
                       pmra='pmRA', pmdec='pmDE', epoch=epoch_ubsc, parallax='plx', band={'Hp': 'Hpmag'},
                       errors=['e_RA_ICRS', 'e_DE_ICRS', 'e_pmRA', 'e_pmDE', 'e_plx', None])

allowed_catalogues = SelectDefault(instance=Catalogue,
                                   defaults={'gaiadr3_linea': gaiadr3_linea, 
                                             'gaiadr2': gaiadr2, 
                                             'gaiaedr3': gaiaedr3,
                                             'gaiadr3': gaiadr3, 
                                             'gaiadr4_esa': gaiadr4_esa,
                                             'ubsc': ubsc})
