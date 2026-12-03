sora.star
---------

The Star Class
==============
.. autoclass:: sora.Star
   :members:

The Star Catalogue
=======================
.. autoclass:: sora.star.catalog.VizierCatalogue
   :members: search_star, search_region, parse_catalogue

VizieR server order
==================

All ``VizierCatalogue`` instances, including Gaia DR2, EDR3 and DR3, use
the server order defined in ``sora.star.catalog.VIZIER_SERVERS``::

    VIZIER_SERVERS = (
        "vizier.cfa.harvard.edu",
        "vizier.cds.unistra.fr",
    )

With ``catalogue='gaiadr3_linea'``, Gaia DR3 uses LIneA TAP first. A timeout
triggers a VizieR query for the same release using this server order.
The auxiliary NOMAD photometry query uses the same order, independently
of whether LIneA succeeds. No server-selection parameter or enabling flag
is needed::

    from sora import Star

    star = Star(code='4101780702167747840', catalogue='gaiadr3_linea')

Use ``catalogue='gaiadr3'`` to query VizieR directly. ``prediction()`` uses
the same server order for all ``VizierCatalogue`` instances and does not
query NOMAD. In ``Star``, ``nomad=False`` disables the additional NOMAD query.
Switching VizieR servers preserves the requested catalogue and table.

A service failure emits a warning before the next host is tried, even when
verbose output is disabled: connection failures, timeouts,
HTTP 404/408/429 and HTTP 5xx. Empty results do not cause a server switch.
Parsing errors and other HTTP errors end the search immediately. If neither
server succeeds, the error identifies the hosts attempted and their errors.

Reorder VIZIER_SERVERS to change priority without changing query logic.
No other mirrors are contacted. The responding host is recorded in table
metadata. Auxiliary queries through ``sora.star.utils.search_star`` use
this order only for NOMAD; other auxiliary catalogues, including
Bailer-Jones, retain Astroquery's configured server.

Catalogue request timeouts
=========================

Timeouts are defined in ``sora.star.catalog``: ``STAR_QUERY_TIMEOUT = 60``
seconds for individual stars (by ID or coordinates) and auxiliary magnitude
queries, and ``REGION_QUERY_TIMEOUT = 120`` seconds for regional searches,
including ``prediction()``. Both VizieR and LIneA use these defaults.
Direct ``search_star()`` and ``search_region()`` calls may supply ``timeout``.

LIneA applies the timeout to the HTTP requests made by PyVO. A timeout still
triggers the existing Gaia DR3 fallback to VizieR. These are per-request
connection/read timeouts, not a deadline for the complete operation: multiple
requests, search radii and servers may increase the total duration.

Complementary functions
=======================
.. automodule:: sora.star.utils
   :members:
