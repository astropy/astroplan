# Licensed under a 3-clause BSD style license - see LICENSE.rst
"""
Observatory locations for tests, so that tests don't need the network.

`~astroplan.Observer.at_site` and `~astropy.coordinates.EarthLocation.of_site`
download astropy's site registry (``sites.json``) the first time they are
used. These values are copied from that registry, so the locations are
identical. Tests of ``at_site`` itself belong under
``@pytest.mark.remote_data``.
"""
import astropy.units as u
from astropy.coordinates import EarthLocation

from ..observer import Observer

__all__ = ['site_location', 'site_observer']

# longitude [deg], latitude [deg], elevation [m], as in astropy's sites.json
_SITES = {
    'APO': (254.17999999999998, 32.78, 2798),
    'Keck': (204.52166666666668, 19.828333333333333, 4160),
    'LCO': (289.29833333333335, -29.003333333333334, 2282),
    'Subaru': (204.5238888888889, 19.825555555555557, 4139),
}


def site_location(name):
    """`~astropy.coordinates.EarthLocation` of the site ``name``."""
    longitude, latitude, elevation = _SITES[name]
    return EarthLocation.from_geodetic(longitude*u.deg, latitude*u.deg,
                                       elevation*u.m)


def site_observer(name, **kwargs):
    """
    `~astroplan.Observer` at the site ``name``, like
    ``Observer.at_site(name, **kwargs)`` but without the network.
    """
    kwargs.setdefault('name', name)
    return Observer(location=site_location(name), **kwargs)
