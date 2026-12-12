# Licensed under a 3-clause BSD style license - see LICENSE.rst

# Standard library
import datetime

# Third-party
import astropy.units as u
import numpy as np
import pytest
import zoneinfo
from astropy.coordinates import (EarthLocation, Latitude, Longitude, SkyCoord,
                                 AltAz, Angle, FK5, HADec, TETE, get_body,
                                 solar_system_ephemeris)
from astropy.tests.helper import assert_quantity_allclose
from astropy.time import Time
from astropy.utils.exceptions import AstropyDeprecationWarning
from numpy.testing import assert_allclose

# Package
from astroplan.observer import Observer
from astroplan.tests.sites import site_location, site_observer
from astroplan.target import FixedTarget, AltAzTarget, MoonFlag, SunFlag
from astroplan.exceptions import TargetAlwaysUpWarning, TargetNeverUpWarning


def test_Observer_constructor_location():
    """
    Show that location defined by latitude/longitude/elevation is parsed
    identically to passing in an `~astropy.coordinates.EarthLocation` directly.
    """

    lat = '+19:00:00'
    lon = '-155:00:00'
    elevation = 0.0 * u.m
    location = EarthLocation.from_geodetic(lon, lat, elevation)

    environment_kwargs = dict(pressure=1*u.bar, relative_humidity=0.1,
                              temperature=10*u.deg_C)

    obs1 = Observer(name='Observatory',
                    latitude=lat,
                    longitude=lon,
                    elevation=elevation,
                    **environment_kwargs)

    obs2 = Observer(name='Observatory',
                    location=location,
                    **environment_kwargs)

    assert obs1.location == obs2.location, ('using latitude/longitude/'
                                            'elevation keywords gave a '
                                            'different answer from passing in '
                                            'an EarthLocation directly')


def test_Observer_altaz():
    """
    Check that the altitude/azimuth computed by `Observer.altaz` is similar
    to the result from PyEphem when pressure = 0 (no atmosphere) for Vega at
    2000-01-01 12:00:00 UTC.
    """
    # Define the test case
    latitude = '00:00:00'
    longitude = '00:00:00'
    elevation = 0*u.m
    pressure = 0*u.bar  # no atmosphere
    time = Time('2000-01-01 12:00:00')
    vega_coords = SkyCoord('18h36m56.33635s', '+38d47m01.2802s')

    # Calculate altitude/azimuth with astroplan
    location = EarthLocation.from_geodetic(longitude, latitude, elevation)
    astroplan_obs = Observer(name='Observatory', location=location,
                             pressure=pressure)
    astroplan_vega = FixedTarget(vega_coords)
    altaz = astroplan_obs.altaz(time, astroplan_vega)
    astroplan_altitude = altaz.alt
    astroplan_azimuth = altaz.az

    # Calculate altitude/azimuth with PyEphem, like so with print_pyephem_altaz
    pyephem_altitude = Latitude('51.198848716510874 deg')
    pyephem_azimuth = Longitude('358.4676707379987 deg')

    # Assert that altitudes/azimuths are within 30 arcsec - this is a wide
    # tolerance because the IERS tables used by astroplan may offset astroplan's
    # positions due to leap seconds.
    tolerance = (30*u.arcsec).to('deg').value
    assert_allclose(pyephem_altitude.value, astroplan_altitude.value,
                    atol=tolerance)
    assert_allclose(pyephem_azimuth.value, astroplan_azimuth.value,
                    atol=tolerance)

    # Check that alt/az without target returns AltAz frame
    from astropy.coordinates import AltAz
    assert isinstance(astroplan_obs.altaz(time), AltAz)


def test_altaz_multiple_targets():
    vega = SkyCoord(279.23473479*u.deg, 38.78368896*u.deg)
    capella = SkyCoord(79.17232794*u.deg, 45.99799147*u.deg)
    sirius = SkyCoord(101.28715533*u.deg, -16.71611586*u.deg)
    targets = [vega, capella, sirius]

    location = EarthLocation(10*u.deg, 45*u.deg, 0*u.m)

    times = Time('1995-06-21 00:00:00') + np.linspace(0, 1, 5)*u.day

    obs = Observer(location=location)
    transformed_coords = obs.altaz(times, targets, grid_times_targets=True)
    altitudes = transformed_coords.alt

    # Double check by doing one star the normal way with astropy
    vega_altaz = vega.transform_to(AltAz(location=location, obstime=times))
    vega_alt = vega_altaz.alt
    sirius_altaz = sirius.transform_to(AltAz(location=location, obstime=times))
    sirius_alt = sirius_altaz.alt
    assert all(vega_alt == altitudes[0, :])
    assert all(sirius_alt == altitudes[2, :])

    # check that a single element target list works:
    single_target_list = [vega]
    vega_list_alt = obs.altaz(times, single_target_list).alt
    assert np.all(vega_list_alt == vega_alt)

    # check that output elements are the proper lengths and types
    assert isinstance(vega_list_alt, Latitude)
    assert len(vega_list_alt) == len(times)

    # Check for single time
    single_time = times[0]
    vega_single_time = obs.altaz(single_time, single_target_list).alt
    assert vega_single_time[0] == vega_alt[0]

    # Check single target input without list
    vega_no_list = obs.altaz(times, vega).alt
    assert all(vega_no_list == vega_alt)

    # Check FixedTarget for single target
    vega_FixedTarget = FixedTarget(coord=vega, name='Vega')
    vega_FixedTarget_alt = obs.altaz(times, vega_FixedTarget).alt
    assert all(vega_FixedTarget_alt == vega_alt)

    # Check for vector FixedTarget
    vega_FixedTarget = FixedTarget(coord=vega, name='Vega')
    capella_FixedTarget = FixedTarget(coord=capella, name='Capella')
    sirius_FixedTarget = FixedTarget(coord=sirius, name='Sirius')
    ft_list = [vega_FixedTarget, capella_FixedTarget, sirius_FixedTarget]
    ft_vector_alt = obs.altaz(times[:, np.newaxis], ft_list).T.alt
    assert all(ft_vector_alt[0, :] == vega_alt)
    assert all(ft_vector_alt[2, :] == sirius_alt)


def test_altaz_scalar_time_grid_shape():
    location = EarthLocation.from_geodetic(10*u.deg, 45*u.deg, 0*u.m)
    observer = Observer(location=location)
    time = Time("2026-02-05T00:00:00", scale="utc")
    coords = SkyCoord([10, 20]*u.deg, [30, 40]*u.deg)
    fixed_targets = [FixedTarget(coord=coord) for coord in coords]

    for targets in (fixed_targets, coords):
        assert observer.altaz(time, targets, grid_times_targets=True).shape == (2, 1)

    horizontal = AltAzTarget(alt=30*u.deg, az=120*u.deg, location=location)
    assert observer.altaz(time, horizontal, grid_times_targets=True).shape == (1, 1)
    assert observer.altaz(
        time, [fixed_targets[0], horizontal], grid_times_targets=True
    ).shape == (2, 1)


def test_altaz_roundtrip_for_altaztarget():
    location = EarthLocation.from_geodetic(10*u.deg, 45*u.deg, 0*u.m)
    observer = Observer(location=location)

    t = Time("2026-01-01T00:00:00", scale="utc")
    alt = 42*u.deg
    az = 123*u.deg

    target = AltAzTarget(alt=alt, az=az, location=location, name="horiz")

    # If AltAzTarget evaluates to ICRS at time t, transforming back to AltAz at t
    # should recover the original horizontal direction (within numerical tolerance).
    a = observer.altaz(t, target)

    assert np.allclose(a.alt.to_value(u.deg), alt.to_value(u.deg), atol=1e-10)
    assert np.allclose(a.az.wrap_at(360*u.deg).to_value(u.deg),
                       az.to_value(u.deg), atol=1e-10)


def test_altaz_accepts_altaztarget():
    location = EarthLocation.from_geodetic(10*u.deg, 45*u.deg, 0*u.m)
    obs = Observer(location=location)
    target = AltAzTarget(alt=60*u.deg, az=180*u.deg, location=location, name="horiz")

    # Vector time, no grid
    t0 = Time("2026-02-05T00:00:00", scale="utc")
    times = t0 + np.arange(5) * u.hour
    altaz = obs.altaz(times, target)
    assert altaz.alt.shape == times.shape
    assert altaz.az.shape == times.shape
    # AltAzTarget evaluates to ICRS at time t, transforming back to AltAz at t
    # should recover the original horizontal direction (within numerical tolerance).
    assert np.allclose(altaz.alt.to_value(u.deg), 60.0)
    assert np.allclose(altaz.az.to_value(u.deg), 180.0)

    # Vector time, grid
    altaz_grid = obs.altaz(times, target, grid_times_targets=True)
    assert altaz_grid.alt.shape == (1, len(times))
    assert altaz_grid.az.shape == (1, len(times))
    assert np.allclose(altaz_grid.alt[0].to_value(u.deg), 60.0)
    assert np.allclose(altaz_grid.az[0].to_value(u.deg), 180.0)

    # Vector time, grid, multiple targets
    targets = [
        AltAzTarget(alt=60*u.deg, az=180*u.deg, location=location, name="h1"),
        AltAzTarget(alt=45*u.deg, az=90*u.deg, location=location, name="h2"),
        AltAzTarget(alt=35*u.deg, az=10*u.deg, location=location, name="h3"),
    ]
    altaz_grid = obs.altaz(times, targets, grid_times_targets=True)
    assert altaz_grid.alt.shape == (len(targets), len(times))
    assert np.allclose(altaz_grid.alt[0].to_value(u.deg), 60.0)
    assert np.allclose(altaz_grid.alt[1].to_value(u.deg), 45.0)
    assert np.allclose(altaz_grid.alt[2].to_value(u.deg), 35.0)


def test_rise_set_transit_nearest_vector():
    vega = SkyCoord(279.23473479*u.deg, 38.78368896*u.deg)
    mira = SkyCoord(34.83663376*u.deg, -2.97763767*u.deg)
    sirius = SkyCoord(101.28715533*u.deg, -16.71611586*u.deg)
    polaris = SkyCoord(37.95456067*u.degree, 89.26410897*u.degree)
    sc_list = [vega, mira, sirius, polaris]

    location = EarthLocation(10*u.deg, 45*u.deg, 0*u.m)
    time = Time('2022-06-21 00:00:00')

    obs = Observer(location=location)

    with pytest.warns(TargetAlwaysUpWarning):
        rise_vector = obs.target_rise_time(time, sc_list)
        polaris_rise = obs.target_rise_time(time, polaris)

    vega_rise = obs.target_rise_time(time, vega)
    mira_rise = obs.target_rise_time(time, mira)
    sirius_rise = obs.target_rise_time(time, sirius)

    assert rise_vector[0] == vega_rise
    assert rise_vector[1] == mira_rise
    assert rise_vector[2] == sirius_rise
    assert rise_vector[3].value.mask and polaris_rise.value.mask

    with pytest.warns(TargetAlwaysUpWarning):
        set_vector = obs.target_set_time(time, sc_list)
        polaris_set = obs.target_set_time(time, polaris)

    vega_set = obs.target_set_time(time, vega)
    mira_set = obs.target_set_time(time, mira)
    sirius_set = obs.target_set_time(time, sirius)

    assert set_vector[0] == vega_set
    assert set_vector[1] == mira_set
    assert set_vector[2] == sirius_set
    assert set_vector[3].value.mask and polaris_set.value.mask

    transit_vector = obs.target_meridian_transit_time(time, sc_list)
    vega_trans = obs.target_meridian_transit_time(time, vega)
    mira_trans = obs.target_meridian_transit_time(time, mira)
    sirius_trans = obs.target_meridian_transit_time(time, sirius)
    polaris_trans = obs.target_meridian_transit_time(time, polaris)

    assert transit_vector[0] == vega_trans
    assert transit_vector[1] == mira_trans
    assert transit_vector[2] == sirius_trans
    assert transit_vector[3] == polaris_trans


def print_pyephem_altaz(latitude, longitude, elevation, time, pressure,
                        target_coords):
    """
    Run PyEphem to compute the altitude/azimuth of a target at specified time
    and observatory, for comparison with astroplan calucation tested in
    `test_Observer_altaz`.
    """
    import ephem
    pyephem_obs = ephem.Observer()
    pyephem_obs.lat = latitude
    pyephem_obs.lon = longitude
    pyephem_obs.elevation = elevation
    pyephem_obs.date = time.datetime
    pyephem_obs.pressure = pressure
    pyephem_target = ephem.FixedBody()
    pyephem_target._ra = ephem.degrees(target_coords.ra.radian)
    pyephem_target._dec = ephem.degrees(target_coords.dec.radian)
    pyephem_target.compute(pyephem_obs)
    pyephem_altitude = Latitude(np.degrees(pyephem_target.alt)*u.degree)
    pyephem_azimuth = Longitude(np.degrees(pyephem_target.az)*u.degree)
    print(pyephem_altitude, pyephem_azimuth)


def test_Observer_timezone_parser():
    lat = '+19:00:00'
    lon = '-155:00:00'
    elevation = 0.0 * u.m
    location = EarthLocation.from_geodetic(lon, lat, elevation)

    obs1 = Observer(name='Observatory', location=location,
                    timezone=zoneinfo.ZoneInfo('UTC'))
    obs2 = Observer(name='Observatory', location=location, timezone='UTC')
    obs3 = Observer(name='Observatory', location=location)

    assert obs1.timezone == obs2.timezone, ('Accept both strings to pass to '
                                            'the zoneinfo.ZoneInfo() constructor '
                                            'and instances of zoneinfo.ZoneInfo')

    assert obs2.timezone == obs3.timezone, ('Default timezone should be UTC')


def test_parallactic_angle():
    """
    Compare parallactic angles at IRTF with values computed from PyEphem's
    apparent topocentric hour angle and declination
    (see ``print_pyephem_parallactic_angle``).
    """
    lat = 19.826218*u.deg
    lon = -155.471999*u.deg
    elevation = 4160.0 * u.m
    location = EarthLocation.from_geodetic(lon, lat, elevation)
    obs = Observer(location=location)

    time = Time('2015-01-01 00:00:00')
    LST = time.sidereal_time('mean', longitude=lon)
    target1 = SkyCoord(LST - 3*u.hourangle, -30*u.degree)
    target2 = SkyCoord(LST - 19*u.hourangle, -30*u.degree)  # HA = -5h
    q1 = obs.parallactic_angle(time, target1)
    q2 = obs.parallactic_angle(time, target2)
    q12 = obs.parallactic_angle(time, [target1, target2])

    time_2026 = Time('2026-10-16 10:00:00')
    q3 = obs.parallactic_angle(time_2026, SkyCoord(90*u.deg, 80*u.deg))
    q4 = obs.parallactic_angle(time_2026, SkyCoord(0*u.deg, -30*u.deg))

    pyephem_q1 = 46.54238596266562*u.deg
    pyephem_q2 = -65.52085647825521*u.deg
    pyephem_q3 = -104.51765921139602*u.deg
    pyephem_q4 = 22.69727617097267*u.deg

    # PyEphem ignores UT1-UTC (-0.46 s in 2015), which is a few arcsec here
    assert_quantity_allclose(q1, pyephem_q1, atol=10*u.arcsec)
    assert_quantity_allclose(q2, pyephem_q2, atol=10*u.arcsec)
    assert_quantity_allclose(q3, pyephem_q3, atol=10*u.arcsec)
    assert_quantity_allclose(q4, pyephem_q4, atol=10*u.arcsec)

    assert q1 == q12[0]
    assert q2 == q12[1]


def test_parallactic_angle_frames():
    """
    The parallactic angle should not depend on the frame the target is given
    in, and should be consistent with the apparent HADec frame.
    """
    obs = site_observer('Subaru')
    time = Time('2026-10-16 10:00:00')
    target_icrs = SkyCoord(90*u.deg, 80*u.deg)
    target_fk5 = target_icrs.transform_to(FK5(equinox='J2030'))

    q_icrs = obs.parallactic_angle(time, target_icrs)
    q_fk5 = obs.parallactic_angle(time, target_fk5)
    assert_quantity_allclose(q_icrs, q_fk5, atol=1*u.arcsec)

    hadec = target_icrs.transform_to(HADec(location=obs.location, obstime=time))
    lat = obs.location.lat
    expected = np.arctan2(np.sin(hadec.ha),
                          np.tan(lat)*np.cos(hadec.dec) -
                          np.sin(hadec.dec)*np.cos(hadec.ha))
    assert_quantity_allclose(q_icrs, expected, atol=1*u.arcsec)

    # At this date and declination, ignoring precession is wrong by > 1 deg
    lst = time.sidereal_time('apparent', longitude=obs.location.lon)
    H = lst - target_icrs.ra
    naive = np.arctan2(np.sin(H),
                       np.tan(lat)*np.cos(target_icrs.dec) -
                       np.sin(target_icrs.dec)*np.cos(H))
    assert abs(q_icrs - naive) > 1*u.deg


def test_parallactic_angle_flags_and_grid():
    obs = site_observer('Subaru')
    time = Time('2026-10-16 10:00:00')

    moon = get_body('moon', time, location=obs.location)
    assert_quantity_allclose(obs.parallactic_angle(time, MoonFlag),
                             obs.parallactic_angle(time, moon))
    # SunFlag resolves to the topocentric sun (``get_body``), not ``get_sun``
    sun = get_body('sun', time, location=obs.location)
    assert_quantity_allclose(obs.parallactic_angle(time, SunFlag),
                             obs.parallactic_angle(time, sun))

    times = time + np.arange(3)*u.hour
    targets = [SkyCoord(0*u.deg, -30*u.deg), SkyCoord(90*u.deg, 20*u.deg)]
    q = obs.parallactic_angle(times, targets, grid_times_targets=True)
    assert q.shape == (2, 3)
    assert_quantity_allclose(q[1, 2], obs.parallactic_angle(times[2], targets[1]))


def test_parallactic_angle_kind_deprecated():
    obs = site_observer('Subaru')
    time = Time('2026-10-16 10:00:00')
    target = SkyCoord(0*u.deg, -30*u.deg)
    with pytest.warns(AstropyDeprecationWarning):
        q = obs.parallactic_angle(time, target, kind='mean')
    assert q == obs.parallactic_angle(time, target)


def print_pyephem_parallactic_angle():
    """
    Print the PyEphem reference values used in ``test_parallactic_angle``.

    These apply Meeus eqn (14.1) to PyEphem's apparent topocentric ``ha`` and
    ``dec``. PyEphem's own ``Body.parallactic_angle()`` is not used because it
    combines the apparent hour angle with the astrometric (J2000)
    declination, which is off by up to a few arcmin at current epochs.
    """
    import ephem
    lat = 19.826218*u.deg
    lon = -155.471999*u.deg
    obs = ephem.Observer()
    obs.lat = str(lat.value)
    obs.lon = str(lon.value)
    obs.elevation = 4160.0
    obs.pressure = 0

    def pyephem_q(time, ra, dec):
        obs.date = ephem.Date(time.utc.datetime)
        target = ephem.FixedBody()
        target._ra = ephem.degrees(ra.to_value(u.rad))
        target._dec = ephem.degrees(dec.to_value(u.rad))
        target.compute(obs)
        H, d = float(target.ha), float(target.dec)
        return np.arctan2(np.sin(H), np.tan(lat)*np.cos(d) -
                          np.sin(d)*np.cos(H)).to(u.deg)

    time = Time('2015-01-01 00:00:00')
    LST = time.sidereal_time('mean', longitude=lon)
    time_2026 = Time('2026-10-16 10:00:00')
    print(pyephem_q(time, LST - 3*u.hourangle, -30*u.deg),
          pyephem_q(time, LST - 19*u.hourangle, -30*u.deg),
          pyephem_q(time_2026, 90*u.deg, 80*u.deg),
          pyephem_q(time_2026, 0*u.deg, -30*u.deg))


def test_sunrise_sunset_equator():
    """
    Check that time of sunrise/set for an observer on the equator is
    consistent with PyEphem results (for no atmosphere/pressure=0)
    """
    lat = '00:00:00'
    lon = '00:00:00'
    elevation = 0.0 * u.m
    pressure = 0 * u.bar
    location = EarthLocation.from_geodetic(lon, lat, elevation)
    time = Time('2000-01-01 12:00:00')
    obs = Observer(location=location, pressure=pressure)
    astroplan_next_sunrise = obs.sun_rise_time(time, which='next').datetime
    astroplan_next_sunset = obs.sun_set_time(time, which='next').datetime

    astroplan_prev_sunrise = obs.sun_rise_time(time, which='previous').datetime
    astroplan_prev_sunset = obs.sun_set_time(time, which='previous').datetime

    # Run print_pyephem_sunrise_sunset() to compute analogous
    # result from PyEphem:
    pyephem_next_sunrise = datetime.datetime(2000, 1, 2, 6, 3, 39, 150790)
    pyephem_next_sunset = datetime.datetime(2000, 1, 1, 18, 3, 23, 676686)
    pyephem_prev_sunrise = datetime.datetime(2000, 1, 1, 6, 3, 10, 720052)
    pyephem_prev_sunset = datetime.datetime(1999, 12, 31, 18, 2, 55, 100786)

    # Typical difference in this example between PyEphem and astroplan
    # with an atmosphere is <2 min
    threshold_minutes = 2
    assert (abs(pyephem_next_sunrise - astroplan_next_sunrise) <
            datetime.timedelta(minutes=threshold_minutes))
    assert (abs(pyephem_next_sunset - astroplan_next_sunset) <
            datetime.timedelta(minutes=threshold_minutes))
    assert (abs(pyephem_prev_sunrise - astroplan_prev_sunrise) <
            datetime.timedelta(minutes=threshold_minutes))
    assert (abs(pyephem_prev_sunset - astroplan_prev_sunset) <
            datetime.timedelta(minutes=threshold_minutes))


def print_pyephem_sunrise_sunset():
    """
    To run:

    python -c 'from astroplan.tests.test_observer import print_pyephem_sunrise_sunset as f; f()'
    """
    lat = '00:00:00'
    lon = '00:00:00'
    elevation = 0.0 * u.m
    pressure = 0
    time = Time('2000-01-01 12:00:00')

    import ephem
    obs = ephem.Observer()
    obs.lat = lat
    obs.lon = lon
    obs.elevation = elevation
    obs.date = time.datetime
    obs.pressure = pressure
    next_sunrise = obs.next_rising(ephem.Sun(), use_center=True)
    next_sunset = obs.next_setting(ephem.Sun(), use_center=True)
    prev_sunrise = obs.previous_rising(ephem.Sun(), use_center=True)
    prev_sunset = obs.previous_setting(ephem.Sun(), use_center=True)

    print(list(map(repr, [next_sunrise.datetime(), next_sunset.datetime(),
                          prev_sunrise.datetime(), prev_sunset.datetime()])))


def test_vega_rise_set_equator():
    """
    Check that time of rise/set of Vega for an observer on the equator is
    consistent with PyEphem results (for no atmosphere/pressure=0)
    """
    lat = '00:00:00'
    lon = '00:00:00'
    elevation = 0.0 * u.m
    pressure = 0 * u.bar
    location = EarthLocation.from_geodetic(lon, lat, elevation)
    time = Time('2000-01-01 12:00:00')
    vega_ra, vega_dec = (279.23473479*u.degree, 38.78368896*u.degree)
    vega = SkyCoord(vega_ra, vega_dec)

    obs = Observer(location=location, pressure=pressure)
    astroplan_next_rise = obs.target_rise_time(time, vega, which='next').datetime
    astroplan_next_set = obs.target_set_time(time, vega, which='next').datetime

    astroplan_prev_rise = obs.target_rise_time(time, vega, which='previous').datetime
    astroplan_prev_set = obs.target_set_time(time, vega, which='previous').datetime

    astroplan_nearest_rise = obs.target_rise_time(time, vega, which='nearest').datetime
    astroplan_nearest_set = obs.target_set_time(time, vega, which='nearest').datetime

    # Run print_pyephem_vega_rise_set() to compute analogous
    # result from PyEphem:
    pyephem_next_rise = datetime.datetime(2000, 1, 2, 5, 52, 8, 257401)
    pyephem_next_set = datetime.datetime(2000, 1, 1, 17, 54, 6, 211705)
    pyephem_prev_rise = datetime.datetime(2000, 1, 1, 5, 56, 4, 165852)
    pyephem_prev_set = datetime.datetime(1999, 12, 31, 17, 58, 2, 120088)

    # Typical difference in this example between PyEphem and astroplan
    # with an atmosphere is <2 min
    threshold_minutes = 2
    assert (abs(pyephem_next_rise - astroplan_next_rise) <
            datetime.timedelta(minutes=threshold_minutes))
    assert (abs(pyephem_next_set - astroplan_next_set) <
            datetime.timedelta(minutes=threshold_minutes))
    assert (abs(pyephem_prev_rise - astroplan_prev_rise) <
            datetime.timedelta(minutes=threshold_minutes))
    assert (abs(pyephem_prev_set - astroplan_prev_set) <
            datetime.timedelta(minutes=threshold_minutes))

    # Check that the 'nearest' option selects the nearest rise/set
    assert astroplan_nearest_rise == astroplan_prev_rise
    assert astroplan_nearest_set == astroplan_next_set


def print_pyephem_vega_rise_set():
    """
    To run:

    python -c 'from astroplan.tests.test_observer import print_pyephem_vega_rise_set as f; f()'
    """
    lat = '00:00:00'
    lon = '00:00:00'
    elevation = 0.0 * u.m
    pressure = 0
    time = Time('2000-01-01 12:00:00')
    vega_ra, vega_dec = (279.23473479*u.degree, 38.78368896*u.degree)
    vega = SkyCoord(vega_ra, vega_dec)

    import ephem
    obs = ephem.Observer()
    obs.lat = lat
    obs.lon = lon
    obs.elevation = elevation
    obs.date = time.datetime
    obs.pressure = pressure
    target = ephem.FixedBody()
    target._ra = ephem.degrees(vega.ra.radian)
    target._dec = ephem.degrees(vega.dec.radian)
    target.compute(obs)
    next_rising = obs.next_rising(target).datetime()
    next_setting = obs.next_setting(target).datetime()
    prev_rising = obs.previous_rising(target).datetime()
    prev_setting = obs.previous_setting(target).datetime()
    print(list(map(repr, [next_rising, next_setting,
                          prev_rising, prev_setting])))


def test_vega_sirius_rise_set_seattle():
    """
    Check that time of rise/set of Vega for an observer in Seattle is
    consistent with PyEphem results (for no atmosphere/pressure=0)
    """
    lat = '47d36m34.92s'
    lon = '122d19m59.16s'
    elevation = 0.0 * u.m
    pressure = 0 * u.bar
    location = EarthLocation.from_geodetic(lon, lat, elevation)
    time = Time('1990-01-01 12:00:00')
    vega = SkyCoord(279.23473479*u.degree, 38.78368896*u.degree)
    sirius = SkyCoord(101.28715533*u.degree, -16.71611586*u.degree)

    obs = Observer(location=location, pressure=pressure)
    astroplan_vega_rise = obs.target_rise_time(time, vega,
                                               which='next').datetime
    astroplan_sirius_rise = obs.target_rise_time(time, sirius,
                                                 which='next').datetime

    astroplan_vector_rise = obs.target_rise_time(time, [vega, sirius],
                                                 which='next').datetime

    astroplan_vega_set = obs.target_set_time(time, vega, which='next').datetime
    astroplan_sirius_set = obs.target_set_time(time, sirius,
                                               which='next').datetime

    astroplan_vector_set = obs.target_set_time(time, [vega, sirius],
                                               which='next').datetime

    # Run print_pyephem_vega_sirius_rise_set() to compute analogous
    # result from PyEphem:
    pyephem_vega_rise = datetime.datetime(1990, 1, 1, 17, 36, 15, 615484)
    pyephem_sirius_rise = datetime.datetime(1990, 1, 2, 11, 4, 52, 35375)
    pyephem_vega_set = datetime.datetime(1990, 1, 1, 13, 49, 58, 788327)
    pyephem_sirius_set = datetime.datetime(1990, 1, 1, 20, 33, 42, 342885)

    # Typical difference in this example between PyEphem and astroplan
    # with an atmosphere is <2 min
    threshold_minutes = 2
    assert (abs(pyephem_vega_rise - astroplan_vega_rise) <
            datetime.timedelta(minutes=threshold_minutes))
    assert (abs(pyephem_sirius_rise - astroplan_sirius_rise) <
            datetime.timedelta(minutes=threshold_minutes))

    assert (abs(pyephem_vega_set - astroplan_vega_set) <
            datetime.timedelta(minutes=threshold_minutes))
    assert (abs(pyephem_sirius_set - astroplan_sirius_set) <
            datetime.timedelta(minutes=threshold_minutes))

    # Now check vectorized solutions against scalar:
    assert (astroplan_vector_rise[0] == astroplan_vega_rise)
    assert (astroplan_vector_rise[1] == astroplan_sirius_rise)
    assert (astroplan_vector_set[0] == astroplan_vega_set)
    assert (astroplan_vector_set[1] == astroplan_sirius_set)


def print_pyephem_vega_sirius_rise_set():
    """
    To run:

    python -c 'from astroplan.tests.test_observer import \
               print_pyephem_vega_sirius_rise_set as f; f()'
    """

    lat = '47:36:34.92'
    lon = '122:19:59.16'
    elevation = 0.0 * u.m
    pressure = 0
    time = Time('1990-01-01 12:00:00')
    vega_coords = SkyCoord(279.23473479*u.degree, 38.78368896*u.degree)
    sirius_coords = SkyCoord(101.28715533*u.degree, -16.71611586*u.degree)

    import ephem
    obs = ephem.Observer()
    obs.lat = lat
    obs.lon = lon
    obs.elevation = elevation
    obs.date = time.datetime
    obs.pressure = pressure
    vega = ephem.FixedBody()
    vega._ra = ephem.degrees(vega_coords.ra.radian)
    vega._dec = ephem.degrees(vega_coords.dec.radian)
    vega.compute(obs)

    sirius = ephem.FixedBody()
    sirius._ra = ephem.degrees(sirius_coords.ra.radian)
    sirius._dec = ephem.degrees(sirius_coords.dec.radian)
    sirius.compute(obs)

    vega_next_rising = obs.next_rising(vega).datetime()
    vega_next_setting = obs.next_setting(vega).datetime()
    sirius_next_rising = obs.next_rising(sirius).datetime()
    sirius_next_setting = obs.next_setting(sirius).datetime()

    print(list(map(repr, [vega_next_rising, sirius_next_rising,
                          vega_next_setting, sirius_next_setting])))


def test_sunrise_sunset_equator_civil_twilight():
    """
    Check that time of sunrise/set for an observer on the equator is
    consistent with PyEphem results (for no atmosphere/pressure=0)
    """
    lat = '00:00:00'
    lon = '00:00:00'
    elevation = 0.0 * u.m
    pressure = 0 * u.bar
    location = EarthLocation.from_geodetic(lon, lat, elevation)
    time = Time('2000-01-01 12:00:00')
    obs = Observer(location=location, pressure=pressure)
    # Manually impose horizon equivalent to civil twilight
    horizon = -6 * u.degree
    astroplan_next_sunrise = obs.sun_rise_time(time, which='next',
                                               horizon=horizon).datetime
    astroplan_next_sunset = obs.sun_set_time(time, which='next',
                                             horizon=horizon).datetime

    astroplan_prev_sunrise = obs.sun_rise_time(time, which='previous',
                                               horizon=horizon).datetime
    astroplan_prev_sunset = obs.sun_set_time(time, which='previous',
                                             horizon=horizon).datetime

    # Run print_pyephem_sunrise_sunset_equator_civil_twilight() to compute
    # analogous result from PyEphem:
    pyephem_next_rise = datetime.datetime(2000, 1, 2, 5, 37, 34, 83328)
    pyephem_next_set = datetime.datetime(2000, 1, 1, 18, 29, 29, 195908)
    pyephem_prev_rise = datetime.datetime(2000, 1, 1, 5, 37, 4, 701708)
    pyephem_prev_set = datetime.datetime(1999, 12, 31, 18, 29, 1, 530987)

    threshold_minutes = 2
    assert (abs(pyephem_next_rise - astroplan_next_sunrise) <
            datetime.timedelta(minutes=threshold_minutes))
    assert (abs(pyephem_next_set - astroplan_next_sunset) <
            datetime.timedelta(minutes=threshold_minutes))
    assert (abs(pyephem_prev_rise - astroplan_prev_sunrise) <
            datetime.timedelta(minutes=threshold_minutes))
    assert (abs(pyephem_prev_set - astroplan_prev_sunset) <
            datetime.timedelta(minutes=threshold_minutes))


def print_pyephem_sunrise_sunset_equator_civil_twilight():
    """
    Calculate next sunrise and sunset with PyEphem for an observer
    on the equator.

    To run:
    python -c 'from astroplan.tests.test_observer import \
               print_pyephem_sunrise_sunset_equator_civil_twilight as f; f()'
    """
    lat = '00:00:00'
    lon = '00:00:00'
    elevation = 0.0 * u.m
    pressure = 0
    time = Time('2000-01-01 12:00:00')

    import ephem
    obs = ephem.Observer()
    obs.lat = lat
    obs.lon = lon
    obs.elevation = elevation
    obs.date = time.datetime
    obs.pressure = pressure
    obs.horizon = '-06:00:00'
    next_sunrise = obs.next_rising(ephem.Sun(), use_center=True)
    next_sunset = obs.next_setting(ephem.Sun(), use_center=True)
    prev_sunrise = obs.previous_rising(ephem.Sun(), use_center=True)
    prev_sunset = obs.previous_setting(ephem.Sun(), use_center=True)

    def pyephem_time_to_datetime_str(t): return repr(t.datetime())
    print(list(map(pyephem_time_to_datetime_str,
                   [next_sunrise, next_sunset, prev_sunrise, prev_sunset])))


def test_twilight_convenience_funcs():
    """
    Check that the convenience functions for evening
    astronomical/nautical/civil twilight correspond to their
    PyEphem equivalents
    """
    lat = '00:00:00'
    lon = '00:00:00'
    elevation = 0.0 * u.m
    pressure = 0 * u.bar
    location = EarthLocation.from_geodetic(lon, lat, elevation)
    time = Time('2000-01-01 12:00:00')
    obs = Observer(location=location, pressure=pressure)
    # Compute morning twilights with astroplan
    astroplan_morning_civil = obs.twilight_morning_civil(
        time, which='previous').datetime
    astroplan_morning_nautical = obs.twilight_morning_nautical(
        time, which='previous').datetime
    astroplan_morning_astro = obs.twilight_morning_astronomical(
        time, which='previous').datetime
    # Compute evening twilights with astroplan
    astroplan_evening_civil = obs.twilight_evening_civil(
        time, which='next').datetime
    astroplan_evening_nautical = obs.twilight_evening_nautical(
        time, which='next').datetime
    astroplan_evening_astro = obs.twilight_evening_astronomical(
        time, which='next').datetime

    # Compute morning and evening twilights with PyEphem from
    # the function print_pyephem_twilight_convenience_funcs()
    pyephem_morning_civil, pyephem_morning_nautical, pyephem_morning_astronomical, = (
        datetime.datetime(2000, 1, 1, 5, 37, 4, 701708),
        datetime.datetime(2000, 1, 1, 5, 10, 55, 450939),
        datetime.datetime(2000, 1, 1, 4, 44, 39, 415865))

    pyephem_evening_civil, pyephem_evening_nautical, pyephem_evening_astronomical = (
        datetime.datetime(2000, 1, 1, 18, 29, 29, 195908),
        datetime.datetime(2000, 1, 1, 18, 55, 37, 864882),
        datetime.datetime(2000, 1, 1, 19, 21, 53, 213768))

    threshold_minutes = 2
    # Compare morning twilights
    assert (abs(astroplan_morning_civil - pyephem_morning_civil) <
            datetime.timedelta(minutes=threshold_minutes))
    assert (abs(astroplan_morning_nautical - pyephem_morning_nautical) <
            datetime.timedelta(minutes=threshold_minutes))
    assert (abs(astroplan_morning_astro - pyephem_morning_astronomical) <
            datetime.timedelta(minutes=threshold_minutes))

    # Compare evening twilights
    assert (abs(astroplan_evening_civil - pyephem_evening_civil) <
            datetime.timedelta(minutes=threshold_minutes))
    assert (abs(astroplan_evening_nautical - pyephem_evening_nautical) <
            datetime.timedelta(minutes=threshold_minutes))
    assert (abs(astroplan_evening_astro - pyephem_evening_astronomical) <
            datetime.timedelta(minutes=threshold_minutes))


def print_pyephem_twilight_convenience_funcs():
    """
    To run:
    python -c 'from astroplan.tests.test_observer import \
               print_pyephem_twilight_convenience_funcs as f; f()'
    """
    lat = '00:00:00'
    lon = '00:00:00'
    elevation = 0.0 * u.m
    pressure = 0
    time = Time('2000-01-01 12:00:00')

    import ephem
    obs = ephem.Observer()
    obs.lat = lat
    obs.lon = lon
    obs.elevation = elevation
    obs.date = time.datetime
    obs.pressure = pressure

    # Morning twilights
    obs.horizon = '-06:00:00'
    morning_civil = obs.previous_rising(ephem.Sun(), use_center=True)
    obs.horizon = '-12:00:00'
    morning_nautical = obs.previous_rising(ephem.Sun(), use_center=True)
    obs.horizon = '-18:00:00'
    morning_astronomical = obs.previous_rising(ephem.Sun(), use_center=True)

    # Evening twilights
    obs.horizon = '-06:00:00'
    evening_civil = obs.next_setting(ephem.Sun(), use_center=True)
    obs.horizon = '-12:00:00'
    evening_nautical = obs.next_setting(ephem.Sun(), use_center=True)
    obs.horizon = '-18:00:00'
    evening_astronomical = obs.next_setting(ephem.Sun(), use_center=True)

    def pyephem_time_to_datetime_str(t): return repr(t.datetime())
    print(list(map(pyephem_time_to_datetime_str,
                   [morning_civil, morning_nautical, morning_astronomical,
                    evening_civil, evening_nautical, evening_astronomical])))


def test_solar_transit():
    """
    Test that astroplan's solar transit/antitransit (which are noon and
    midnight) agree with PyEphem's
    """
    lat = '00:00:00'
    lon = '00:00:00'
    elevation = 0.0 * u.m
    pressure = 0 * u.bar
    location = EarthLocation.from_geodetic(lon, lat, elevation)
    time = Time('2000-01-01 12:00:00')
    from astropy.coordinates import get_sun
    obs = Observer(location=location, pressure=pressure)

    # Compute next/previous noon/midnight using generic calc_transit methods
    astroplan_next_transit = obs.target_meridian_transit_time(
        time, get_sun(time), which='next').datetime
    astroplan_next_antitransit = obs.target_meridian_antitransit_time(
        time, get_sun(time), which='next').datetime
    astroplan_prev_transit = obs.target_meridian_transit_time(
        time, get_sun(time), which='previous').datetime
    astroplan_prev_antitransit = obs.target_meridian_antitransit_time(
        time, get_sun(time), which='previous').datetime

    astroplan_nearest_transit = obs.target_meridian_transit_time(
        time, get_sun(time), which='nearest').datetime
    astroplan_nearest_antitransit = obs.target_meridian_antitransit_time(
        time, get_sun(time), which='nearest').datetime

    # Computed in print_pyephem_solar_transit_noon()
    pyephem_next_transit = datetime.datetime(2000, 1, 1, 12, 3, 17, 207300)
    pyephem_next_antitransit = datetime.datetime(2000, 1, 2, 0, 3, 31, 423333)
    pyephem_prev_transit = datetime.datetime(1999, 12, 31, 12, 2, 48, 562755)
    pyephem_prev_antitransit = datetime.datetime(2000, 1, 1, 0, 3, 2, 918943)

    threshold_minutes = 5
    assert (abs(astroplan_next_transit - pyephem_next_transit) <
            datetime.timedelta(minutes=threshold_minutes))
    assert (abs(astroplan_next_antitransit - pyephem_next_antitransit) <
            datetime.timedelta(minutes=threshold_minutes))
    assert (abs(astroplan_prev_transit - pyephem_prev_transit) <
            datetime.timedelta(minutes=threshold_minutes))
    assert (abs(astroplan_prev_antitransit - pyephem_prev_antitransit) <
            datetime.timedelta(minutes=threshold_minutes))

    # Check nearest
    assert astroplan_next_transit == astroplan_nearest_transit
    assert astroplan_nearest_antitransit == astroplan_prev_antitransit


def test_solar_transit_convenience_methods():
    """
    Test that astroplan's noon and midnight convenience methods agree with
    PyEphem's solar transit/antitransit time.
    """
    lat = '00:00:00'
    lon = '00:00:00'
    elevation = 0.0 * u.m
    pressure = 0 * u.bar
    location = EarthLocation.from_geodetic(lon, lat, elevation)
    time = Time('2000-01-01 12:00:00')
    obs = Observer(location=location, pressure=pressure)

    # Compute next/previous noon/midnight using generic calc_transit methods
    astroplan_next_noon = obs.noon(time, which='next').datetime
    astroplan_next_midnight = obs.midnight(time, which='next').datetime
    astroplan_prev_noon = obs.noon(time, which='previous').datetime
    astroplan_prev_midnight = obs.midnight(time, which='previous').datetime

    # Computed in print_pyephem_solar_transit_noon()
    pyephem_next_transit = datetime.datetime(2000, 1, 1, 12, 3, 17, 207300)
    pyephem_next_antitransit = datetime.datetime(2000, 1, 2, 0, 3, 31, 423333)
    pyephem_prev_transit = datetime.datetime(1999, 12, 31, 12, 2, 48, 562755)
    pyephem_prev_antitransit = datetime.datetime(2000, 1, 1, 0, 3, 2, 918943)

    threshold_minutes = 5
    assert (abs(astroplan_next_noon - pyephem_next_transit) <
            datetime.timedelta(minutes=threshold_minutes))
    assert (abs(astroplan_next_midnight - pyephem_next_antitransit) <
            datetime.timedelta(minutes=threshold_minutes))
    assert (abs(astroplan_prev_noon - pyephem_prev_transit) <
            datetime.timedelta(minutes=threshold_minutes))
    assert (abs(astroplan_prev_midnight - pyephem_prev_antitransit) <
            datetime.timedelta(minutes=threshold_minutes))


def print_pyephem_solar_transit_noon():
    """
    Calculate next sunrise and sunset with PyEphem for an observer
    on the equator.

    To run:
    python -c 'from astroplan.tests.test_observer import print_pyephem_transit_noon as f; f()'
    """
    lat = '00:00:00'
    lon = '00:00:00'
    elevation = 0.0 * u.m
    pressure = 0
    time = Time('2000-01-01 12:00:00')

    import ephem
    obs = ephem.Observer()
    obs.lat = lat
    obs.lon = lon
    obs.elevation = elevation
    obs.date = time.datetime
    obs.pressure = pressure
    next_transit = obs.next_transit(ephem.Sun())
    next_antitransit = obs.next_antitransit(ephem.Sun())
    prev_transit = obs.previous_transit(ephem.Sun())
    prev_antitransit = obs.previous_antitransit(ephem.Sun())

    def pyephem_time_to_datetime_str(t): return repr(t.datetime())
    print(list(map(pyephem_time_to_datetime_str,
                   [next_transit, next_antitransit,
                    prev_transit, prev_antitransit])))


def test_vega_sirius_transit_seattle():
    """
    Check that time of transit of Vega for an observer in Seattle is
    consistent with PyEphem results (for no atmosphere/pressure=0)
    """
    lat = '47d36m34.92s'
    lon = '122d19m59.16s'
    elevation = 0.0 * u.m
    pressure = 0 * u.bar
    location = EarthLocation.from_geodetic(lon, lat, elevation)
    time = Time('1990-01-01 12:00:00')
    vega = SkyCoord(279.23473479*u.degree, 38.78368896*u.degree)
    sirius = SkyCoord(101.28715533*u.degree, -16.71611586*u.degree)

    obs = Observer(location=location, pressure=pressure)
    astroplan_vega_transit = obs.target_meridian_transit_time(
        time, vega, which='next').datetime
    astroplan_sirius_transit = obs.target_meridian_transit_time(
        time, sirius, which='next').datetime

    astroplan_vector_transit = obs.target_meridian_transit_time(
        time, [vega, sirius], which='next').datetime

    # Run print_pyephem_vega_sirius_transit() to compute analogous
    # result from PyEphem:
    pyephem_vega_transit = datetime.datetime(1990, 1, 2, 3, 41, 9, 244067)
    pyephem_sirius_transit = datetime.datetime(1990, 1, 1, 15, 51, 15, 135167)

    # Typical difference in this example between PyEphem and astroplan
    # with an atmosphere is <2 min
    threshold_minutes = 2
    assert (abs(pyephem_vega_transit - astroplan_vega_transit) <
            datetime.timedelta(minutes=threshold_minutes))
    assert (abs(pyephem_sirius_transit - astroplan_sirius_transit) <
            datetime.timedelta(minutes=threshold_minutes))

    # Now check vectorized solutions against scalar:
    assert (astroplan_vector_transit[0] == astroplan_vega_transit)
    assert (astroplan_vector_transit[1] == astroplan_sirius_transit)


def print_pyephem_vega_sirius_transit():
    """
    To run:

    python -c 'from astroplan.tests.test_observer import \
               print_pyephem_vega_sirius_transit as f; f()'
    """
    lat = '47:36:34.92'
    lon = '122:19:59.16'
    elevation = 0.0 * u.m
    pressure = 0
    time = Time('1990-01-01 12:00:00')
    vega_coords = SkyCoord(279.23473479*u.degree, 38.78368896*u.degree)
    sirius_coords = SkyCoord(101.28715533*u.degree, -16.71611586*u.degree)

    import ephem
    obs = ephem.Observer()
    obs.lat = lat
    obs.lon = lon
    obs.elevation = elevation
    obs.date = time.datetime
    obs.pressure = pressure
    vega = ephem.FixedBody()
    vega._ra = ephem.degrees(vega_coords.ra.radian)
    vega._dec = ephem.degrees(vega_coords.dec.radian)
    vega.compute(obs)

    sirius = ephem.FixedBody()
    sirius._ra = ephem.degrees(sirius_coords.ra.radian)
    sirius._dec = ephem.degrees(sirius_coords.dec.radian)
    sirius.compute(obs)

    vega_next_transit = obs.next_transit(vega).datetime()
    sirius_next_transit = obs.next_transit(sirius).datetime()

    print(list(map(repr, [vega_next_transit, sirius_next_transit])))


def test_target_is_up():
    """
    Test that Polaris is/isn't observable from north/south pole
    """
    elevation = 0.0 * u.m
    pressure = 0 * u.bar
    north = EarthLocation.from_geodetic('00:00:00',
                                        '90:00:00', elevation)
    south = EarthLocation.from_geodetic('00:00:00',
                                        '-90:00:00', elevation)
    time = Time('2000-01-01 12:00:00')
    polaris = SkyCoord(37.95456067*u.degree, 89.26410897*u.degree)
    polaris_B = SkyCoord(37.639725*u.degree, 89.26080556*u.degree)
    polaris_binary = [polaris, polaris_B]

    north_pole = Observer(location=north, pressure=pressure)
    south_pole = Observer(location=south, pressure=pressure)
    assert north_pole.target_is_up(time, polaris)
    assert not south_pole.target_is_up(time, polaris)

    assert all(north_pole.target_is_up(time, polaris_binary))
    assert not any(south_pole.target_is_up(time, polaris_binary))


def test_string_times():
    """
    Test that strings passed to time argument get successfully
    passed to Time constructor. Analogous test to test_vega_rise_set_equator(),
    just with a string for a time.
    """
    lat = '00:00:00'
    lon = '00:00:00'
    elevation = 0.0 * u.m
    pressure = 0 * u.bar
    location = EarthLocation.from_geodetic(lon, lat, elevation)
    time = '2000-01-01 12:00:00'
    vega_ra, vega_dec = (279.23473479*u.degree, 38.78368896*u.degree)
    vega = SkyCoord(vega_ra, vega_dec)

    obs = Observer(location=location, pressure=pressure)
    astroplan_next_rise = obs.target_rise_time(time, vega, which='next').datetime
    astroplan_next_set = obs.target_set_time(time, vega, which='next').datetime

    astroplan_prev_rise = obs.target_rise_time(time, vega, which='previous').datetime
    astroplan_prev_set = obs.target_set_time(time, vega, which='previous').datetime

    astroplan_nearest_rise = obs.target_rise_time(time, vega, which='nearest').datetime
    astroplan_nearest_set = obs.target_set_time(time, vega, which='nearest').datetime

    # Run print_pyephem_vega_rise_set() to compute analogous
    # result from PyEphem:
    pyephem_next_rise = datetime.datetime(2000, 1, 2, 5, 52, 8, 257401)
    pyephem_next_set = datetime.datetime(2000, 1, 1, 17, 54, 6, 211705)
    pyephem_prev_rise = datetime.datetime(2000, 1, 1, 5, 56, 4, 165852)
    pyephem_prev_set = datetime.datetime(1999, 12, 31, 17, 58, 2, 120088)

    # Typical difference in this example between PyEphem and astroplan
    # with an atmosphere is <2 min
    threshold_minutes = 2
    assert (abs(pyephem_next_rise - astroplan_next_rise) <
            datetime.timedelta(minutes=threshold_minutes))
    assert (abs(pyephem_next_set - astroplan_next_set) <
            datetime.timedelta(minutes=threshold_minutes))
    assert (abs(pyephem_prev_rise - astroplan_prev_rise) <
            datetime.timedelta(minutes=threshold_minutes))
    assert (abs(pyephem_prev_set - astroplan_prev_set) <
            datetime.timedelta(minutes=threshold_minutes))

    # Check that the 'nearest' option selects the nearest rise/set
    assert astroplan_nearest_rise == astroplan_prev_rise
    assert astroplan_nearest_set == astroplan_next_set


def test_TargetAlwaysUpWarning(recwarn):
    lat = '90:00:00'
    lon = '00:00:00'
    elevation = 0.0 * u.m
    location = EarthLocation.from_geodetic(lon, lat, elevation)
    time = Time('2000-01-01 12:00:00')
    polaris = SkyCoord(37.95456067*u.degree, 89.26410897*u.degree)

    obs = Observer(location=location)
    no_time = obs.target_rise_time(time, polaris, which='next')

    w = recwarn.pop(TargetAlwaysUpWarning)
    assert issubclass(w.category, TargetAlwaysUpWarning)
    assert no_time.mask

    # Regression test: make sure 'nearest' also works
    no_time = obs.target_rise_time(time, polaris, which='nearest')

    # Cycle back through warnings until a TargetAlwaysUpWarning is hit
    # (other warnings can also be raised here)
    while not issubclass(w.category, TargetAlwaysUpWarning):
        w = recwarn.pop(TargetAlwaysUpWarning)

    assert issubclass(w.category, TargetAlwaysUpWarning)
    assert no_time.mask


def test_TargetNeverUpWarning(recwarn):
    lat = '-90:00:00'
    lon = '00:00:00'
    elevation = 0.0 * u.m
    location = EarthLocation.from_geodetic(lon, lat, elevation)
    time = Time('2000-01-01 12:00:00')
    polaris = SkyCoord(37.95456067*u.degree, 89.26410897*u.degree)

    obs = Observer(location=location)
    no_time = obs.target_rise_time(time, polaris, which='next')

    w = recwarn.pop(TargetNeverUpWarning)
    assert issubclass(w.category, TargetNeverUpWarning)
    assert no_time.mask


def test_mixed_rise_and_dont_rise():
    vega = SkyCoord(279.23473479*u.deg, 38.78368896*u.deg)
    polaris = SkyCoord(37.95456067*u.deg, 89.26410897*u.deg)
    sirius = SkyCoord(101.28715533*u.deg, -16.71611586*u.deg)
    targets = [vega, polaris, sirius]

    location = EarthLocation(10*u.deg, 45*u.deg, 0*u.m)
    time = Time('1995-06-21 00:00:00')

    obs = Observer(location=location)
    with pytest.warns(TargetAlwaysUpWarning) as recwarn:
        rise_times = obs.target_rise_time(time, targets, which='next')

    assert rise_times.mask[1]

    targets_that_rise = np.array(targets)[~rise_times.mask]
    assert np.all([vega, sirius] == targets_that_rise)

    w = recwarn.pop(TargetAlwaysUpWarning)
    assert issubclass(w.category, TargetAlwaysUpWarning)


@pytest.mark.parametrize('timezone', [
    pytest.param('US/Eastern', id='str'),
    pytest.param(zoneinfo.ZoneInfo('US/Eastern'), id='zoneinfo'),
    # pytz timezones are no longer created by astroplan, but user-supplied
    # ones must still be localized correctly.
    pytest.param('pytz', id='pytz'),
])
def test_timezone_convenience_methods(timezone):
    if timezone == 'pytz':
        pytz = pytest.importorskip('pytz')
        timezone = pytz.timezone('US/Eastern')
    location = EarthLocation(-74.0*u.deg, 40.7*u.deg, 0*u.m)
    obs = Observer(location=location, timezone=timezone)
    t = Time(57100.3, format='mjd')
    assert (obs.astropy_time_to_datetime(t).hour == 3)

    dt = datetime.datetime(2015, 3, 19, 3, 12)
    assert (obs.datetime_to_astropy_time(dt).datetime ==
            datetime.datetime(2015, 3, 19, 7, 12))

    assert (obs.astropy_time_to_datetime(obs.datetime_to_astropy_time(dt)).replace(
            tzinfo=None) == dt)

    # Test ndarray of times:
    times = t + np.linspace(0, 24, 10)*u.hour
    times_dt_ndarray = times.datetime
    assert all((obs.datetime_to_astropy_time(times_dt_ndarray)).jd ==
               (times + 4*u.hour).jd)

    # Test list of times:
    times_dt_list = list(times.datetime)
    assert all((obs.datetime_to_astropy_time(times_dt_list)).jd ==
               (times + 4*u.hour).jd)

    dts = obs.astropy_time_to_datetime(times)
    naive_dts = list(map(lambda t: t.replace(tzinfo=None), dts))
    assert all(naive_dts == times_dt_ndarray - datetime.timedelta(hours=4))


@pytest.mark.remote_data
def test_is_night():
    lco = Observer(location=EarthLocation.of_site('lco'))  # Las Campanas
    aao = Observer(location=EarthLocation.of_site('aao'))  # Sydney, Australia
    vbo = Observer(location=EarthLocation.of_site('vbo'))  # India

    time1 = Time('2015-07-28 17:00:00')
    nights1 = [observer.is_night(time1) for observer in [lco, aao, vbo]]
    assert np.all(nights1 == [False, True, True])

    time2 = Time('2015-07-28 02:00:00')
    nights2 = [observer.is_night(time2) for observer in [lco, aao, vbo]]
    assert np.all(nights2 == [True, False, False])


def test_get_body_matches_uncached():
    obs = site_observer('APO')
    times = Time('2020-01-01 00:00') + np.arange(5) * u.hour
    cached = obs.get_body('moon', times)
    direct = get_body('moon', times, location=obs.location)
    assert_quantity_allclose(cached.separation(direct), 0 * u.deg, atol=1e-9 * u.deg)
    # second call for the same inputs comes from the cache
    assert obs.get_body('moon', times) is cached


def test_get_body_cache_key_ephemeris():
    obs = site_observer('APO')
    time = Time('2020-01-01 00:00')
    moon = obs.get_body('moon', time)
    assert obs.get_body('moon', time) is moon
    # ``None`` is keyed on the ephemeris in effect, so it shares the entry
    # with an explicit 'builtin'
    assert obs.get_body('moon', time, ephemeris='builtin') is moon
    assert len(obs._body_cache) == 1


def test_get_body_cache_can_be_disabled():
    obs = site_observer('APO')
    obs.body_cache_size = 0
    time = Time('2020-01-01 00:00')
    sun = obs.get_body('sun', time)
    assert len(obs._body_cache) == 0
    assert_quantity_allclose(sun.separation(get_body('sun', time, location=obs.location)),
                             0 * u.deg, atol=1e-9 * u.deg)


@pytest.mark.remote_data
def test_get_body_ephemeris_changes_result():
    pytest.importorskip('jplephem')
    obs = Observer.at_site('APO')
    time = Time('2020-01-01 00:00')
    moon_builtin = obs.get_body('moon', time, ephemeris='builtin')
    moon_jpl = obs.get_body('moon', time, ephemeris='de432s')
    assert moon_builtin.separation(moon_jpl, origin_mismatch="ignore") > 0.1 * u.arcsec
    # switching the default ephemeris must not return the cached 'builtin' Moon
    with solar_system_ephemeris.set('de432s'):
        assert obs.get_body('moon', time) is moon_jpl


def test_get_body_cache_key_time_scale():
    obs = site_observer('APO')
    jd = 2458849.5
    moon_utc = obs.get_body('moon', Time(jd, format='jd', scale='utc'))
    moon_tt = obs.get_body('moon', Time(jd, format='jd', scale='tt'))
    assert moon_utc is not moon_tt
    assert moon_utc.separation(moon_tt, origin_mismatch="ignore") > 1 * u.arcsec


def test_get_body_cache_key_location():
    obs = site_observer('APO')
    time = Time('2020-01-01 00:00')
    moon_apo = obs.get_body('moon', time)
    obs.location = site_location('Keck')
    moon_keck = obs.get_body('moon', time)
    assert moon_apo is not moon_keck
    # compare the raw topocentric coordinates (separation() would transform
    # between the two observer-centred frames and hide the parallax)
    assert abs(moon_apo.ra - moon_keck.ra) > 10 * u.arcmin


def test_get_body_cache_is_bounded():
    obs = site_observer('APO')
    times = Time('2020-01-01 00:00') + np.arange(obs.body_cache_size + 5) * u.day
    for time in times:
        obs.get_body('sun', time)
    assert len(obs._body_cache) == obs.body_cache_size


def test_moon_altaz():
    time = Time('2012-06-21 03:00:00')
    location = EarthLocation.from_geodetic(-155*u.deg, 19*u.deg, 0*u.m)
    obs = Observer(location=location, pressure=0*u.bar)
    altaz = obs.moon_altaz(time)
    astroplan_altaz = [altaz.alt.radian, altaz.az.radian]
    # Get this from print_pyephem_moon_altaz():
    pyephem_altaz = [0.7092548608779907, 4.865438938140869]
    assert_allclose(astroplan_altaz, pyephem_altaz, atol=0.1)


def print_pyephem_moon_altaz():
    """
    To run:
    python -c 'from astroplan.tests.test_observer import print_pyephem_moon_altaz as f; f()'
    """
    time = Time('2012-06-21 03:00:00')
    location = EarthLocation.from_geodetic(-155*u.deg, 19*u.deg, 0*u.m)

    import ephem
    moon = ephem.Moon()
    pe_obs = ephem.Observer()
    pe_obs.lat = location.lat.to(u.degree).to_string(sep=':')
    pe_obs.lon = location.lon.to(u.degree).to_string(sep=':')
    pe_obs.elevation = location.height.to(u.m).value
    pe_obs.date = time.datetime
    pe_obs.pressure = 0
    moon.compute(pe_obs)
    print(list(map(float, [moon.alt, moon.az])))


def test_exceptions():
    lat = '00:00:00'
    lon = '00:00:00'
    elevation = 0.0 * u.m
    location = EarthLocation.from_geodetic(lon, lat, elevation)
    time = Time('2000-01-01 12:00:00')
    vega_coords = SkyCoord('18h36m56.33635s', '+38d47m01.2802s')

    obs = Observer(location=location)

    with pytest.raises(ValueError):
        obs.target_rise_time(time, vega_coords, which='oops').datetime

    with pytest.raises(ValueError):
        obs.target_set_time(time, vega_coords, which='oops').datetime

    with pytest.raises(ValueError):
        obs.target_meridian_transit_time(time, vega_coords,
                                         which='oops').datetime

    with pytest.raises(ValueError):
        obs.target_meridian_antitransit_time(time, vega_coords,
                                             which='oops').datetime

    with pytest.raises(TypeError):
        FixedTarget(['00:00:00', '00:00:00'], name='VE')

    with pytest.raises(TypeError):
        Observer(location='Greenwich')

    with pytest.raises(TypeError):
        Observer(location=EarthLocation(0, 0, 0), timezone=-6)


def vectorize_timing(n_targets):
    """
    Calculate the rise time of ``n_targets`` targets, return the
    run time in seconds.
    """
    from time import time
    vega_coord = SkyCoord(279.23473479*u.degree, 38.78368896*u.degree)
    vega = FixedTarget(name="Vega", coord=vega_coord)
    target_list = n_targets*[vega]
    t = Time("2008-02-27 22:00:00")
    obs = Observer(location=EarthLocation(10*u.deg, 20*u.deg, 0*u.m))
    start = time()
    obs.target_rise_time(t, target_list)
    end = time()
    return end-start


def test_local_sidereal_time():
    time = Time('2005-02-03 00:00:00')
    location = EarthLocation.from_geodetic(10*u.deg, 40*u.deg, 0*u.m)
    obs = Observer(location=location)
    # test sidereal time
    astroplan_lst = obs.local_sidereal_time(time)
    # Compute this with print_pyephem_lst()
    pyephem_lst = 2.5005375428099104*u.rad
    assert_quantity_allclose(astroplan_lst, pyephem_lst, atol=0.01*u.deg)


def print_pyephem_lst():
    time = Time('2005-02-03 00:00:00')
    import ephem
    pe_apo = ephem.Observer()
    pe_apo.lat = '40:00:00'
    pe_apo.lon = '10:00:00'
    pe_apo.elev = 0
    pe_apo.date = time.datetime
    pe_lst = Angle(pe_apo.sidereal_time(), unit=u.rad)
    return pe_lst


def test_hour_angle():
    time = Time('2005-02-03 00:00:00')
    location = EarthLocation.from_geodetic(10*u.deg, 40*u.deg, 0*u.m)
    obs = Observer(location=location)
    target = SkyCoord(ra=0*u.deg, dec=0*u.deg)
    hour_angle = obs.target_hour_angle(time, FixedTarget(target))

    # Independent route: apparent sidereal time minus the topocentric RA in
    # the true equator, true equinox of date frame
    lst = obs.local_sidereal_time(time, kind='apparent')
    apparent = target.transform_to(TETE(obstime=time, location=location))
    assert_quantity_allclose(hour_angle, Longitude(lst - apparent.ra),
                             atol=0.1*u.arcsec)

    # The ICRS RA alone is off by ~4 arcmin of precession at this date
    assert abs(Longitude(lst - target.ra).wrap_at(180*u.deg) -
               hour_angle.wrap_at(180*u.deg)) > 2*u.arcmin


@pytest.mark.remote_data
def test_tonight():
    obs = Observer.at_site('Subaru')
    obs.height = 0 * u.m

    horizon = 0 * u.degree

    noon = Time('2016-02-03 22:00:00')
    midnight = Time('2016-02-04 10:00:00')

    sunset = Time('2016-02-04 04:14:00').datetime
    sunrise = Time('2016-02-04 16:54:00').datetime

    threshold_minutes = 6

    during_day = obs.tonight(time=noon, horizon=horizon)
    during_night = obs.tonight(time=midnight, horizon=horizon)

    assert (abs(sunset - during_day[0].datetime) <
            datetime.timedelta(minutes=threshold_minutes))
    assert (abs(sunrise - during_day[1].datetime) <
            datetime.timedelta(minutes=threshold_minutes))

    assert (abs(midnight.datetime - during_night[0].datetime) <
            datetime.timedelta(minutes=threshold_minutes))
    assert (abs(sunrise - during_night[1].datetime) <
            datetime.timedelta(minutes=threshold_minutes))

    # anything Time accepts works as the time
    for time, expected in [(noon, during_day), (midnight, during_night)]:
        from_str = obs.tonight(time=time.iso, horizon=horizon)
        assert all(abs(t1 - t2) < 1 * u.s for t1, t2 in zip(expected, from_str))

    astro_sunset = Time('2016-08-08 06:13:00')
    horizon = -18 * u.degree

    post_civil_sunset = Time('2016-08-08 05:00:00')
    during_twilight = obs.tonight(time=post_civil_sunset, horizon=horizon)
    during_twilight_wo_horizon = obs.tonight(time=post_civil_sunset)  # noqa

    # Get correct astro sunset if checking after civil sunset
    assert (abs(astro_sunset.datetime - during_twilight[0].datetime) <
            datetime.timedelta(minutes=threshold_minutes))


def print_pyephem_moon_rise_set():
    """
    To run:

    python -c 'from astroplan.tests.test_observer import print_pyephem_moon_rise_set as f; f()'
    """
    lat = '42:00:00'
    lon = '-70:00:00'
    elevation = 0.0 * u.m
    pressure = 0
    time = Time('2017-10-07 12:00:00')

    import ephem
    obs = ephem.Observer()
    obs.lat = lat
    obs.lon = lon
    obs.elevation = elevation
    obs.date = time.datetime
    obs.pressure = pressure
    next_moonrise = obs.next_rising(ephem.Moon(), use_center=True)
    next_moonset = obs.next_setting(ephem.Moon(), use_center=True)
    prev_moonrise = obs.previous_rising(ephem.Moon(), use_center=True)
    prev_moonset = obs.previous_setting(ephem.Moon(), use_center=True)

    print(list(map(repr, [next_moonrise.datetime(), next_moonset.datetime(),
                          prev_moonrise.datetime(), prev_moonset.datetime()])))


def test_moon_rise_set():
    pyephem_next_rise = datetime.datetime(2017, 10, 7, 23, 50, 24, 407018)
    pyephem_next_set = datetime.datetime(2017, 10, 7, 12, 30, 30, 787116)
    pyephem_prev_rise = datetime.datetime(2017, 10, 6, 23, 13, 43, 644455)
    pyephem_prev_set = datetime.datetime(2017, 10, 6, 11, 20, 9, 340009)

    time = Time('2017-10-07 12:00:00')
    lat = '42:00:00'
    lon = '-70:00:00'
    elevation = 0.0 * u.m
    # pressure = 0 * u.bar
    location = EarthLocation.from_geodetic(lon, lat, elevation)

    obs = Observer(location=location)

    astroplan_next_rise = obs.moon_rise_time(time, which='next')
    astroplan_next_set = obs.moon_set_time(time, which='next')
    astroplan_prev_rise = obs.moon_rise_time(time, which='previous')
    astroplan_prev_set = obs.moon_set_time(time, which='previous')

    threshold_minutes = 2
    assert (abs(pyephem_next_rise - astroplan_next_rise.datetime) <
            datetime.timedelta(minutes=threshold_minutes))
    assert (abs(pyephem_next_set - astroplan_next_set.datetime) <
            datetime.timedelta(minutes=threshold_minutes))
    assert (abs(pyephem_prev_rise - astroplan_prev_rise.datetime) <
            datetime.timedelta(minutes=threshold_minutes))
    assert (abs(pyephem_prev_set - astroplan_prev_set.datetime) <
            datetime.timedelta(minutes=threshold_minutes))


mmto_sunsets = [
    Time('2019-01-01 00:31'),
    Time('2019-02-01 00:58'),
    Time('2019-03-01 01:21'),
    Time('2019-04-01 01:43'),
    Time('2019-05-01 02:03'),
    Time('2019-06-01 02:24'),
]


@pytest.mark.parametrize('event', ['target_rise_time', 'target_set_time'])
def test_next_event_just_after_reference_time(event):
    """
    Regression test for #464: an event shortly after the reference time must
    not be skipped in favour of the same event one sidereal day later, which
    also falls within the 24 hour search grid.
    """
    observer = Observer(location=EarthLocation.from_geodetic(-110*u.deg, 32*u.deg,
                                                             2000*u.m))
    targets = [FixedTarget(SkyCoord(15*u.deg, -26*u.deg)),
               FixedTarget(SkyCoord(200*u.deg, 10*u.deg))]
    func = getattr(observer, event)
    event_times = func(Time('2026-01-30 00:00'), targets, which='next')

    for target, event_time in zip(targets, event_times):
        for which, offset in [('next', -2*u.min), ('previous', 2*u.min),
                              ('nearest', -2*u.min), ('nearest', 2*u.min)]:
            result = func(event_time + offset, target, which=which)
            assert abs(result - event_time) < 1*u.s

    # also with several targets at once on a times x targets grid
    results = func(event_times - 2*u.min, targets, which='next',
                   grid_times_targets=True)
    assert_quantity_allclose((results.diagonal() - event_times).to(u.s),
                             0*u.s, atol=1*u.s)


lasilla = EarthLocation.from_geodetic(-70.73*u.deg, -29.256667*u.deg, 2347*u.m)
soar = EarthLocation.from_geodetic('-70d44m01.11s', '-30d14m16.41s', 2748*u.m)
madrid = EarthLocation.from_geodetic(-3.7*u.deg, 40.41*u.deg, 650*u.m)


@pytest.mark.parametrize('location, method, time, which, expected', [
    # #533: the previous twilight was 4 s before the reference time, and the
    # next one is a day and a minute later
    (lasilla, 'twilight_evening_nautical', '2022-11-03', 'next',
     '2022-11-04 00:00:51'),
    # #608: the next twilight is a day and a few seconds later
    (soar, 'twilight_morning_astronomical', '2024-12-09T07:58:00.468', 'next',
     '2024-12-10 07:58:03'),
    (soar, 'twilight_morning_astronomical', '2024-12-09T07:58:00.468', 'nearest',
     '2024-12-09 07:57:59'),
    (soar, 'twilight_evening_astronomical', '2024-12-09T01:13:07.968', 'nearest',
     '2024-12-09 01:12:33'),
    # #612: the Moon transits again more than a day later
    (madrid, 'moon_transit_time', '2025-06-11 00:14:21.664266', 'next',
     '2025-06-12 00:49:53'),
    (madrid, 'moon_transit_time', '2025-06-11 00:14:21.664266', 'nearest',
     '2025-06-10 23:55:01'),
])
def test_event_more_than_a_day_away(location, method, time, which, expected):
    """
    Regression test for #533, #608 and #612: events that recur slightly more
    than a day apart must be found, and ``which='nearest'`` must not return a
    masked time because the event on the other side is missing.
    """
    observer = Observer(location=location)
    if method == 'moon_transit_time':
        from astroplan.target import MoonFlag
        result = observer.target_meridian_transit_time(Time(time), MoonFlag,
                                                       which=which)
    else:
        result = getattr(observer, method)(Time(time), which=which)
    assert not result.masked
    assert abs(result - Time(expected)) < 2*u.s


def test_midnight_at_midnight():
    """
    Regression test for #618: asking for the next or nearest midnight at
    exactly a midnight returns that midnight.
    """
    apo = Observer(location=EarthLocation.from_geodetic(-105.82*u.deg, 32.78*u.deg,
                                                        2798*u.m))
    midnight = apo.midnight(Time('2025-06-09 12:00'))
    for which in ['nearest', 'next']:
        assert abs(apo.midnight(midnight, which=which) - midnight) < 1*u.s


def test_nearest_with_only_previous_event():
    """
    Before polar night, ``which='nearest'`` returns the last sunset without
    warning, and warns only once neither side has a sunset.
    """
    tromso = Observer(location=EarthLocation.from_geodetic(18.96*u.deg, 69.65*u.deg))
    time = Time('2025-11-23 12:00')
    with pytest.warns(TargetNeverUpWarning):
        assert tromso.sun_set_time(time, which='next').mask
    result = tromso.sun_set_time(time, which='nearest')
    assert abs(result - Time('2025-11-22 10:55:23')) < 2*u.s
    with pytest.warns(TargetNeverUpWarning):
        assert tromso.sun_set_time(time + 1*u.day, which='nearest').mask


@pytest.mark.parametrize('kwargs', [dict(rise_set='rise'),
                                    dict(rise_set='rising', prev_next='nearest')])
def test_horiz_cross_invalid_strings(kwargs):
    observer = Observer(location=EarthLocation.from_geodetic(0*u.deg, 0*u.deg))
    times = Time('2026-01-30') + np.linspace(0, 1, 10)[:, np.newaxis]*u.day
    altitudes = np.linspace(-10, 10, 10)[:, np.newaxis]*u.deg
    with pytest.raises(ValueError, match='must be'):
        observer._horiz_cross(times, altitudes, **kwargs)


@pytest.mark.parametrize('mmto_sunset', mmto_sunsets)
def test_sun_set_vs_mmto_almanac(mmto_sunset):
    """
    Validates issue: https://github.com/astropy/astroplan/issues/409

    MMTO times to the nearest minute from the MMTO Almanac:
    http://www.mmto.org/sites/default/files/almanac_2019.pdf
    """
    loc = EarthLocation.from_geodetic(-110.8850*u.deg, 31.6883 * u.deg,
                                      2608 * u.m)
    mmt = Observer(location=loc, pressure=0*u.bar)

    # Compute equivalent time with astroplan
    astroplan_sunset = mmt.sun_set_time(mmto_sunset - 10*u.min,
                                        horizon=-0.8333*u.deg, which='next')

    assert abs(mmto_sunset - astroplan_sunset) < 1 * u.min


@pytest.mark.remote_data
def test_observer_lon_lat_el():
    """Test that astropy.EarthLocation conversion to longitude,
    latitude, and elevation works correctly.
    """
    obs = Observer.at_site('Subaru')
    for attr in ['longitude', 'latitude', 'elevation']:
        assert hasattr(obs, attr)


@pytest.mark.remote_data
def test_hash_observer():
    """Test that Observer objects are hashable."""
    obs1 = Observer.at_site('Subaru')
    obs2 = Observer.at_site('Subaru')
    assert hash(obs1) == hash(obs2)

    obs3 = Observer.at_site('Keck', timezone='US/Hawaii')
    assert hash(obs1) != hash(obs3)

    obs4 = Observer.at_site('Keck', timezone='US/Hawaii')
    assert hash(obs3) == hash(obs4)


@pytest.mark.remote_data
def test_eq_observer():
    """Test that Observer objects are comparable."""
    obs1 = Observer.at_site('Subaru')
    obs2 = Observer.at_site('Subaru')
    assert obs1 == obs2

    obs3 = Observer.at_site('Keck')
    assert obs1 != obs3

    obs4 = Observer.at_site('Subaru', timezone='US/Hawaii')
    assert obs1 != obs4

    obs5 = Observer.at_site('Subaru', timezone='US/Hawaii')
    assert obs4 == obs5


@pytest.mark.parametrize('which', ['next', 'previous', 'nearest'])
@pytest.mark.parametrize('method', ['sun_set_time', 'sun_rise_time', 'noon',
                                    'midnight', 'twilight_evening_astronomical'])
def test_event_time_preserves_location(method, which):
    """
    Event times should keep the ``location`` of the input time.
    """
    obs = site_observer('Subaru')
    time = Time('2026-12-01', location=obs.location)

    result = getattr(obs, method)(time, which=which)
    assert result.location is not None
    assert result.location == time.location

    # Array input keeps the location too
    times = time + [0, 1] * u.day
    result = getattr(obs, method)(times, which=which)
    assert result.shape == (2,)
    assert result.location == time.location

    # An input time without a location still gives one without a location
    result = getattr(obs, method)(Time('2026-12-01'), which=which)
    assert result.location is None


@pytest.mark.parametrize('which', ['next', 'previous', 'nearest'])
@pytest.mark.parametrize('method', ['sun_set_time', 'sun_rise_time', 'noon',
                                    'midnight', 'twilight_evening_astronomical',
                                    'moon_rise_time'])
def test_event_time_array_location(method, which):
    """
    Event times work for a time with one location per element (#688).
    """
    obs = Observer.at_site('Subaru')
    locations = EarthLocation.from_geodetic([obs.longitude.deg] * 3,
                                            [obs.latitude.deg] * 3,
                                            [obs.elevation.value] * 3)
    dates = ['2026-12-01', '2026-12-02', '2026-12-03']
    times = Time(dates, location=locations)

    result = getattr(obs, method)(times, which=which)
    expected = getattr(obs, method)(Time(dates), which=which)
    assert result.shape == (3,)
    assert result.location.shape == (3,)
    assert_allclose(result.jd, expected.jd, atol=1e-9, rtol=0)


def test_target_event_time_array_location():
    """
    Target rise/set/transit times work for a time with one location per
    element, also with ``grid_times_targets=True`` (#688).
    """
    obs = Observer.at_site('Subaru')
    locations = EarthLocation.from_geodetic([obs.longitude.deg] * 3,
                                            [obs.latitude.deg] * 3,
                                            [obs.elevation.value] * 3)
    dates = ['2026-12-01', '2026-12-02', '2026-12-03']
    times = Time(dates, location=locations)
    targets = [FixedTarget(SkyCoord(10*u.deg, 20*u.deg), name='a'),
               FixedTarget(SkyCoord(200*u.deg, -20*u.deg), name='b')]

    for method in ['target_rise_time', 'target_meridian_transit_time',
                   'target_meridian_antitransit_time']:
        result = getattr(obs, method)(times, targets[0])
        expected = getattr(obs, method)(Time(dates), targets[0])
        assert result.shape == (3,)
        assert_allclose(result.jd, expected.jd, atol=1e-9, rtol=0)

    result = obs.target_set_time(times, targets, grid_times_targets=True)
    expected = obs.target_set_time(Time(dates), targets, grid_times_targets=True)
    assert result.shape == (2, 3)
    assert_allclose(result.jd, expected.jd, atol=1e-9, rtol=0)
