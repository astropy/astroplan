import datetime as dt
import zoneinfo

import astropy.units as u
import numpy as np
import pytest
from astropy.coordinates import (Angle, EarthLocation, Galactic, HADec, SkyCoord,
                                 get_sun, get_body)
from astropy.tests.helper import assert_quantity_allclose
from astropy.time import Time
from numpy.testing import assert_allclose

from astroplan import constraints as constraints_module
from astroplan.constraints import (
    AltitudeConstraint, AirmassConstraint, AtNightConstraint,
    is_observable, is_always_observable, observability_table,
    time_grid_from_range,
    GalacticLatitudeConstraint,
    SunAltitudeConstraint, SunSeparationConstraint,
    MoonAltitudeConstraint, MoonSeparationConstraint, MoonIlluminationConstraint,
    TimeConstraint, LocalTimeConstraint, months_observable,
    observable_interval, weeks_observable, days_observable,
    _current_year_time_range,
    max_best_rescale, min_best_rescale, PhaseConstraint,
    PrimaryEclipseConstraint, SecondaryEclipseConstraint,
    is_event_observable, MeridianSeparationConstraint,
    HourAngleConstraint, _get_altaz)
from astroplan.exceptions import MissingConstraintWarning
from astroplan.observer import Observer
from astroplan.tests.sites import site_observer
from astroplan.periodic import EclipsingSystem
from astroplan.target import FixedTarget, AltAzTarget, get_skycoord
from astroplan.satellite import SGP4SatelliteTarget

try:
    import sgp4  # noqa: F401
    HAS_SGP4 = True
except ImportError:
    HAS_SGP4 = False

vega = FixedTarget(coord=SkyCoord(ra=279.23473479*u.deg, dec=38.78368896*u.deg),
                   name="Vega")
rigel = FixedTarget(coord=SkyCoord(ra=78.63446707*u.deg, dec=8.20163837*u.deg),
                    name="Rigel")
polaris = FixedTarget(coord=SkyCoord(ra=37.95456067*u.deg,
                                     dec=89.26410897*u.deg), name="Polaris")


@pytest.mark.remote_data
def test_at_night_basic():
    subaru = Observer.at_site("Subaru")
    time_ranges = [Time(['2001-02-03 04:05:06', '2001-02-04 04:05:06']),  # 1 day
                   Time(['2007-08-09 10:11:12', '2007-08-09 11:11:12'])]  # 1 hr
    targets = [vega, rigel, polaris]
    for time_range in time_ranges:
        # Calculate constraint using methods on astroplan.Observer:
        observer_is_night = subaru.is_night(time_grid_from_range(time_range))
        observer_is_night_any = any(observer_is_night)
        observer_is_night_all = all(observer_is_night)

        assert all(is_observable(AtNightConstraint(), subaru, targets,
                                 time_range=time_range) ==
                   len(targets)*[observer_is_night_any])

        assert all(is_always_observable(AtNightConstraint(), subaru, targets,
                                        time_range=time_range) ==
                   len(targets)*[observer_is_night_all])


@pytest.mark.remote_data
def test_observability_table():
    subaru = Observer.at_site("Subaru")
    # time_ranges = [Time(['2001-02-03 04:05:06', '2001-02-04 04:05:06']),  # 1 day
    #                Time(['2007-08-09 10:11:12', '2007-08-09 11:11:12'])]  # 1 hr
    targets = [vega, rigel, polaris]

    time_range = Time(['2001-02-03 04:05:06', '2001-02-04 04:05:06'])
    # note that this uses the AirmassConstraint in None min mode - that means
    # targets below the horizon will pass the airmass constraint
    constraints = [AtNightConstraint(), AirmassConstraint(3, None)]

    obstab = observability_table(constraints, subaru, targets,
                                 time_range=time_range)

    assert len(obstab) == 3
    assert np.all(obstab['target name'] == ['Vega', 'Rigel', 'Polaris'])

    assert 'times' in obstab.meta
    assert 'observer' in obstab.meta
    assert 'constraints' in obstab.meta
    assert len(obstab.meta['constraints']) == 2

    np.testing.assert_allclose(obstab['fraction of time observable'],
                               np.array([21, 22, 15])/48)

    # now compare to is_observable and is_always_observable
    is_obs = is_observable(constraints, subaru, targets, time_range=time_range)
    np.testing.assert_allclose(obstab['ever observable'], is_obs)
    all_obs = is_always_observable(constraints, subaru, targets,
                                   time_range=time_range)
    np.testing.assert_allclose(obstab['always observable'], all_obs)

    # try the scalar time_range case
    ttab = observability_table(constraints, subaru, targets,
                               time_range=(time_range[0] - 12*u.hour,
                                           time_range[0] + 12*u.hour))
    stab = observability_table(constraints, subaru, targets,
                               time_range=time_range[0])

    assert all(ttab['fraction of time observable'] == stab['fraction of time observable'])
    assert 'time observable' in stab.colnames


@pytest.mark.remote_data
def test_altitude_constraint():
    subaru = Observer.at_site("Subaru")
    time = Time('2001-02-03 15:35:00')
    time_range = Time([time, time+3*u.hour])

    constraint = AltitudeConstraint(min=40*u.deg, max=50*u.deg, boolean_constraint=False)
    results = constraint(subaru, vega, times=time_grid_from_range(time_range))
    # Check if below min and above max values are 0
    assert np.all([results != 0][0] == [False, False, True,  True,  False, False])


def test_altitude_constraint_accepts_altaztarget():
    location = EarthLocation.from_geodetic(10*u.deg, 45*u.deg, 0*u.m)
    observer = Observer(location=location)
    target = AltAzTarget(alt=60*u.deg, az=180*u.deg, location=location, name="horiz")
    c = AltitudeConstraint(min=30*u.deg)

    # Scalar Time
    t = Time("2026-02-05T00:00:00", scale="utc")
    result = c(observer, target, times=t)
    assert result.shape == ()
    assert np.all(result)

    # Vector time, no grid
    t0 = Time("2026-01-01T00:00:00", scale="utc")
    times = t0 + np.arange(5) * u.hour
    result = c(observer, target, times=times, grid_times_targets=False)
    assert result.shape == times.shape
    assert np.all(result)

    # Vector time, grid
    result = c(observer, target, times=times, grid_times_targets=True)
    assert result.shape == (1, len(times))
    assert np.all(result)

    # Vector time, grid, multiple targets
    targets = [
        AltAzTarget(alt=60*u.deg, az=180*u.deg, location=location, name="h1"),
        AltAzTarget(alt=40*u.deg, az=90*u.deg, location=location, name="h2"),
    ]
    result = c(observer, targets, times=times, grid_times_targets=True)
    assert result.shape == (len(targets), len(times))
    assert np.all(result[0, :])
    assert np.all(result[1, :])


@pytest.mark.remote_data
def test_compare_altitude_constraint_and_observer():
    time = Time('2001-02-03 04:05:06')
    time_ranges = [Time([time, time+1*u.hour]) + offset
                   for offset in np.arange(0, 400, 100)*u.day]
    for time_range in time_ranges:
        subaru = Observer.at_site("Subaru")
        targets = [vega, rigel, polaris]

        min_alt = 40*u.deg
        max_alt = 80*u.deg
        # Check if each target meets altitude constraints using Observer
        always_from_observer = [all([min_alt < subaru.altaz(time, target).alt < max_alt
                                     for time in time_grid_from_range(time_range)])
                                for target in targets]
        # Check if each target meets altitude constraints using
        # is_always_observable and AltitudeConstraint
        always_from_constraint = is_always_observable(AltitudeConstraint(
            min_alt, max_alt), subaru, targets, time_range=time_range)
        assert all(always_from_observer == always_from_constraint)


@pytest.mark.remote_data
def test_compare_airmass_constraint_and_observer():
    time = Time('2001-02-03 04:05:06')
    time_ranges = [Time([time, time+1*u.hour]) + offset
                   for offset in np.arange(0, 400, 100)*u.day]
    for time_range in time_ranges:
        subaru = Observer.at_site("Subaru")
        targets = [vega, rigel, polaris]

        max_airmass = 2
        # Check if each target meets airmass constraint in using Observer
        always_from_observer = [all([(subaru.altaz(time, target).secz <= max_airmass) &
                                     (1 <= subaru.altaz(time, target).secz)
                                     for time in time_grid_from_range(time_range)])
                                for target in targets]
        # Check if each target meets altitude constraints using
        # is_always_observable and AirmassConstraint
        always_from_constraint = is_always_observable(
            AirmassConstraint(max_airmass), subaru, targets, time_range=time_range)
        assert all(always_from_observer == always_from_constraint)


@pytest.mark.skipif(not HAS_SGP4, reason="sgp4 is not installed")
def test_satellite_constraint():
    target = SGP4SatelliteTarget(tle=(
        "1 25544U 98067A   23215.27256123  .00041610  00000-0  73103-3 0  9990",
        "2 25544  51.6403  95.2411 0000623 157.9606 345.0624 15.50085581409092",
    ))
    observer = Observer(longitude=-155.476111*u.deg, latitude=19.825555*u.deg,
                        elevation=4139*u.m)
    times = Time(["2023-08-03T06:32:29", "2023-08-03T06:33:29"])

    assert AirmassConstraint(max=10)(observer, target, times=times).shape == times.shape


@pytest.mark.remote_data
def test_galactic_plane_separation():
    time = Time('2003-04-05 06:07:08')
    apo = Observer.at_site("APO")
    one_deg_away = SkyCoord(0*u.deg, 1*u.deg, frame=Galactic)
    five_deg_away = SkyCoord(0*u.deg, 5*u.deg, frame=Galactic)
    twenty_deg_away = SkyCoord(0*u.deg, 20*u.deg, frame=Galactic)

    constraint = GalacticLatitudeConstraint(min=2*u.deg, max=10*u.deg)
    is_constraint_met = constraint(apo, [one_deg_away, five_deg_away,
                                         twenty_deg_away], times=time)
    assert np.all(is_constraint_met == [False, True, False])

    constraint = GalacticLatitudeConstraint(max=10*u.deg)
    is_constraint_met = constraint(apo, [one_deg_away, five_deg_away,
                                         twenty_deg_away], times=time)
    assert np.all(is_constraint_met == [True, True, False])

    constraint = GalacticLatitudeConstraint(min=2*u.deg)
    is_constraint_met = constraint(apo, [one_deg_away, five_deg_away,
                                         twenty_deg_away], times=time)
    assert np.all(is_constraint_met == [False, True, True])


def test_hour_angle_constraint():
    time = Time('2003-04-05 06:07:08')
    apo = site_observer("APO")
    targets = [vega, rigel, polaris]

    constraint = HourAngleConstraint()

    is_constraint_met = constraint(times=time, observer=apo, targets=targets)
    assert np.all(is_constraint_met == [False, False, False])

    time = Time('2003-10-05 06:07:08')
    is_constraint_met = constraint(times=time, observer=apo, targets=targets)
    assert np.all(is_constraint_met == [True, True, True])


def _hour_angle_grid():
    # Targets placed relative to the LST at t0, so their hour angles at t0 are
    # -4.5h, -1.5h, 1.5h and -10.5h, and grow by ~2.005h per step. Every value
    # is at least 0.45h from the +/-3h limits used below.
    apo = site_observer("APO")
    t0 = Time('2026-10-21 06:00')
    times = t0 + [0, 2, 4, 6]*u.hour
    hour_angles_t0 = [-4.5, -1.5, 1.5, -10.5]*u.hourangle
    coords = SkyCoord(ra=apo.local_sidereal_time(t0) - hour_angles_t0,
                      dec=[0, 30, -30, 60]*u.deg)
    targets = [FixedTarget(coord=coord, name=str(i)) for i, coord in enumerate(coords)]
    expected = np.array([[False, True, True, True],
                         [True, True, True, False],
                         [True, False, False, False],
                         [False, False, False, False]])
    return apo, targets, times, expected


def test_hour_angle_constraint_grid():
    apo, targets, times, expected = _hour_angle_grid()
    constraint = HourAngleConstraint(min=-3*u.hourangle, max=3*u.hourangle)

    result = constraint(apo, targets, times=times, grid_times_targets=True)
    np.testing.assert_array_equal(result, expected)

    table = observability_table(constraint, apo, targets, times=times)
    np.testing.assert_allclose(table['fraction of time observable'],
                               expected.mean(axis=1))


def test_hour_angle_constraint_shapes():
    apo, targets, times, expected = _hour_angle_grid()
    constraint = HourAngleConstraint(min=-3*u.hourangle, max=3*u.hourangle)

    # single target at a single time
    result = constraint(apo, targets[1], times=times[0])
    assert np.shape(result) == ()
    assert result
    np.testing.assert_array_equal(constraint(apo, [targets[1]], times=times[0]), [True])

    # scalar SkyCoord with an array of times
    result = constraint(apo, targets[0].coord, times=times)
    np.testing.assert_array_equal(result, expected[0])

    # N targets and N times without gridding are paired elementwise
    result = constraint(apo, targets, times=times)
    np.testing.assert_array_equal(result, np.diag(expected))


def test_hour_angle_constraint_wrapped_window():
    apo, _, times, _ = _hour_angle_grid()
    # hour angles of 9h, 11.0h, -11.0h and -9.0h at the four times
    target = SkyCoord(ra=apo.local_sidereal_time(times[0]) - 9*u.hourangle, dec=80*u.deg)

    constraint = HourAngleConstraint(min=150*u.deg, max=-150*u.deg)
    np.testing.assert_array_equal(constraint(apo, target, times=times),
                                  [False, True, True, False])


@pytest.mark.parametrize('limits, in_window', [
    (dict(), lambda ha: abs(ha) <= 5.5),
    (dict(min=-45*u.deg, max=2*u.hourangle), lambda ha: (-3 <= ha) & (ha <= 2)),
    (dict(min=None, max=-1*u.hourangle), lambda ha: ha <= -1),
    (dict(min=4*u.hourangle, max=None), lambda ha: ha >= 4),
    (dict(min=10*u.hourangle, max=-10*u.hourangle), lambda ha: abs(ha) >= 10),
])
def test_hour_angle_constraint_matches_hadec(limits, in_window):
    apo = site_observer("APO")
    rng = np.random.default_rng(560)
    targets = SkyCoord(ra=rng.uniform(0, 360, 20)*u.deg,
                       dec=rng.uniform(-30, 70, 20)*u.deg)
    times = Time('2026-10-21 00:00') + np.linspace(0, 24, 49)*u.hour

    constraint = HourAngleConstraint(**limits)
    result = constraint(apo, targets, times=times, grid_times_targets=True)

    hadec = targets[:, np.newaxis].transform_to(HADec(obstime=times, location=apo.location))
    ha = hadec.ha.wrap_at(12*u.hourangle)
    # Observer.target_hour_angle uses the same apparent HADec frame, so only
    # skip values within rounding distance of a limit or of the 12h wrap.
    edges = u.Quantity([constraint.min, constraint.max, 12*u.hourangle])
    distance = Angle(ha[..., np.newaxis] - edges).wrap_at(12*u.hourangle)
    far = np.all(np.abs(distance) > 1*u.arcsec, axis=-1)

    assert result.shape == (20, 49)
    assert far.mean() > 0.99
    np.testing.assert_array_equal(result[far], in_window(ha.hourangle)[far])
    assert 0 < result[far].sum() < far.sum()


def test_hour_angle_constraint_limits():
    constraint = HourAngleConstraint(min=30*u.deg)
    assert constraint.min.unit == u.hourangle
    assert u.isclose(constraint.min, 2*u.hourangle)
    assert u.isclose(constraint.max, 5.5*u.hourangle)

    constraint = HourAngleConstraint(min=None, max=1*u.hourangle)
    assert u.isclose(constraint.min, -12*u.hourangle)

    with pytest.raises(ValueError, match='at least one of min or max'):
        HourAngleConstraint(min=None, max=None)
    with pytest.raises(u.UnitTypeError):
        HourAngleConstraint(min=-3, max=3)
    with pytest.raises(ValueError, match='must be scalars'):
        HourAngleConstraint(min=[-1, 1]*u.hourangle)
    for kwargs in [{'min': -13*u.hourangle}, {'max': 200*u.deg},
                   {'min': 12*u.hourangle, 'max': -12*u.hourangle},
                   {'min': 12*u.hourangle}, {'max': -12*u.hourangle}]:
        with pytest.raises(ValueError, match=r'\[-12h, 12h\) and the maximum in \(-12h, 12h\]'):
            HourAngleConstraint(**kwargs)
    HourAngleConstraint(min=-12*u.hourangle, max=12*u.hourangle)


@pytest.mark.remote_data
def test_sun_separation():
    time = Time('2003-04-05 06:07:08')
    apo = Observer.at_site("APO")
    sun = get_sun(time)
    one_deg_away = SkyCoord(ra=sun.ra, dec=sun.dec+1*u.deg)
    five_deg_away = SkyCoord(ra=sun.ra+5*u.deg, dec=sun.dec)
    twenty_deg_away = SkyCoord(ra=sun.ra+20*u.deg, dec=sun.dec)

    constraint = SunSeparationConstraint(min=2*u.deg, max=10*u.deg)
    is_constraint_met = constraint(apo, [one_deg_away, five_deg_away,
                                         twenty_deg_away], times=time)
    assert np.all(is_constraint_met == [False, True, False])

    constraint = SunSeparationConstraint(max=10*u.deg)
    is_constraint_met = constraint(apo, [one_deg_away, five_deg_away,
                                         twenty_deg_away], times=time)
    assert np.all(is_constraint_met == [True, True, False])

    constraint = SunSeparationConstraint(min=2*u.deg)
    is_constraint_met = constraint(apo, [one_deg_away, five_deg_away,
                                         twenty_deg_away], times=time)
    assert np.all(is_constraint_met == [False, True, True])


def test_meridian_separation():
    time_range = Time(["2024-10-08 21:00", "2024-10-08 23:00"])
    target = FixedTarget(coord=SkyCoord(ra=19.75*u.hour, dec=-22.50*u.deg), name="name")

    # Pico dos Dias Observatory (Brazil)
    opd = Observer(location=EarthLocation(lat=-22.53, lon=-45.58, height=1864))
    constraint = MeridianSeparationConstraint(min=3*u.deg, max=35*u.deg)

    results = constraint(opd, target, times=time_grid_from_range(time_range))
    assert np.all(results == [True, False, True, True, True])


@pytest.mark.remote_data
def test_moon_separation():
    # The Moon is up at this time
    time = Time('2003-04-05 02:30:00')
    apo = Observer.at_site("APO")
    altaz_frame = apo.altaz(time)
    moon = get_body("moon", time, apo.location).transform_to(altaz_frame)
    one_deg_away = SkyCoord(az=moon.az, alt=moon.alt+1*u.deg, frame=altaz_frame)
    five_deg_away = SkyCoord(az=moon.az+5*u.deg, alt=moon.alt,
                             frame=altaz_frame)
    twenty_deg_away = SkyCoord(az=moon.az+20*u.deg, alt=moon.alt,
                               frame=altaz_frame)

    constraint = MoonSeparationConstraint(min=2*u.deg, max=10*u.deg)
    is_constraint_met = constraint(apo, [one_deg_away, five_deg_away,
                                         twenty_deg_away], times=time)

    assert np.all(is_constraint_met == [False, True, False])

    constraint = MoonSeparationConstraint(max=10*u.deg)
    is_constraint_met = constraint(apo, [one_deg_away, five_deg_away,
                                         twenty_deg_away], times=time)
    assert np.all(is_constraint_met == [True, True, False])

    constraint = MoonSeparationConstraint(min=2*u.deg)
    is_constraint_met = constraint(apo, [one_deg_away, five_deg_away,
                                         twenty_deg_away], times=time)
    assert np.all(is_constraint_met == [False, True, True])


def test_moon_separation_moon_down():
    """
    A minimum separation is satisfied while the Moon is down, and a maximum
    separation is not.

    Regression test for https://github.com/astropy/astroplan/issues/574
    """
    lco = site_observer('LCO')
    # The Moon is up (alt ~ 74 deg) at the first time, and down (~ -25 deg)
    # at the second
    times = Time(["2015-08-28 03:30", "2015-08-28 12:00"])
    moon = lco.get_body('moon', times)
    near, far = [SkyCoord(moon.ra + offset, moon.dec).transform_to('icrs')
                 for offset in (5*u.deg, 60*u.deg)]

    def check(target, expected, **kwargs):
        # One target position per time, so the separation is the same at both
        result = MoonSeparationConstraint(**kwargs).compute_constraint(times, lco, target)
        np.testing.assert_array_equal(result, expected)

    check(near, [False, True], min=20*u.deg)
    check(far, [True, True], min=20*u.deg)
    check(near, [True, False], max=20*u.deg)
    check(far, [False, False], max=20*u.deg)
    check(near, [True, False], min=1*u.deg, max=20*u.deg)

    # The limit below which the Moon counts as down can be changed, and
    # -90 deg takes the separation into account wherever the Moon is
    for limit in (-30*u.deg, -90*u.deg):
        check(near, [False, False], min=20*u.deg, moon_alt_limit=limit)
        check(near, [True, True], max=20*u.deg, moon_alt_limit=limit)
    check(near, [True, True], min=20*u.deg, moon_alt_limit=80*u.deg)

    with pytest.raises(u.UnitsError):
        MoonSeparationConstraint(min=20*u.deg, moon_alt_limit=1*u.m)


def test_moon_separation_moon_down_grid():
    """
    The Moon's altitude is applied along the time axis of a targets x times grid.
    """
    lco = site_observer('LCO')
    times = Time(["2015-08-28 03:30", "2015-08-28 12:00", "2015-08-28 04:00"])
    moon = lco.get_body('moon', times[0])
    targets = [FixedTarget(SkyCoord(moon.ra + offset, moon.dec).transform_to('icrs'))
               for offset in (0*u.deg, 90*u.deg)]
    result = MoonSeparationConstraint(min=30*u.deg)(lco, targets, times=times,
                                                    grid_times_targets=True)
    np.testing.assert_array_equal(result, [[False, True, False], [True, True, True]])


@pytest.mark.remote_data
def test_moon_illumination():
    times = Time(["2015-08-28 03:30", "2015-08-28 12:00",
                  "2015-09-05 10:30", "2015-09-15 18:35"])
    lco = Observer.at_site("LCO")
    # At these times, moon illuminations are:
    # [ 0.9600664, 0.97507911, 0.49766145,  0.05427445]
    # and altitudes are:
    # [ 73.53496408, -24.55896688, 42.93207952, 66.46854598] deg

    constraint = MoonIlluminationConstraint(min=0.2, max=0.8)
    is_constraint_met = constraint(lco, None, times=times)
    assert np.all(is_constraint_met == [False, False, True, False])

    constraint = MoonIlluminationConstraint(min=0.2)
    is_constraint_met = constraint(lco, None, times=times)
    assert np.all(is_constraint_met == [True, False, True, False])

    constraint = MoonIlluminationConstraint(max=0.8)
    is_constraint_met = constraint(lco, None, times=times)
    assert np.all(is_constraint_met == [False, True, True, True])

    constraint = MoonIlluminationConstraint(max=0)
    is_constraint_met = constraint(lco, None, times=times)
    assert np.all(is_constraint_met == [False, True, False, False])

    constraint = MoonIlluminationConstraint.dark()
    is_constraint_met = constraint(lco, None, times=times)
    assert np.all(is_constraint_met == [False, True, False, True])

    constraint = MoonIlluminationConstraint.grey()
    is_constraint_met = constraint(lco, None, times=times)
    assert np.all(is_constraint_met == [False, False, True, False])

    constraint = MoonIlluminationConstraint.bright()
    is_constraint_met = constraint(lco, None, times=times)
    assert np.all(is_constraint_met == [True, False, False, False])


@pytest.mark.remote_data
def test_local_time_constraint_utc():
    time = Time('2001-02-03 04:05:06')
    subaru = Observer.at_site("Subaru")
    constraint = LocalTimeConstraint(min=dt.time(23, 50), max=dt.time(4, 8))
    is_constraint_met = constraint(subaru, None, times=time)
    assert is_constraint_met is np.bool_(True)

    constraint = LocalTimeConstraint(min=dt.time(0, 2), max=dt.time(4, 3))
    is_constraint_met = constraint(subaru, None, times=time)
    assert is_constraint_met is np.bool_(False)

    constraint = LocalTimeConstraint(min=dt.time(3, 8), max=dt.time(5, 35))
    is_constraint_met = constraint(subaru, None, times=time)
    assert is_constraint_met is np.bool_(True)


@pytest.mark.remote_data
def test_local_time_constraint_hawaii_tz():
    # Define timezone in Observer.timezone. 14:05:06 UTC is 04:05:06 in
    # Hawaii (UTC-10), so the results match test_local_time_constraint_utc
    # only if times are converted to local time.
    time = Time('2001-02-03 14:05:06')
    subaru = Observer.at_site("Subaru", timezone="US/Hawaii")
    constraint = LocalTimeConstraint(min=dt.time(23, 50), max=dt.time(4, 8))
    is_constraint_met = constraint(subaru, None, times=time)
    assert is_constraint_met is np.bool_(True)

    constraint = LocalTimeConstraint(min=dt.time(0, 2), max=dt.time(4, 3))
    is_constraint_met = constraint(subaru, None, times=time)
    assert is_constraint_met is np.bool_(False)

    constraint = LocalTimeConstraint(min=dt.time(3, 8), max=dt.time(5, 35))
    is_constraint_met = constraint(subaru, None, times=time)
    assert is_constraint_met is np.bool_(True)


def test_local_time_constraint_uses_local_timezone():
    # Regression test for https://github.com/astropy/astroplan/issues/466
    location = EarthLocation.from_geodetic(13.0118*u.deg, 46.4692*u.deg, 750*u.m)
    rome = zoneinfo.ZoneInfo('Europe/Rome')
    observer = Observer(location=location, timezone=rome)
    # 21:05 and 22:05 local time (CEST, UTC+2)
    times = Time(['2020-04-10 19:05', '2020-04-10 20:05'])
    constraint = LocalTimeConstraint(min=dt.time(21, 0), max=dt.time(21, 30))
    np.testing.assert_array_equal(constraint(observer, None, times=times),
                                  [True, False])

    # Scalar times give a scalar result
    assert constraint(observer, None, times=times[0]) is np.bool_(True)

    # Multidimensional time grids keep their shape
    np.testing.assert_array_equal(
        constraint(observer, None, times=times.reshape(2, 1)), [[True], [False]])

    # Window straddling local midnight: 23:30 and 00:30 local are inside,
    # 22:30 local is outside
    midnight = LocalTimeConstraint(min=dt.time(23, 0), max=dt.time(1, 0))
    np.testing.assert_array_equal(
        midnight(observer, None,
                 times=Time(['2020-04-10 21:30', '2020-04-10 22:30', '2020-04-10 20:30'])),
        [True, True, False])

    # A tzinfo on the limits overrides the observer's timezone
    utc_observer = Observer(location=location)
    rome_limits = LocalTimeConstraint(min=dt.time(21, 0, tzinfo=rome),
                                      max=dt.time(21, 30, tzinfo=rome))
    np.testing.assert_array_equal(rome_limits(utc_observer, None, times=times),
                                  [True, False])

    # Only a max limit; min must not be overwritten when computing
    max_only = LocalTimeConstraint(max=dt.time(21, 30))
    np.testing.assert_array_equal(max_only(observer, None, times=times),
                                  [True, False])
    assert max_only.min is None


def test_local_time_constraint_pytz_timezone():
    pytz = pytest.importorskip('pytz')
    location = EarthLocation.from_geodetic(13.0118*u.deg, 46.4692*u.deg, 750*u.m)
    observer = Observer(location=location, timezone=pytz.timezone('Europe/Rome'))
    times = Time(['2020-04-10 19:05', '2020-04-10 20:05'])
    constraint = LocalTimeConstraint(min=dt.time(21, 0), max=dt.time(21, 30))
    np.testing.assert_array_equal(constraint(observer, None, times=times),
                                  [True, False])


def test_time_constraint_windows():
    observer = Observer(location=EarthLocation.from_geodetic(0*u.deg, 0*u.deg))
    starts = Time(['2020-04-10 02:00', '2020-04-11 02:00'])
    ends = Time(['2020-04-10 07:00', '2020-04-11 07:00'])
    constraint = TimeConstraint(starts, ends)
    # in the first window, between the windows, in the second, after both
    times = Time(['2020-04-10 03:00', '2020-04-10 12:00',
                  '2020-04-11 06:00', '2020-04-11 08:00'])
    expected = [True, False, True, False]
    np.testing.assert_array_equal(constraint(observer, None, times=times), expected)

    # Scalar times give a scalar result
    assert constraint(observer, None, times=times[0]) is np.bool_(True)
    assert constraint(observer, None, times=times[1]) is np.bool_(False)

    # Gridded over targets, every target gets the same mask
    targets = [vega, rigel]
    np.testing.assert_array_equal(
        constraint(observer, targets, times=times, grid_times_targets=True),
        [expected, expected])

    # One side open: windows with only a max pass anything before the last max
    max_only = TimeConstraint(max=ends)
    np.testing.assert_array_equal(max_only(observer, None, times=times),
                                  [True, True, True, False])

    # A single window in a length-1 array matches the scalar form
    np.testing.assert_array_equal(
        TimeConstraint(starts[:1], ends[:1])(observer, None, times=times),
        TimeConstraint(starts[0], ends[0])(observer, None, times=times))


def test_time_constraint_open_limits():
    # TAI lets us test historical and future dates without UTC leap seconds.
    times = Time(['1900-01-01', '2000-01-01', '2200-01-01'], scale='tai')
    observer = Observer(location=EarthLocation.from_geodetic(0*u.deg, 0*u.deg))
    for limit in (times[1], times[1:2]):
        before = TimeConstraint(max=limit)
        after = TimeConstraint(min=limit)
        assert before(observer, None, times=times[0]) is np.bool_(True)
        assert after(observer, None, times=times[2]) is np.bool_(True)
        np.testing.assert_array_equal(before(observer, None, times=times[::2]), [True, False])
        np.testing.assert_array_equal(after(observer, None, times=times[::2]), [False, True])


def test_time_constraint_windows_invalid():
    starts = Time(['2020-04-10 02:00', '2020-04-11 02:00'])
    ends = Time(['2020-04-10 07:00', '2020-04-11 07:00', '2020-04-12 07:00'])
    with pytest.raises(ValueError, match='same length'):
        TimeConstraint(starts, ends)
    with pytest.raises(ValueError, match='1-D'):
        TimeConstraint(starts.reshape(2, 1), ends[:2].reshape(2, 1))
    with pytest.raises(TypeError, match='astropy.time.Time'):
        TimeConstraint(['2020-04-10 02:00'], ends[:1])


@pytest.mark.remote_data
def test_docs_example():
    # Test the example in astroplan/docs/tutorials/constraints.rst
    target_table_string = """# name ra_degrees dec_degrees
    Polaris 37.95456067 89.26410897
    Vega 279.234734787 38.783688956
    Albireo 292.68033548 27.959680072
    Algol 47.042218553 40.955646675
    Rigel 78.634467067 -8.201638365
    Regulus 152.092962438 11.967208776"""

    from astroplan import Observer, FixedTarget
    from astropy.time import Time
    subaru = Observer.at_site("Subaru")
    time_range = Time(["2015-08-01 06:00", "2015-08-01 12:00"])

    # Read in the table of targets
    from astropy.io import ascii
    target_table = ascii.read(target_table_string)

    # Create astroplan.FixedTarget objects for each one in the table
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    targets = [FixedTarget(coord=SkyCoord(ra=ra*u.deg, dec=dec*u.deg), name=name)
               for name, ra, dec in target_table]

    from astroplan import Constraint, is_observable

    class VegaSeparationConstraint(Constraint):
        """
        Constraint the separation from Vega
        """

        def __init__(self, min=None, max=None):
            """
            min : `~astropy.units.Quantity` or `None` (optional)
                Minimum acceptable separation between Vega and target. `None`
                indicates no limit.
            max : `~astropy.units.Quantity` or `None` (optional)
                Minimum acceptable separation between Vega and target. `None`
                indicates no limit.
            """
            self.min = min if min is not None else 0*u.deg
            self.max = max if max is not None else 180*u.deg

        def compute_constraint(self, times, observer, targets):
            vega = SkyCoord(ra=279.23473479*u.deg, dec=38.78368896*u.deg)

            # Calculate separation between target and vega
            # Targets are automatically converted to SkyCoord objects
            # by __call__ before compute_constraint is called.
            vega_separation = vega.separation(targets)

            # Return an array that is True where the target is observable and
            # False where it is not
            return (self.min < vega_separation) & (vega_separation < self.max)

    constraints = [VegaSeparationConstraint(min=5*u.deg, max=30*u.deg)]
    observability = is_observable(constraints, subaru, targets,
                                  time_range=time_range)

    assert all(observability == [False, False, True, False, False, False])


@pytest.mark.remote_data
def test_regression_airmass_141():
    subaru = Observer.at_site("Subaru")
    time = Time('2001-1-1 12:00')

    coord = SkyCoord(ra=16*u.hour, dec=20*u.deg)

    assert subaru.altaz(time, coord).alt < 0*u.deg
    # ok, it's below the horizon, so it *definitely* should fail an airmass
    # constraint of being above 2.  So both of these should give False:
    consmax = AirmassConstraint(2)
    consminmax = AirmassConstraint(2, 1)

    assert not consminmax(subaru, [coord], [time]).ravel()[0]
    # prior to 141 the above works, but the below FAILS
    assert not consmax(subaru, [coord], [time]).ravel()[0]


def test_months_observable():
    obs = Observer(latitude=0*u.deg, longitude=0*u.deg, elevation=0*u.m)

    coords = [SkyCoord(ra=0*u.hourangle, dec=0*u.deg),
              SkyCoord(ra=6*u.hourangle, dec=0*u.deg),
              SkyCoord(ra=12*u.hourangle, dec=0*u.deg),
              SkyCoord(ra=18*u.hourangle, dec=0*u.deg)]
    targets = [FixedTarget(coord=coord) for coord in coords]
    constraints = [AltitudeConstraint(min=80*u.deg),
                   AtNightConstraint.twilight_astronomical()]
    time_range = Time(['2014-01-01', '2014-12-31'])
    months = months_observable(constraints, obs, targets, time_range)

    should_be = [set({7, 8, 9, 10, 11, 12}), set({1, 2, 3, 10, 11, 12}),
                 set({1, 2, 3, 4, 5, 6}), set({4, 5, 6, 7, 8, 9})]

    assert months == should_be

    with pytest.warns(MissingConstraintWarning):
        constraints = [AtNightConstraint.twilight_astronomical()]
        months_observable(constraints, obs, targets, time_range)


def test_months_observable_never_observable():
    obs = Observer(latitude=0*u.deg, longitude=0*u.deg, elevation=0*u.m)
    # Never above 80 degrees altitude from the equator
    target = FixedTarget(SkyCoord(ra=6*u.hourangle, dec=-80*u.deg))
    constraints = [AltitudeConstraint(min=80*u.deg),
                   AtNightConstraint.twilight_astronomical()]
    time_range = Time(['2014-12-25', '2015-01-05'])
    for func in (months_observable, weeks_observable, days_observable):
        result = func(constraints, obs, [target], time_range)
        assert result == [set()]
        assert isinstance(result[0], set)


def test_observable_interval_across_new_year():
    obs = Observer(latitude=0*u.deg, longitude=0*u.deg, elevation=0*u.m)
    # Transits near local midnight in late December
    targets = [FixedTarget(SkyCoord(ra=6*u.hourangle, dec=0*u.deg)),
               FixedTarget(SkyCoord(ra=6*u.hourangle, dec=-80*u.deg))]
    constraints = [AltitudeConstraint(min=80*u.deg),
                   AtNightConstraint.twilight_astronomical()]
    time_range = Time(['2014-12-25', '2015-01-05'])

    # The range starts at midnight, in the night that began on Dec 24, and
    # ends at midnight, in the night that began on Jan 4.
    nights = {dt.date(2014, 12, 24) + dt.timedelta(days=n) for n in range(12)}
    assert days_observable(constraints, obs, targets, time_range) == [nights, set()]
    # Dec 29 2014 is the first day of ISO week 1 of 2015
    assert weeks_observable(constraints, obs, targets, time_range) == [
        {(2014, 52), (2015, 1)}, set()]
    assert months_observable(constraints, obs, targets, time_range) == [
        {12, 1}, set()]

    for interval, func in [('days', days_observable),
                           ('weeks', weeks_observable),
                           ('months', months_observable)]:
        assert (observable_interval(constraints, obs, targets, time_range,
                                    interval=interval) ==
                func(constraints, obs, targets, time_range))


def test_days_observable_local_nights():
    target = FixedTarget(SkyCoord(ra=6*u.hourangle, dec=0*u.deg))

    # Observable either side of 00:00 UTC, which is local midnight here
    obs = Observer(latitude=0*u.deg, longitude=0*u.deg, elevation=0*u.m)
    constraints = [AltitudeConstraint(min=80*u.deg),
                   AtNightConstraint.twilight_astronomical()]
    time_range = Time(['2014-12-24 20:00', '2014-12-25 04:00'])
    assert days_observable(constraints, obs, [target], time_range) == [
        {dt.date(2014, 12, 24)}]

    # Observable from about 09:30 to 18:00 UTC, i.e. one night in Brisbane
    # (UTC+10) that a UTC noon-to-noon split would cut in two
    obs = Observer(latitude=0*u.deg, longitude=150*u.deg, elevation=0*u.m,
                   timezone='Australia/Brisbane')
    constraints = [AltitudeConstraint(min=20*u.deg),
                   AtNightConstraint.twilight_astronomical()]
    time_range = Time(['2014-12-25 06:00', '2014-12-25 22:00'])
    assert days_observable(constraints, obs, [target], time_range) == [
        {dt.date(2014, 12, 25)}]
    assert weeks_observable(constraints, obs, [target], time_range) == [
        {(2014, 52)}]


def test_observable_interval_errors_and_warnings():
    obs = Observer(latitude=0*u.deg, longitude=0*u.deg, elevation=0*u.m)
    target = FixedTarget(SkyCoord(ra=6*u.hourangle, dec=0*u.deg))
    time_range = Time(['2014-12-25', '2014-12-26'])

    with pytest.raises(ValueError, match="interval must be one of"):
        observable_interval(AltitudeConstraint(min=80*u.deg), obs, [target],
                            time_range, interval='years')

    # The warning names the function that was called
    constraints = [AtNightConstraint.twilight_astronomical()]
    for func in (observable_interval, months_observable, weeks_observable,
                 days_observable):
        with pytest.warns(MissingConstraintWarning, match=func.__name__):
            func(constraints, obs, [target], time_range)


def test_current_year_time_range_includes_dec_31():
    times = time_grid_from_range(_current_year_time_range)
    year = _current_year_time_range[0].datetime.year
    assert times[0].datetime == dt.datetime(year, 1, 1)
    assert times[-1].datetime.date() == dt.date(year, 12, 31)


def test_rescale_minmax():
    a = np.array([2])
    rescaled = np.zeros(5)
    rescaled[0] = (min_best_rescale(a, 1, 6))[0]
    rescaled[1] = (max_best_rescale(a, 1, 6))[0]
    rescaled[2] = (max_best_rescale(a, 0, 1))[0]
    rescaled[3] = (min_best_rescale(a, 0, 1))[0]
    rescaled[4] = (max_best_rescale(a, 0, 1, greater_than_max=0))[0]
    assert all(np.array([0.8, 0.2, 1, 0, 0]) == rescaled)


constraint_tests = [
    AltitudeConstraint(),
    AirmassConstraint(2),
    AtNightConstraint(),
    SunAltitudeConstraint(min=-12*u.deg, max=-6*u.deg),
    SunAltitudeConstraint(boolean_constraint=False),
    SunSeparationConstraint(min=90*u.deg),
    MoonAltitudeConstraint(min=20*u.deg),
    MoonAltitudeConstraint(boolean_constraint=False),
    MoonSeparationConstraint(min=20*u.deg),
    MeridianSeparationConstraint(min=3*u.deg),
    HourAngleConstraint(),
    LocalTimeConstraint(min=dt.time(23, 50), max=dt.time(4, 8)),
    TimeConstraint(*Time(["2015-08-28 03:30", "2015-09-05 10:30"])),
    TimeConstraint(Time(["2015-08-28 03:00", "2015-09-15 18:00"]),
                   Time(["2015-08-28 04:00", "2015-09-15 19:00"])),
]


@pytest.mark.remote_data
@pytest.mark.parametrize('constraint', constraint_tests)
def test_regression_shapes(constraint):
    times = Time(["2015-08-28 03:30", "2015-09-05 10:30", "2015-09-15 18:35"])
    targets = get_skycoord([FixedTarget(SkyCoord(350.7*u.deg, 18.4*u.deg)),
                           FixedTarget(SkyCoord(260.7*u.deg, 22.4*u.deg))])
    lapalma = Observer.at_site('lapalma')

    assert constraint(lapalma, targets[:, np.newaxis], times).shape == (2, 3)
    assert constraint(lapalma, targets[0], times).shape == (3,)
    assert np.array(constraint(lapalma, targets[0], times[0])).shape == ()
    assert np.array(constraint(lapalma, targets, times[0])).shape == (2,)
    with pytest.raises(ValueError):
        constraint(lapalma, targets, times)


@pytest.mark.remote_data
def test_caches_shapes():
    times = Time([2457884.43350526, 2457884.5029497, 2457884.57239415], format='jd')
    m31 = SkyCoord(10.6847929*u.deg, 41.269065*u.deg)
    ippeg = SkyCoord(350.785625*u.deg, 18.416472*u.deg)
    htcas = SkyCoord(17.5566667*u.deg, 60.0752778*u.deg)
    targets = get_skycoord([m31, ippeg, htcas])
    observer = Observer.at_site('lapalma')
    ac = AltitudeConstraint(min=30*u.deg)
    assert ac(observer, targets, times, grid_times_targets=True).shape == (3, 3)
    assert ac(observer, targets, times, grid_times_targets=False).shape == (3,)


@pytest.mark.remote_data
def test_eclipses():
    subaru = Observer.at_site("Subaru")

    epoch = Time('2016-01-01')
    period = 3 * u.day
    duration = 1 * u.hour
    eclipsing_system = EclipsingSystem(primary_eclipse_time=epoch, orbital_period=period,
                                       duration=duration, name='test system')
    pec = PrimaryEclipseConstraint(eclipsing_system)
    times = Time(['2016-01-01 00:00', '2016-01-01 03:00', '2016-01-02 12:00'])
    assert np.all(np.array([True, False, False]) == pec(subaru, None, times))

    sec = SecondaryEclipseConstraint(eclipsing_system)
    times = Time(['2016-01-01 00:00', '2016-01-01 03:00', '2016-01-02 12:00'])
    assert np.all(np.array([False, False, True]) == sec(subaru, None, times))

    pc = PhaseConstraint(eclipsing_system, min=0.2, max=0.5)
    times = Time(['2016-01-01 00:00', '2016-01-02 12:00', '2016-01-02 14:00'])
    assert np.all(np.array([False, True, False]) == pc(subaru, None, times))

    # min and max default to the full phase range
    for kwargs in [{}, {'min': 0.2}, {'max': 0.5}]:
        pc = PhaseConstraint(eclipsing_system, **kwargs)
        expected = ((pc.min <= eclipsing_system.phase(times)) &
                    (eclipsing_system.phase(times) <= pc.max))
        assert np.all(expected == pc(subaru, None, times))
    pc = PhaseConstraint(eclipsing_system)
    assert (pc.min, pc.max) == (0.0, 1.0)
    assert np.all(pc(subaru, None, times))

    for kwargs in [{'min': -0.1}, {'max': 1.1}, {'min': 2, 'max': 0.5}]:
        with pytest.raises(ValueError, match='within the interval'):
            PhaseConstraint(eclipsing_system, **kwargs)


def test_event_observable():

    epoch = Time(2452826.628514, format='jd')
    period = 3.52474859 * u.day
    duration = 0.1277 * u.day

    hd209458 = EclipsingSystem(primary_eclipse_time=epoch, orbital_period=period, duration=duration,
                               name='HD 209458 b')
    observing_time = Time('2017-09-15 10:20')

    apo = site_observer('APO')

    target = FixedTarget(SkyCoord('22h03m10.77s', '+18d53m03.5s'), name="HD 209458")
    n_transits = 100  # This is the roughly number of transits per year
    ing_egr = hd209458.next_primary_ingress_egress_time(observing_time,
                                                        n_eclipses=n_transits)
    constraints = [AltitudeConstraint(min=0*u.deg), AtNightConstraint()]
    observable = is_event_observable(constraints, apo, target,
                                     times_ingress_egress=ing_egr)

    # This answer was validated against the Czech Exoplanet Transit Database
    # transit prediction service, at:
    # http://var2.astro.cz/ETD/predict_detail.php?delka=254.1797222222222&submit=submit&sirka=32.780277777777776&STARNAME=HD209458&PLANET=b
    # There is some disagreement, as the ETD considers some transits which begin
    # before sunset or after sunrise to be observable.
    cetd_answer = [[False, False, False, True, False, True, False, True, False,
                    True, False, True, False, False, False, False, False, False,
                    False, False, False, False, True, False, True, False, False,
                    False, False, False, False, False, False, False, False, False,
                    False, False, False, False, False, False, False, False, False,
                    False, False, False, False, False, False, False, False, False,
                    False, False, False, True, False, False, False, False, False,
                    False, False, False, False, False, False, False, False, False,
                    True, False, True, False, False, False, False, False, False,
                    False, False, False, False, False, False, True, False, True,
                    False, True, False, True, False, True, False, True, False,
                    False]]

    assert np.all(observable == np.array(cetd_answer))


def test_solar_altitude_cache_respects_atmosphere():
    """
    Cached solar altitudes are not reused for other refraction settings.
    """
    times = Time('2026-03-01 01:00') + np.linspace(-30, 30, 5)*u.min

    def fresh_altitudes(force_pressure_zero):
        observer = site_observer('APO', pressure=1*u.bar, temperature=10*u.deg_C)
        constraint = AtNightConstraint(force_pressure_zero=force_pressure_zero)
        return constraint._get_solar_altitudes(times, observer, None)

    without_refraction = fresh_altitudes(True)
    with_refraction = fresh_altitudes(False)
    assert np.all(with_refraction > without_refraction)

    # Evaluating both on the same observer gives each its own result,
    # in either order
    for order in [(True, False), (False, True)]:
        observer = site_observer('APO', pressure=1*u.bar, temperature=10*u.deg_C)
        for force_pressure_zero in order:
            altitude = AtNightConstraint(force_pressure_zero=force_pressure_zero
                                         )._get_solar_altitudes(times, observer, None)
            expected = without_refraction if force_pressure_zero else with_refraction
            assert_quantity_allclose(altitude, expected)

    # Changing the observer's pressure is not hidden by the cache either
    observer = site_observer('APO', pressure=1*u.bar, temperature=10*u.deg_C)
    constraint = AtNightConstraint(force_pressure_zero=False)
    assert_quantity_allclose(constraint._get_solar_altitudes(times, observer, None),
                             with_refraction)
    observer.pressure = 0*u.bar
    assert_quantity_allclose(constraint._get_solar_altitudes(times, observer, None),
                             without_refraction)


def test_altaz_cache_respects_atmosphere():
    """
    Cached target altitudes are not reused after the observer's pressure
    changes.
    """
    times = Time('2026-03-01 06:00') + np.linspace(0, 2, 5)*u.hour
    observer = site_observer('APO', pressure=1*u.bar, temperature=10*u.deg_C)
    target = FixedTarget(SkyCoord(10*u.deg, 5*u.deg), name='low')
    refracted = _get_altaz(times, observer, target)['altaz'].alt
    unrefracted = _get_altaz(times, observer, target,
                             force_zero_pressure=True)['altaz'].alt
    assert np.all(refracted > unrefracted)
    observer.pressure = 0*u.bar
    assert_quantity_allclose(_get_altaz(times, observer, target)['altaz'].alt,
                             unrefracted)


def test_at_night_max_solar_altitude_units():
    """
    ``max_solar_altitude`` is checked for angle units when the constraint is
    created.
    """
    assert AtNightConstraint(max_solar_altitude=-0.2*u.rad).max_solar_altitude.unit == u.rad
    with pytest.raises(TypeError):
        AtNightConstraint(max_solar_altitude=-6)
    with pytest.raises(u.UnitsError):
        AtNightConstraint(max_solar_altitude=-6*u.m)


def test_sun_altitude():
    observer = site_observer('APO')
    times = Time('2026-03-01 00:00') + np.linspace(0, 24, 49)*u.hour
    altitude = observer.sun_altaz(times).alt

    def check(expected, **kwargs):
        result = SunAltitudeConstraint(**kwargs)(observer, None, times=times)
        np.testing.assert_array_equal(result, expected)
        assert result.any()

    check(np.ones(len(times), bool))
    check(altitude >= 0*u.deg, min=0*u.deg)
    check(altitude <= -6*u.deg, max=-6*u.deg)
    check((altitude >= -12*u.deg) & (altitude <= 10*u.deg),
          min=-12*u.deg, max=10*u.deg)
    # The limits may be in any angle unit
    check(altitude >= 0.1*u.rad, min=0.1*u.rad)


def test_sun_altitude_score():
    """
    The score goes from 1 at ``min`` to 0 at ``max``, and is 0 outside.
    """
    observer = site_observer('APO')
    times = Time('2026-03-01 00:00') + np.linspace(0, 24, 49)*u.hour
    altitude = observer.sun_altaz(times).alt.to_value(u.deg)
    constraint = SunAltitudeConstraint(min=-18*u.deg, max=10*u.deg,
                                       boolean_constraint=False)
    expected = np.where((altitude >= -18) & (altitude <= 10),
                        (10 - altitude) / 28, 0)
    result = constraint(observer, None, times=times)
    assert_allclose(result, expected)
    assert np.ptp(result) > 0.5
    # A scalar time gives a scalar score
    assert_allclose(constraint.compute_constraint(times[0], observer, None), expected[0])


def test_sun_altitude_invalid_limits():
    with pytest.raises(ValueError, match='must not be greater'):
        SunAltitudeConstraint(min=0*u.deg, max=-6*u.deg)
    with pytest.raises(ValueError, match='must not be greater'):
        SunAltitudeConstraint(min=95*u.deg)
    with pytest.raises(ValueError, match='must not be greater'):
        SunAltitudeConstraint(max=-95*u.deg)
    with pytest.raises(ValueError, match='must be less'):
        SunAltitudeConstraint(min=0*u.deg, max=0*u.deg, boolean_constraint=False)
    with pytest.raises(ValueError, match='must be less'):
        SunAltitudeConstraint(min=90*u.deg, boolean_constraint=False)
    with pytest.raises(ValueError, match='must be less'):
        SunAltitudeConstraint(max=-90*u.deg, boolean_constraint=False)
    with pytest.raises(TypeError):
        SunAltitudeConstraint(min=-6)
    with pytest.raises(u.UnitsError):
        SunAltitudeConstraint(max=1*u.m)


def test_at_night_max_solar_altitude_can_be_changed():
    observer = site_observer('APO')
    times = Time('2026-03-01 00:00') + np.linspace(0, 24, 49)*u.hour
    constraint = AtNightConstraint()
    constraint.max_solar_altitude = -18*u.deg
    expected = AtNightConstraint.twilight_astronomical()(observer, None, times=times)
    np.testing.assert_array_equal(constraint(observer, None, times=times), expected)


def test_moon_altitude():
    observer = site_observer('LCO')
    times = Time('2015-08-28 00:00') + np.linspace(0, 24, 49)*u.hour
    altitude = observer.moon_altaz(times).alt

    def check(expected, **kwargs):
        result = MoonAltitudeConstraint(**kwargs)(observer, None, times=times)
        np.testing.assert_array_equal(result, expected)
        assert result.any()

    check(np.ones(len(times), bool))
    check(altitude >= 20*u.deg, min=20*u.deg)
    check(altitude <= 0*u.deg, max=0*u.deg)
    check((altitude >= 10*u.deg) & (altitude <= 30*u.deg),
          min=10*u.deg, max=30*u.deg)

    # The score goes from 1 at ``min`` to 0 at ``max``, and is 0 outside
    constraint = MoonAltitudeConstraint(min=0*u.deg, max=60*u.deg,
                                        boolean_constraint=False)
    alt = altitude.to_value(u.deg)
    expected = np.where((alt >= 0) & (alt <= 60), (60 - alt) / 60, 0)
    assert_allclose(constraint(observer, None, times=times), expected, atol=1e-12)

    with pytest.raises(ValueError, match='must not be greater'):
        MoonAltitudeConstraint(min=30*u.deg, max=10*u.deg)


def test_moon_altitude_uses_ephemeris(monkeypatch):
    calls = []
    original_moon_altaz = Observer.moon_altaz

    def moon_altaz(self, time, ephemeris=None):
        calls.append(ephemeris)
        return original_moon_altaz(self, time)

    monkeypatch.setattr(Observer, 'moon_altaz', moon_altaz)
    monkeypatch.setattr(constraints_module, 'moon_illumination',
                        lambda times, **kwargs: np.zeros(times.shape))
    times = Time(['2015-08-28 00:00', '2015-08-28 06:00'])
    MoonAltitudeConstraint(min=0*u.deg, ephemeris='de432s')(
        site_observer('LCO'), None, times=times)
    assert calls == ['de432s']


def test_moon_illumination_uses_ephemeris(monkeypatch):
    """
    ``MoonIlluminationConstraint`` passes its ``ephemeris`` on to the Moon
    position and illumination calculations, and caches per ephemeris.
    """
    calls = []
    original_moon_altaz = Observer.moon_altaz
    original_moon_illumination = constraints_module.moon_illumination

    def moon_altaz(self, time, ephemeris=None):
        calls.append(('altaz', ephemeris))
        return original_moon_altaz(self, time, ephemeris='builtin')

    def moon_illumination(time, ephemeris=None, observer=None):
        calls.append(('illumination', ephemeris))
        return original_moon_illumination(time, ephemeris='builtin', observer=observer)

    monkeypatch.setattr(Observer, 'moon_altaz', moon_altaz)
    monkeypatch.setattr(constraints_module, 'moon_illumination', moon_illumination)

    times = Time(["2015-08-28 03:30", "2015-09-05 10:30"])
    apo = site_observer('APO')
    expected = MoonIlluminationConstraint(min=0.2, max=0.8)(apo, None, times=times)
    assert calls == [('altaz', None), ('illumination', None)]

    calls.clear()
    result = MoonIlluminationConstraint(min=0.2, max=0.8, ephemeris='my-ephemeris')(
        apo, None, times=times)
    assert calls == [('altaz', 'my-ephemeris'), ('illumination', 'my-ephemeris')]
    assert np.all(result == expected)


def test_moon_illumination_moon_alt_limit():
    """
    ``moon_alt_limit`` sets the altitude below which the Moon is down: ``max``
    alone then always passes, and ``min`` never does.
    """
    # The Moon is 96%, 98% and 50% illuminated, at altitudes of about
    # 73, -25 and 43 deg
    times = Time(["2015-08-28 03:30", "2015-08-28 12:00", "2015-09-05 10:30"])
    lco = site_observer('LCO')

    def check(constraint, expected):
        assert constraint(lco, None, times=times).tolist() == expected

    # default: the horizon
    check(MoonIlluminationConstraint(max=0.8), [False, True, True])
    check(MoonIlluminationConstraint(min=0.2), [True, False, True])
    check(MoonIlluminationConstraint(min=0.2, max=0.99), [True, False, True])

    # a limit below the Moon's altitude at the second time: the Moon is up
    limit = -30*u.deg
    check(MoonIlluminationConstraint(max=0.8, moon_alt_limit=limit), [False, False, True])
    check(MoonIlluminationConstraint(min=0.2, moon_alt_limit=limit), [True, True, True])
    check(MoonIlluminationConstraint(min=0.2, max=0.99, moon_alt_limit=limit),
          [True, True, True])

    # a limit above the Moon's altitude at the third time: the Moon is down
    limit = 50*u.deg
    check(MoonIlluminationConstraint.dark(moon_alt_limit=limit), [False, True, True])
    check(MoonIlluminationConstraint.grey(moon_alt_limit=limit), [False, False, False])
    check(MoonIlluminationConstraint.bright(moon_alt_limit=limit), [True, False, False])

    with pytest.raises(TypeError):
        MoonIlluminationConstraint(max=0.25, moon_alt_limit=-5)
    with pytest.raises(u.UnitsError):
        MoonIlluminationConstraint(max=0.25, moon_alt_limit=5*u.m)
    with pytest.raises(ValueError, match="MoonIlluminationConstraint"):
        MoonIlluminationConstraint()(lco, None, times=times)


def test_altitude_constraint_score_is_array():
    """
    The non-boolean ``AltitudeConstraint`` returns a plain array of scores,
    like the other constraints.
    """
    times = Time('2026-03-01 06:00') + np.linspace(0, 4, 5)*u.hour
    apo = site_observer('APO')
    constraint = AltitudeConstraint(10*u.deg, 80*u.deg, boolean_constraint=False)
    score = constraint(apo, vega, times=times)
    assert type(score) is np.ndarray

    alt = apo.altaz(times, vega).alt
    assert_allclose(score, max_best_rescale(alt.to_value(u.deg), 10, 80,
                                            greater_than_max=0))
