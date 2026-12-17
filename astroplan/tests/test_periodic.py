import astropy.units as u
import numpy as np
import pytest
from astropy.time import Time
from numpy.testing import assert_allclose

from astroplan.periodic import PeriodicEvent, EclipsingSystem

PRECISION = 0.00001  # days


def test_phase():
    epoch = Time('2016-01-01 00:00')
    period = 3*u.day
    duration = 1*u.hour
    pe = PeriodicEvent(epoch=epoch, period=period, duration=duration,
                       name='test event')

    assert pe.phase(Time('2016-01-02 12:00')) == 0.5
    assert pe.phase(Time('2016-01-04 00:00')) == 0.0


def test_primary_secondary_eclipse():
    epoch = Time('2016-01-01 00:00')
    period = 3*u.day
    duration = 1*u.hour
    es = EclipsingSystem(primary_eclipse_time=epoch, orbital_period=period, duration=duration,
                         name='test event')

    ap_primary = es.next_primary_eclipse_time(epoch)
    ap_secondary = es.next_secondary_eclipse_time(epoch)

    soln_primary = Time(['2016-01-04 00:00'])
    soln_secondary = Time(['2016-01-02 12:00'])

    # Tolerance of 1 second
    assert_allclose([ap_primary.jd, ap_secondary.jd],
                    [soln_primary.jd, soln_secondary.jd], atol=PRECISION)


def test_out_of_eclipse():
    epoch = Time('2016-01-01 00:00')
    period = 3*u.day
    duration = 1*u.hour
    es = EclipsingSystem(primary_eclipse_time=epoch, orbital_period=period, duration=duration,
                         name='test event')

    test_times = Time(['2016-01-01 06:00', '2016-01-02 12:00',
                       '2016-01-04 00:00', '2016-01-05 00:00'])

    assert np.all(es.out_of_eclipse(test_times) ==
                  np.array([True, False, False, True]))


def test_next_eclipse():
    epoch = Time('2016-01-01 00:00')
    period = 3*u.day
    duration = 1*u.hour
    es = EclipsingSystem(primary_eclipse_time=epoch, orbital_period=period, duration=duration,
                         name='test event')

    test_time = epoch + period + 0.1*u.min
    ap_next_primary = es.next_primary_eclipse_time(test_time)
    ap_next_secondary = es.next_secondary_eclipse_time(test_time)

    soln_next_primary = Time(['2016-01-07 00:00'])
    soln_next_secondary = Time(['2016-01-05 12:00'])

    # Tolerance of 1 second
    assert_allclose([ap_next_primary.jd, ap_next_secondary.jd],
                    [soln_next_primary.jd, soln_next_secondary.jd],
                    atol=PRECISION)


def test_primary_ingress():
    epoch = Time('2016-01-01 00:00')
    period = 3*u.day
    duration = 1*u.hour
    es = EclipsingSystem(primary_eclipse_time=epoch, orbital_period=period, duration=duration,
                         name='test event')

    test_time = epoch + 0.1*u.min
    ap_next_ing_egr_0 = es.next_primary_ingress_egress_time(test_time)
    ap_next_ing_egr_1 = es.next_primary_ingress_egress_time(test_time, n_eclipses=3)

    soln_next_ing_egr_0 = Time([['2016-01-03 23:30', '2016-01-04 00:30']])
    soln_next_ing_egr_1 = Time([['2016-01-03 23:30', '2016-01-04 00:30'],
                                ['2016-01-06 23:30', '2016-01-07 00:30'],
                                ['2016-01-09 23:30', '2016-01-10 00:30']])

    # Tolerance of 1 second
    assert_allclose(ap_next_ing_egr_0.jd, soln_next_ing_egr_0.jd,
                    atol=PRECISION)
    assert_allclose(ap_next_ing_egr_1.jd, soln_next_ing_egr_1.jd,
                    atol=PRECISION)


def test_next_secondary_eclipse_eccentric():
    epoch = Time('2016-01-01 00:00')
    period = 10*u.day
    duration = 2*u.hour
    es = EclipsingSystem(primary_eclipse_time=epoch, orbital_period=period,
                         duration=duration, eccentricity=0.1,
                         argument_of_periapsis=0)

    for test_time in [epoch + 1*u.day, epoch + 5.5*u.day, epoch + 8*u.day]:
        mid = es.next_secondary_eclipse_time(test_time)
        assert test_time < mid[0] <= test_time + period
        assert es.in_secondary_eclipse(mid)
        ing_egr = es.next_secondary_ingress_egress_time(test_time)
        assert es.in_secondary_eclipse(ing_egr[0, 0] + 1*u.min)
        assert es.in_secondary_eclipse(ing_egr[0, 1] - 1*u.min)

    # For e*cos(omega) < -pi/4 the first-order phase is negative; the next
    # eclipse must still come after test_time.
    es = EclipsingSystem(primary_eclipse_time=epoch, orbital_period=period,
                         duration=duration, eccentricity=0.95,
                         argument_of_periapsis=np.pi)
    test_time = epoch + 9*u.day
    mid = es.next_secondary_eclipse_time(test_time)
    assert test_time < mid[0] <= test_time + period
    assert es.in_secondary_eclipse(mid)

    # e*cos(omega) = pi/4 puts the secondary at phase 1, so its window
    # straddles phase 0/1.
    es = EclipsingSystem(primary_eclipse_time=epoch, orbital_period=period,
                         duration=duration, eccentricity=0.8,
                         argument_of_periapsis=np.arccos(np.pi/4/0.8))
    ing_egr = es.next_secondary_ingress_egress_time(epoch + 1*u.day)
    assert es.in_secondary_eclipse(ing_egr[0, 0] + 1*u.min)
    assert es.in_secondary_eclipse(ing_egr[0, 1] - 1*u.min)
    assert not es.in_secondary_eclipse(ing_egr[0, 0] - 1*u.min)
    assert not es.in_secondary_eclipse(ing_egr[0, 1] + 1*u.min)


def test_next_eclipse_times_array_input():
    """
    With an array ``time``, the next eclipse methods give the next
    ``n_eclipses`` events after each time (#690).
    """
    epoch = Time('2016-01-01 00:00')
    period = 10*u.day
    es = EclipsingSystem(primary_eclipse_time=epoch, orbital_period=period,
                         duration=2*u.hour)
    times = epoch + [1, 6]*u.day

    primary = es.next_primary_eclipse_time(times, n_eclipses=2)
    assert primary.shape == (2, 2)
    assert_allclose(primary.jd, (epoch + [[10, 20], [10, 20]]*u.day).jd)

    secondary = es.next_secondary_eclipse_time(times, n_eclipses=3)
    assert secondary.shape == (2, 3)
    assert_allclose(secondary.jd,
                    (epoch + [[5, 15, 25], [15, 25, 35]]*u.day).jd)

    # Each element matches the scalar result, for 2D input too, also for an
    # eccentric orbit
    es_ecc = EclipsingSystem(primary_eclipse_time=epoch, orbital_period=period,
                             duration=2*u.hour, eccentricity=0.3,
                             argument_of_periapsis=0.5)
    times_2d = epoch + np.arange(0, 12, 2).reshape(2, 3)*u.day
    for system in [es, es_ecc]:
        for method, shape in [('next_primary_eclipse_time', (2, 3, 4)),
                              ('next_secondary_eclipse_time', (2, 3, 4)),
                              ('next_primary_ingress_egress_time', (2, 3, 4, 2)),
                              ('next_secondary_ingress_egress_time', (2, 3, 4, 2))]:
            result = getattr(system, method)(times_2d, n_eclipses=4)
            assert result.shape == shape
            for idx in np.ndindex(times_2d.shape):
                expected = getattr(system, method)(times_2d[idx], n_eclipses=4)
                assert_allclose(result[idx].jd, expected.jd, rtol=0, atol=1e-9)

    # Scalar input keeps its shape
    assert es.next_primary_eclipse_time(epoch).shape == (1,)
    assert es.next_secondary_ingress_egress_time(epoch, n_eclipses=3).shape == (3, 2)


def test_next_eclipse_table():
    """
    ``next_eclipse`` merges primary and secondary eclipses in order of time.
    """
    epoch = Time('2016-01-01 00:00')
    es = EclipsingSystem(primary_eclipse_time=epoch, orbital_period=10*u.day,
                         duration=2*u.hour)

    eclipses = es.next_eclipse(epoch + 1*u.day, n_eclipses=3)
    assert eclipses.colnames == ['time', 'eclipse']
    assert list(eclipses['eclipse']) == ['secondary', 'primary', 'secondary']
    assert_allclose((eclipses['time'] - epoch).to_value(u.day), [5, 10, 15])

    eclipses = es.next_eclipse(epoch + 6*u.day)
    assert list(eclipses['eclipse']) == ['primary']
    assert_allclose((eclipses['time'] - epoch).to_value(u.day), [10])

    with pytest.raises(ValueError, match='scalar'):
        es.next_eclipse(epoch + [1, 6]*u.day)


def test_next_eclipse_eccentric():
    """
    The times match those of the separate methods for an eccentric orbit.
    """
    epoch = Time('2016-01-01 00:00')
    es = EclipsingSystem(primary_eclipse_time=epoch, orbital_period=10*u.day,
                         duration=2*u.hour, eccentricity=0.3,
                         argument_of_periapsis=0.5)
    time = epoch + 3*u.day
    eclipses = es.next_eclipse(time, n_eclipses=6)
    assert np.all(np.diff(eclipses['time'].jd) > 0)
    for kind, method in [('primary', es.next_primary_eclipse_time),
                         ('secondary', es.next_secondary_eclipse_time)]:
        selected = eclipses['time'][eclipses['eclipse'] == kind]
        assert_allclose(selected.jd, method(time, n_eclipses=3).jd, rtol=0, atol=1e-9)
