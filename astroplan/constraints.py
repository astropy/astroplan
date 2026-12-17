# Licensed under a 3-clause BSD style license - see LICENSE.rst
"""
Specify and evaluate constraints to determine which targets are observable for
an observer.
"""

# Standard library
import datetime
import time
import warnings
from abc import ABCMeta, abstractmethod

# Third-party
import astropy.units as u
import numpy as np
from astropy import table
from astropy.coordinates import Angle, Galactic, SkyCoord, solar_system_ephemeris
from astropy.time import Time
from numpy.lib.stride_tricks import as_strided

# Package
from .exceptions import MissingConstraintWarning
from .moon import moon_illumination
from .target import get_skycoord
from .utils import time_grid_from_range, _make_cache_key

__all__ = ["AltitudeConstraint", "AirmassConstraint", "AtNightConstraint",
           "is_observable", "is_always_observable", "time_grid_from_range",
           "GalacticLatitudeConstraint", "SunAltitudeConstraint",
           "SunSeparationConstraint",
           "MoonAltitudeConstraint",
           "MoonSeparationConstraint", "MoonIlluminationConstraint",
           "LocalTimeConstraint", "PrimaryEclipseConstraint",
           "SecondaryEclipseConstraint", "Constraint", "TimeConstraint",
           "observability_table", "months_observable", "max_best_rescale",
           "observable_interval", "weeks_observable", "days_observable",
           "min_best_rescale", "PhaseConstraint", "is_event_observable",
           "MeridianSeparationConstraint", "HourAngleConstraint"]

_current_year = time.localtime().tm_year  # needed for backward compatibility
_current_year_time_range = Time(  # needed for backward compatibility
    [str(_current_year) + '-01-01',
     str(_current_year + 1) + '-01-01']
)


def _atmosphere_cache_key(observer, force_zero_pressure=False):
    """
    Make a hashable key from the atmospheric settings of ``observer`` used for
    refraction, so cached altitudes computed with other settings are not reused.
    """
    def hashable(value):
        if value is None:
            return None
        value = u.Quantity(value)
        return (float(value.value), value.unit.to_string())

    pressure = 0 if force_zero_pressure else observer.pressure
    return (hashable(pressure), hashable(observer.temperature),
            hashable(observer.relative_humidity))


def _get_altaz(times, observer, targets, force_zero_pressure=False):
    """
    Calculate alt/az for ``targets`` at ``times`` for ``observer``.

    Cache the result on the ``observer`` object.

    Parameters
    ----------
    times : `~astropy.time.Time`
        Array of times on which to test the constraint.
    observer : `~astroplan.Observer`
        The observer for which to compute alt/az coordinates.
    targets : {list, `~astropy.coordinates.SkyCoord`, `~astroplan.FixedTarget`}
        Target or list of targets.
    force_zero_pressure : bool, optional
        Forcefully use 0 pressure. Default is `False`.

    Returns
    -------
    altaz_dict : dict
        Dictionary containing two key-value pairs. (1) 'times' contains the
        times for the alt/az computations, (2) 'altaz' contains the
        corresponding alt/az coordinates at those times.
    """
    if not hasattr(observer, '_altaz_cache'):
        observer._altaz_cache = {}

    # convert times, targets and atmospheric settings to tuple for hashing
    aakey = (_make_cache_key(times, targets)
             + _atmosphere_cache_key(observer, force_zero_pressure))

    if aakey not in observer._altaz_cache:
        try:
            if force_zero_pressure:
                observer_old_pressure = observer.pressure
                observer.pressure = 0

            altaz = observer.altaz(times, targets, grid_times_targets=False)
            observer._altaz_cache[aakey] = dict(times=times,
                                                altaz=altaz)
        finally:
            if force_zero_pressure:
                observer.pressure = observer_old_pressure

    return observer._altaz_cache[aakey]


def _get_moon_data(times, observer, force_zero_pressure=False, ephemeris=None):
    """
    Calculate moon alt/az and illumination for an array of times for
    ``observer``.

    Cache the result on the ``observer`` object.

    Parameters
    ----------
    times : `~astropy.time.Time`
        Array of times on which to test the constraint.
    observer : `~astroplan.Observer`
        The observer for which to compute lunar data.
    force_zero_pressure : bool
        Forcefully use 0 pressure.
    ephemeris : str, optional
        Ephemeris to use.  If not given, use the one set with
        `~astropy.coordinates.solar_system_ephemeris`.

    Returns
    -------
    moon_dict : dict
        Dictionary containing three key-value pairs. (1) 'times' contains the
        times for the computations, (2) 'altaz' contains the
        corresponding alt/az coordinates at those times and (3) 'illum' contains
        the moon illumination for those times.
    """
    if not hasattr(observer, '_moon_cache'):
        observer._moon_cache = {}

    # convert times, atmospheric settings and ephemeris to tuple for hashing
    aakey = (_make_cache_key(times, 'moon')
             + _atmosphere_cache_key(observer, force_zero_pressure)
             + (ephemeris or solar_system_ephemeris.get(),))

    if aakey not in observer._moon_cache:
        try:
            if force_zero_pressure:
                observer_old_pressure = observer.pressure
                observer.pressure = 0

            altaz = observer.moon_altaz(times, ephemeris=ephemeris)
            illumination = np.array(moon_illumination(times, ephemeris=ephemeris,
                                                      observer=observer))
            observer._moon_cache[aakey] = dict(times=times,
                                               illum=illumination,
                                               altaz=altaz)
        finally:
            if force_zero_pressure:
                observer.pressure = observer_old_pressure

    return observer._moon_cache[aakey]


def _get_meridian_transit_times(times, observer, targets):
    """
    Calculate nearest meridian transit for an array of times for ``targets``
    and ``observer``.

    Cache the result on the ``observer`` object.

    Parameters
    ----------
    times : `~astropy.time.Time`
        Array of times on which to test the constraint
    observer : `~astroplan.Observer`
        The observer for which to compute meridian transit times.
    targets : {list, `~astropy.coordinates.SkyCoord`, `~astroplan.FixedTarget`}
        Target or list of targets

    Returns
    -------
    time_dict : dict
        Dictionary containing a key-value pair. 'times' contains the
        meridian_transit times.
    """
    if not hasattr(observer, '_meridian_transit_cache'):
        observer._meridian_transit_cache = {}

    # convert times to tuple for hashing
    aakey = _make_cache_key(times, targets)

    if aakey not in observer._meridian_transit_cache:
        meridian_transit_times = observer.target_meridian_transit_time(times, targets)
        observer._meridian_transit_cache[aakey] = dict(times=meridian_transit_times)

    return observer._meridian_transit_cache[aakey]


@abstractmethod
class Constraint:
    """
    Abstract class for objects defining observational constraints.
    """
    __metaclass__ = ABCMeta

    def __call__(self, observer, targets, times=None,
                 time_range=None, time_grid_resolution=0.5*u.hour,
                 grid_times_targets=False):
        """
        Compute the constraint for this class.

        Parameters
        ----------
        observer : `~astroplan.Observer`
            The observation location from which to apply the constraints.

        targets : sequence of `~astroplan.Target` or `~astropy.coordinates.SkyCoord`
            The targets on which to apply the constraints.
        times : `~astropy.time.Time` (optional)
            The times to compute the constraint.
        time_range : `~astropy.time.Time` (length = 2) (optional)
            Lower and upper bounds on time sequence.
            Only used when ``times`` is not provided.
        time_grid_resolution : `~astropy.units.Quantity`
            Time-grid spacing.
        grid_times_targets : bool
            If True, grids the constraint result with targets along the first
            index and times along the second. Otherwise, we rely on broadcasting
            the shapes together using standard numpy rules.

        Returns
        -------
        constraint_result : array or scalar of float or bool
            The constraint values. If 2D, targets are along the first index and
            times along the second.
        """
        if times is None and time_range is not None:
            times = time_grid_from_range(time_range,
                                         time_resolution=time_grid_resolution)

        # TODO: broadcasting operations in _preprocess_inputs are relatively slow
        # but there is potential for huge speedup if the end user
        # disables gridding and re-shapes the coords themselves
        # prior to evaluating multiple constraints.
        times, targets = observer._preprocess_inputs(
            times, targets, grid_times_targets=grid_times_targets
        )

        result = self.compute_constraint(times, observer, targets)

        # make sure the output has the same shape as would result from
        # broadcasting times and targets against each other
        if targets is not None:
            # broadcasting times v targets is slow due to
            # complex nature of these objects. We make
            # to simple numpy arrays of the same shape and
            # broadcast these to find the correct shape
            shp1, shp2 = times.shape, targets.shape
            x = np.array([1])
            a = as_strided(x, shape=shp1, strides=[0] * len(shp1))
            b = as_strided(x, shape=shp2, strides=[0] * len(shp2))
            output_shape = np.broadcast(a, b).shape
            if output_shape != np.array(result).shape:
                result = np.broadcast_to(result, output_shape)

        return result

    @abstractmethod
    def compute_constraint(self, times, observer, targets):
        """
        Actually do the real work of computing the constraint.  Subclasses
        override this.

        Parameters
        ----------
        times : `~astropy.time.Time`
            The times to compute the constraint
        observer : `~astroplan.Observer`
            The observation location from which to apply the constraints.
        targets : `~astropy.coordinates.SkyCoord` or `None`
            The preprocessed target coordinates on which to apply the
            constraints.

        Returns
        -------
        constraint_result : array or scalar of float or bool
            The constraint values, broadcastable to the combined shape of
            ``targets`` and ``times`` (2D with targets along the first index
            and times along the second when gridded).
        """
        # Should be implemented on each subclass of Constraint
        raise NotImplementedError


class AltitudeConstraint(Constraint):
    """
    Constrain the altitude of the target.

    .. note::
        This can misbehave if you try to constrain negative altitudes, as
        the `~astropy.coordinates.AltAz` frame tends to mishandle negative
        altitudes.

    Parameters
    ----------
    min : `~astropy.units.Quantity` or `None`
        Minimum altitude of the target (inclusive). `None` indicates no limit.
    max : `~astropy.units.Quantity` or `None`
        Maximum altitude of the target (inclusive). `None` indicates no limit.
    boolean_constraint : bool
        If True, the constraint is treated as a boolean (True for within the
        limits and False for outside).  If False, the constraint returns a
        float on [0, 1], where 0 is the min altitude and 1 is the max.
    """

    def __init__(self, min=None, max=None, boolean_constraint=True):
        if min is None:
            self.min = -90*u.deg
        else:
            self.min = min
        if max is None:
            self.max = 90*u.deg
        else:
            self.max = max

        self.boolean_constraint = boolean_constraint

    def compute_constraint(self, times, observer, targets):
        cached_altaz = _get_altaz(times, observer, targets)
        alt = cached_altaz['altaz'].alt
        if self.boolean_constraint:
            lowermask = self.min <= alt
            uppermask = alt <= self.max
            return lowermask & uppermask
        else:
            return max_best_rescale(alt.to_value(u.deg), self.min.to_value(u.deg),
                                    self.max.to_value(u.deg), greater_than_max=0)


class AirmassConstraint(AltitudeConstraint):
    """
    Constrain the airmass of a target.

    In the current implementation the airmass is approximated by the secant of
    the zenith angle.

    .. note::
        The ``max`` and ``min`` arguments appear in the order (max, min)
        in this initializer to support the common case for users who care
        about the upper limit on the airmass (``max``) and not the lower
        limit.

    Parameters
    ----------
    max : float or `None`
        Maximum airmass of the target. `None` indicates no limit (must be
        specified when ``boolean_constraint=False``).
    min : float or `None`
        Minimum airmass of the target. Default is ``1`` (excludes targets below
        the horizon, which have negative ``secz``). `None` indicates no lower
        limit when ``boolean_constraint=True``, or ``1`` when
        ``boolean_constraint=False``.
    boolean_constraint : bool
        If True, the constraint is treated as a boolean (True for within the
        limits and False for outside). If False, the constraint returns a
        float on [0, 1], where 1 is the min airmass and 0 is the max.

    Examples
    --------
    To create a constraint that requires the airmass be "better than 2",
    i.e., at a higher altitude than airmass=2::

        AirmassConstraint(2)
    """

    def __init__(self, max=None, min=1, boolean_constraint=True):
        self.min = min
        self.max = max
        self.boolean_constraint = boolean_constraint

    def compute_constraint(self, times, observer, targets):
        cached_altaz = _get_altaz(times, observer, targets)
        secz = cached_altaz['altaz'].secz.value
        if self.boolean_constraint:
            if self.min is None and self.max is not None:
                mask = secz <= self.max
            elif self.max is None and self.min is not None:
                mask = self.min <= secz
            elif self.min is not None and self.max is not None:
                mask = (self.min <= secz) & (secz <= self.max)
            else:
                raise ValueError("No max and/or min specified in "
                                 "AirmassConstraint.")
            return mask
        else:
            if self.max is None:
                raise ValueError("Cannot have a float AirmassConstraint if max is None.")
            else:
                mx = self.max

            mi = 1 if self.min is None else self.min
            # values below 1 should be disregarded
            return min_best_rescale(secz, mi, mx, less_than_min=0)


class _BodyAltitudeConstraint(Constraint):
    """
    Base class for constraints on the altitude of a solar system body,
    whatever the target.
    """

    def __init__(self, min=None, max=None, boolean_constraint=True):
        min_altitude = -90*u.deg if min is None else min
        max_altitude = 90*u.deg if max is None else max
        if min_altitude > max_altitude:
            raise ValueError("min must not be greater than max.")
        if min_altitude == max_altitude and not boolean_constraint:
            raise ValueError("min must be less than max for a float "
                             "{}.".format(type(self).__name__))
        self.min = min
        self.max = max
        self.boolean_constraint = boolean_constraint

    @abstractmethod
    def _get_body_altitudes(self, times, observer):
        """
        Altitudes of the body at ``times``, with the same shape as ``times``.
        """
        raise NotImplementedError

    def compute_constraint(self, times, observer, targets):
        altitude = self._get_body_altitudes(times, observer)
        min_altitude = -90*u.deg if self.min is None else self.min
        max_altitude = 90*u.deg if self.max is None else self.max
        if self.boolean_constraint:
            return (min_altitude <= altitude) & (altitude <= max_altitude)

        # min_best_rescale needs an array, also for a scalar time
        score = min_best_rescale(np.atleast_1d(altitude.to_value(u.deg)),
                                 min_altitude.to_value(u.deg),
                                 max_altitude.to_value(u.deg), less_than_min=0)
        return score.reshape(altitude.shape)


class SunAltitudeConstraint(_BodyAltitudeConstraint):
    """
    Constrain the altitude of the Sun, whatever the target.

    To require that it is night, `~astroplan.AtNightConstraint` is more
    convenient.

    Parameters
    ----------
    min : `~astropy.units.Quantity` or `None`
        Minimum altitude of the Sun (inclusive). `None` indicates no limit.
    max : `~astropy.units.Quantity` or `None`
        Maximum altitude of the Sun (inclusive). `None` indicates no limit.
    boolean_constraint : bool
        If True, the constraint is treated as a boolean (True for within the
        limits and False for outside).  If False, the constraint returns a
        float on [0, 1], where 1 is the min altitude and 0 is the max, so
        that a lower Sun is better. Limits that are `None` are taken to be
        -90 and 90 degrees.
    force_pressure_zero : bool
        Force the pressure to zero for solar altitude calculations. This
        avoids errors in the altitude of the Sun that can occur when the
        Sun is below the horizon and the corrections for atmospheric
        refraction return nonsense values.

    Examples
    --------
    To create a constraint that requires the Sun to be above the horizon::

        SunAltitudeConstraint(min=0*u.deg)

    or between nautical and civil twilight, e.g. to take sky flats::

        SunAltitudeConstraint(min=-12*u.deg, max=-6*u.deg)
    """

    @u.quantity_input(min=u.deg, max=u.deg)
    def __init__(self, min=None, max=None, boolean_constraint=True,
                 force_pressure_zero=True):
        super().__init__(min=min, max=max, boolean_constraint=boolean_constraint)
        self.force_pressure_zero = force_pressure_zero

    def _get_solar_altitudes(self, times, observer, targets):
        if not hasattr(observer, '_altaz_cache'):
            observer._altaz_cache = {}

        aakey = (_make_cache_key(times, 'sun')
                 + _atmosphere_cache_key(observer, self.force_pressure_zero))

        if aakey not in observer._altaz_cache:
            try:
                if self.force_pressure_zero:
                    observer_old_pressure = observer.pressure
                    observer.pressure = 0

                # find solar altitude at these times
                altaz = observer.altaz(times, observer.get_body("sun", times))
                altitude = altaz.alt
                # cache the altitude
                observer._altaz_cache[aakey] = dict(times=times,
                                                    altitude=altitude)
            finally:
                if self.force_pressure_zero:
                    observer.pressure = observer_old_pressure
        else:
            altitude = observer._altaz_cache[aakey]['altitude']

        return altitude

    def _get_body_altitudes(self, times, observer):
        return self._get_solar_altitudes(times, observer, None)


class AtNightConstraint(SunAltitudeConstraint):
    """
    Constrain the Sun to be below ``max_solar_altitude``.
    """
    @u.quantity_input(max_solar_altitude=u.deg)
    def __init__(self, max_solar_altitude=0*u.deg, force_pressure_zero=True):
        """
        Parameters
        ----------
        max_solar_altitude : `~astropy.units.Quantity`
            The altitude of the sun below which it is considered to be "night"
            (inclusive).
        force_pressure_zero : bool (optional)
            Force the pressure to zero for solar altitude calculations. This
            avoids errors in the altitude of the Sun that can occur when the
            Sun is below the horizon and the corrections for atmospheric
            refraction return nonsense values.
        """
        super().__init__(max=max_solar_altitude,
                         force_pressure_zero=force_pressure_zero)

    @property
    def max_solar_altitude(self):
        """
        The altitude of the Sun below which it is considered to be "night".
        """
        return self.max

    @max_solar_altitude.setter
    def max_solar_altitude(self, value):
        self.max = value

    @classmethod
    def twilight_civil(cls, **kwargs):
        """
        Consider nighttime as time between civil twilights (-6 degrees).
        """
        return cls(max_solar_altitude=-6*u.deg, **kwargs)

    @classmethod
    def twilight_nautical(cls, **kwargs):
        """
        Consider nighttime as time between nautical twilights (-12 degrees).
        """
        return cls(max_solar_altitude=-12*u.deg, **kwargs)

    @classmethod
    def twilight_astronomical(cls, **kwargs):
        """
        Consider nighttime as time between astronomical twilights (-18 degrees).
        """
        return cls(max_solar_altitude=-18*u.deg, **kwargs)


class GalacticLatitudeConstraint(Constraint):
    """
    Constrain the distance between the Galactic plane and some targets.

    Parameters
    ----------
    min : `~astropy.units.Quantity` or `None` (optional)
        Minimum acceptable absolute Galactic latitude of target (inclusive).
        `None` indicates no limit.
    max : `~astropy.units.Quantity` or `None` (optional)
        Maximum acceptable absolute Galactic latitude of target (inclusive).
        `None` indicates no limit.
    """

    def __init__(self, min=None, max=None):
        self.min = min
        self.max = max

    def compute_constraint(self, times, observer, targets):
        separation = abs(targets.transform_to(Galactic).b)

        if self.min is None and self.max is not None:
            mask = self.max >= separation
        elif self.max is None and self.min is not None:
            mask = self.min <= separation
        elif self.min is not None and self.max is not None:
            mask = ((self.min <= separation) & (separation <= self.max))
        else:
            raise ValueError("No max and/or min specified in "
                             "GalacticLatitudeConstraint.")
        return mask


class SunSeparationConstraint(Constraint):
    """
    Constrain the distance between the Sun and some targets.

    Parameters
    ----------
    min : `~astropy.units.Quantity` or `None` (optional)
        Minimum acceptable separation between Sun and target (inclusive).
        `None` indicates no limit.
    max : `~astropy.units.Quantity` or `None` (optional)
        Maximum acceptable separation between Sun and target (inclusive).
        `None` indicates no limit.
    """

    def __init__(self, min=None, max=None):
        self.min = min
        self.max = max

    def compute_constraint(self, times, observer, targets):
        # use get_body rather than get sun here, since
        # it returns the Sun's coordinates in an observer
        # centred frame, so the separation is as-seen
        # by the observer.
        # 'get_sun' returns ICRS coords.
        sun = observer.get_body('sun', times)
        # The order matters: sun.separation(targets) computes the separation
        # in the observer-centred GCRS frame of the sun coord. The resulting
        # origin mismatch with ICRS targets is intended, so don't warn about it.
        targets = get_skycoord(targets, times=times, observer=observer)
        solar_separation = sun.separation(targets, origin_mismatch="ignore")

        if self.min is None and self.max is not None:
            mask = self.max >= solar_separation
        elif self.max is None and self.min is not None:
            mask = self.min <= solar_separation
        elif self.min is not None and self.max is not None:
            mask = ((self.min <= solar_separation) &
                    (solar_separation <= self.max))
        else:
            raise ValueError("No max and/or min specified in "
                             "SunSeparationConstraint.")
        return mask


class MoonAltitudeConstraint(_BodyAltitudeConstraint):
    """
    Constrain the altitude of the Earth's moon, whatever the target.

    Parameters
    ----------
    min : `~astropy.units.Quantity` or `None`
        Minimum altitude of the Moon (inclusive). `None` indicates no limit.
    max : `~astropy.units.Quantity` or `None`
        Maximum altitude of the Moon (inclusive). `None` indicates no limit.
    boolean_constraint : bool
        If True, the constraint is treated as a boolean (True for within the
        limits and False for outside).  If False, the constraint returns a
        float on [0, 1], where 1 is the min altitude and 0 is the max, so
        that a lower Moon is better. Limits that are `None` are taken to be
        -90 and 90 degrees.
    ephemeris : str, optional
        Ephemeris to use.  If not given, use the one set with
        `~astropy.coordinates.solar_system_ephemeris` (which is
        set to 'builtin' by default).

    Examples
    --------
    To create a constraint that requires the Moon to be at least 20 degrees
    above the horizon, e.g. to observe a lunar occultation::

        MoonAltitudeConstraint(min=20*u.deg)
    """

    @u.quantity_input(min=u.deg, max=u.deg)
    def __init__(self, min=None, max=None, boolean_constraint=True, ephemeris=None):
        super().__init__(min=min, max=max, boolean_constraint=boolean_constraint)
        self.ephemeris = ephemeris

    def _get_body_altitudes(self, times, observer):
        return _get_moon_data(times, observer, ephemeris=self.ephemeris)['altaz'].alt


class MoonSeparationConstraint(Constraint):
    """
    Constrain the distance between the Earth's moon and some targets.

    The Moon is considered to be down when its altitude is below
    ``moon_alt_limit``. The result then depends on whether a maximum
    separation is required:

    * If only ``min`` is given, the constraint is satisfied whenever the Moon
      is down, whatever its separation from the target.
    * If ``max`` is given, with or without ``min``, the constraint is never
      satisfied while the Moon is down.

    Parameters
    ----------
    min : `~astropy.units.Quantity` or `None` (optional)
        Minimum acceptable separation between moon and target (inclusive).
        `None` indicates no limit.
    max : `~astropy.units.Quantity` or `None` (optional)
        Maximum acceptable separation between moon and target (inclusive).
        `None` indicates no limit. If given, the Moon must also be up.
    ephemeris : str, optional
        Ephemeris to use.  If not given, use the one set with
        ``astropy.coordinates.solar_system_ephemeris.set`` (which is
        set to 'builtin' by default).
    moon_alt_limit : `~astropy.units.Quantity`, optional
        Altitude of the center of the Moon below which the Moon is considered
        to be down. Use ``-90*u.deg`` to constrain the separation wherever the
        Moon is. Default is 0 degrees.
    """

    @u.quantity_input(moon_alt_limit=u.deg)
    def __init__(self, min=None, max=None, ephemeris=None, moon_alt_limit=0*u.deg):
        self.min = min
        self.max = max
        self.ephemeris = ephemeris
        self.moon_alt_limit = moon_alt_limit

    def compute_constraint(self, times, observer, targets):
        moon = observer.get_body("moon", times, ephemeris=self.ephemeris)
        # note to future editors - the order matters here
        # moon.separation(targets) is NOT the same as targets.separation(moon)
        # the former calculates the separation in the frame of the moon coord
        # which is GCRS, and that is what we want. The resulting origin
        # mismatch with ICRS targets is intended, so don't warn about it.
        targets = get_skycoord(targets, times=times, observer=observer)
        moon_separation = moon.separation(targets, origin_mismatch="ignore")

        moon_up_mask = observer.altaz(times, moon).alt >= self.moon_alt_limit

        if self.min is None and self.max is not None:
            mask = (self.max >= moon_separation) & moon_up_mask
        elif self.max is None and self.min is not None:
            mask = (self.min <= moon_separation) | ~moon_up_mask
        elif self.min is not None and self.max is not None:
            mask = ((self.min <= moon_separation) &
                    (moon_separation <= self.max)) & moon_up_mask
        else:
            raise ValueError("No max and/or min specified in "
                             "MoonSeparationConstraint.")
        return mask


class MoonIlluminationConstraint(Constraint):
    """
    Constrain the fractional illumination of the Earth's moon.

    The Moon is considered to be down when its altitude is below
    ``moon_alt_limit``. It then contributes no moonlight, so the result
    depends on whether a minimum illumination is required:

    * If only ``max`` is given, the constraint is satisfied whenever the Moon
      is down, whatever its illumination.
    * If ``min`` is given, with or without ``max``, the constraint is never
      satisfied while the Moon is down.

    To set a limit on how much moonlight is acceptable, use ``max`` alone. Use
    ``min`` to select times that are actually moonlit, e.g. to schedule blocks
    allocated grey or bright time during grey or bright conditions.

    Parameters
    ----------
    min : float or `None` (optional)
        Minimum acceptable fractional illumination (inclusive). `None`
        indicates no limit. If given, the Moon must also be up.
    max : float or `None` (optional)
        Maximum acceptable fractional illumination (inclusive). `None`
        indicates no limit.
    ephemeris : str, optional
        Ephemeris to use.  If not given, use the one set with
        `~astropy.coordinates.solar_system_ephemeris` (which is
        set to 'builtin' by default).
    moon_alt_limit : `~astropy.units.Quantity`, optional
        Altitude of the center of the Moon below which the Moon is considered
        to be down. Use a negative value to keep counting moonlight until the
        Moon is some way below the horizon. Default is 0 degrees.
    """

    @u.quantity_input(moon_alt_limit=u.deg)
    def __init__(self, min=None, max=None, ephemeris=None, moon_alt_limit=0*u.deg):
        self.min = min
        self.max = max
        self.ephemeris = ephemeris
        self.moon_alt_limit = moon_alt_limit

    @classmethod
    def dark(cls, min=None, max=0.25, **kwargs):
        """
        Initialize a `~astroplan.constraints.MoonIlluminationConstraint`
        with defaults of no minimum and a maximum of 0.25.

        With these defaults, the constraint is also satisfied whenever the
        Moon is down.

        Parameters
        ----------
        min : float or `None` (optional)
            Minimum acceptable fractional illumination (inclusive). `None`
            indicates no limit.
        max : float or `None` (optional)
            Maximum acceptable fractional illumination (inclusive). `None`
            indicates no limit.
        **kwargs
            Additional keyword arguments passed to
            `~astroplan.constraints.MoonIlluminationConstraint` (such as
            ``ephemeris`` and ``moon_alt_limit``).
        """
        return cls(min, max, **kwargs)

    @classmethod
    def grey(cls, min=0.25, max=0.65, **kwargs):
        """
        Initialize a `~astroplan.constraints.MoonIlluminationConstraint`
        with defaults of a minimum of 0.25 and a maximum of 0.65.

        With these defaults, the constraint is only satisfied while the Moon
        is up.

        Parameters
        ----------
        min : float or `None` (optional)
            Minimum acceptable fractional illumination (inclusive). `None`
            indicates no limit.
        max : float or `None` (optional)
            Maximum acceptable fractional illumination (inclusive). `None`
            indicates no limit.
        **kwargs
            Additional keyword arguments passed to
            `~astroplan.constraints.MoonIlluminationConstraint` (such as
            ``ephemeris`` and ``moon_alt_limit``).
        """
        return cls(min, max, **kwargs)

    @classmethod
    def bright(cls, min=0.65, max=None, **kwargs):
        """
        Initialize a `~astroplan.constraints.MoonIlluminationConstraint`
        with defaults of a minimum of 0.65 and no maximum.

        With these defaults, the constraint is only satisfied while the Moon
        is up.

        Parameters
        ----------
        min : float or `None` (optional)
            Minimum acceptable fractional illumination (inclusive). `None`
            indicates no limit.
        max : float or `None` (optional)
            Maximum acceptable fractional illumination (inclusive). `None`
            indicates no limit.
        **kwargs
            Additional keyword arguments passed to
            `~astroplan.constraints.MoonIlluminationConstraint` (such as
            ``ephemeris`` and ``moon_alt_limit``).
        """
        return cls(min, max, **kwargs)

    def compute_constraint(self, times, observer, targets):
        # first is the moon up?
        cached_moon = _get_moon_data(times, observer, ephemeris=self.ephemeris)
        moon_alt = cached_moon['altaz'].alt
        moon_down_mask = moon_alt < self.moon_alt_limit
        moon_up_mask = moon_alt >= self.moon_alt_limit

        illumination = cached_moon['illum']
        if self.min is None and self.max is not None:
            mask = (self.max >= illumination) | moon_down_mask
        elif self.max is None and self.min is not None:
            mask = (self.min <= illumination) & moon_up_mask
        elif self.min is not None and self.max is not None:
            mask = ((self.min <= illumination) &
                    (illumination <= self.max)) & moon_up_mask
        else:
            raise ValueError("No max and/or min specified in "
                             "MoonIlluminationConstraint.")

        return mask


class LocalTimeConstraint(Constraint):
    """
    Constrain the observable hours.

    Parameters
    ----------
    min : `~datetime.time`
        Earliest local time (inclusive). `None` indicates no limit.

    max : `~datetime.time`
        Latest local time (inclusive). `None` indicates no limit.

    Examples
    --------
    Constrain the observations to targets that are observable between
    23:50 and 04:08 local time:

    >>> import datetime as dt
    >>> from astroplan.constraints import LocalTimeConstraint
    >>> constraint = LocalTimeConstraint(min=dt.time(23, 50), max=dt.time(4, 8))
    """

    def __init__(self, min=None, max=None):
        self.min = min
        self.max = max

        if self.min is None and self.max is None:
            raise ValueError("You must at least supply either a minimum or a maximum time.")

        if self.min is not None:
            if not isinstance(self.min, datetime.time):
                raise TypeError("Time limits must be specified as datetime.time objects.")

        if self.max is not None:
            if not isinstance(self.max, datetime.time):
                raise TypeError("Time limits must be specified as datetime.time objects.")

    def compute_constraint(self, times, observer, targets):

        timezone = None

        # get timezone from time objects, or from observer
        if self.min is not None:
            timezone = self.min.tzinfo

        elif self.max is not None:
            timezone = self.max.tzinfo

        if timezone is None:
            timezone = observer.timezone

        # Compare wall-clock times: any tzinfo on the limits only selects
        # the timezone that ``times`` are converted to.
        if self.min is not None:
            min_time = self.min.replace(tzinfo=None)
        else:
            min_time = datetime.time(0, 0, 0)

        if self.max is not None:
            max_time = self.max.replace(tzinfo=None)
        else:
            max_time = datetime.time(23, 59, 59)

        def in_window(local_datetime):
            local_time = local_datetime.time()
            # If time limits occur on same day:
            if min_time < max_time:
                return min_time <= local_time <= max_time
            # If time boundaries straddle midnight:
            return local_time >= min_time or local_time <= max_time

        local_datetimes = times.to_datetime(timezone=timezone)
        mask = np.vectorize(in_window, otypes=[bool])(local_datetimes)
        # use np.bool_ for scalars so shape queries don't cause problems
        return mask[()] if mask.ndim == 0 else mask


class TimeConstraint(Constraint):
    """Constrain the observing time to be within certain time limits.

    An example use case for this class would be to associate an acceptable
    time range with a specific observing block. This can be useful if not
    all observing blocks are valid over the time limits used in calls
    to `is_observable` or `is_always_observable`.

    To allow several time windows, pass 1-D `~astropy.time.Time` arrays of
    the same length as ``min`` and ``max``: ``min[i]`` and ``max[i]`` bound
    window ``i``, and a time passes if it falls in any of the windows.

    Parameters
    ----------
    min : `~astropy.time.Time`
        Earliest time (exclusive), or a 1-D array of the earliest time of
        each window. `None` indicates no limit.

    max : `~astropy.time.Time`
        Latest time (exclusive), or a 1-D array of the latest time of
        each window. `None` indicates no limit.

    Examples
    --------
    Constrain the observations to targets that are observable between
    2016-03-28 and 2016-03-30:

    >>> from astropy.time import Time
    >>> from astroplan.constraints import TimeConstraint
    >>> t1 = Time("2016-03-28T12:00:00")
    >>> t2 = Time("2016-03-30T12:00:00")
    >>> constraint = TimeConstraint(t1, t2)

    Constrain the observations to the first half of two nights:

    >>> starts = Time(["2016-03-28T02:00:00", "2016-03-29T02:00:00"])
    >>> ends = Time(["2016-03-28T07:00:00", "2016-03-29T07:00:00"])
    >>> constraint = TimeConstraint(starts, ends)
    """

    def __init__(self, min=None, max=None):
        self.min = min
        self.max = max

        if self.min is None and self.max is None:
            raise ValueError("You must at least supply either a minimum or a "
                             "maximum time.")

        for limit in (self.min, self.max):
            if limit is None:
                continue
            if not isinstance(limit, Time):
                raise TypeError("Time limits must be specified as "
                                "astropy.time.Time objects.")
            if limit.ndim > 1:
                raise ValueError("Time limits must be scalars or 1-D arrays.")

        if (self.min is not None and self.max is not None
                and self.min.ndim == self.max.ndim == 1
                and len(self.min) != len(self.max)):
            raise ValueError("min and max must have the same length when "
                             "both are arrays of time windows.")

    def compute_constraint(self, times, observer, targets):
        # Only compare supplied limits. An open window has no cutoff date.
        multiple = any(limit is not None and not limit.isscalar
                       for limit in (self.min, self.max))
        if multiple:
            times = times[..., np.newaxis]
        if self.min is None:
            mask = times < self.max
        elif self.max is None:
            mask = times > self.min
        else:
            mask = np.logical_and(times > self.min, times < self.max)
        if multiple:
            return np.any(mask, axis=-1)
        return np.bool_(mask) if isinstance(mask, bool) else mask


class PrimaryEclipseConstraint(Constraint):
    """
    Constrain observations to times during primary eclipse.

    Parameters
    ----------
    eclipsing_system : `~astroplan.periodic.EclipsingSystem`
        System which must be in primary eclipse.
    """

    def __init__(self, eclipsing_system):
        self.eclipsing_system = eclipsing_system

    def compute_constraint(self, times, observer=None, targets=None):
        mask = self.eclipsing_system.in_primary_eclipse(times)
        return mask


class SecondaryEclipseConstraint(Constraint):
    """
    Constrain observations to times during secondary eclipse.
    """

    def __init__(self, eclipsing_system):
        """
        Parameters
        ----------
        eclipsing_system : `~astroplan.periodic.EclipsingSystem`
            System which must be in secondary eclipse.
        """
        self.eclipsing_system = eclipsing_system

    def compute_constraint(self, times, observer=None, targets=None):
        mask = self.eclipsing_system.in_secondary_eclipse(times)
        return mask


class PhaseConstraint(Constraint):
    """
    Constrain observations to times in some range of phases for a periodic event
    (e.g., transiting exoplanets, eclipsing binaries).

    Parameters
    ----------
    periodic_event : `~astroplan.periodic.PeriodicEvent` or subclass
        System on which to compute the phase. For example, the system
        could be an eclipsing or non-eclipsing binary, or exoplanet system.
    min : float (optional)
        Minimum phase (inclusive) on interval [0, 1]. Default is zero.
    max : float (optional)
        Maximum phase (inclusive) on interval [0, 1]. Default is one.

    Examples
    --------
    To constrain observations on orbital phases between 0.4 and 0.6:

    >>> from astroplan import PeriodicEvent
    >>> from astropy.time import Time
    >>> import astropy.units as u
    >>> binary = PeriodicEvent(epoch=Time('2017-01-01 02:00'), period=1*u.day)
    >>> constraint = PhaseConstraint(binary, min=0.4, max=0.6)

    The minimum and maximum phase must be described on the interval [0, 1].
    To constrain observations on orbital phases between 0.6 and 1.2, for
    example, you should subtract one from the second number:

    >>> constraint = PhaseConstraint(binary, min=0.6, max=0.2)
    """

    def __init__(self, periodic_event, min=None, max=None):
        """

        """
        self.periodic_event = periodic_event
        self.min = min if min is not None else 0.0
        self.max = max if max is not None else 1.0

        if not (0 <= self.min <= 1) or not (0 <= self.max <= 1):
            raise ValueError('The minimum and maximum of the PhaseConstraint must '
                             'be within the interval [0, 1].')

    def compute_constraint(self, times, observer=None, targets=None):
        phase = self.periodic_event.phase(times)

        mask = np.where(self.max > self.min,
                        (phase >= self.min) & (phase <= self.max),
                        (phase >= self.min) | (phase <= self.max))
        return mask


class MeridianSeparationConstraint(Constraint):
    """
    Constraint on angular separation from the meridian.
    """
    def __init__(self, min=None, max=None, boolean_constraint=True):
        """
        Parameters
        ----------
        min : `~astropy.units.Quantity` or `None`, optional
            Minimum acceptable angular distance from the meridian.
            `None` indicates no lower limit.

        max : `~astropy.units.Quantity` or `None`, optional
            Maximum acceptable angular distance from the meridian.
            `None` indicates no upper limit.

        boolean_constraint : bool
            If True, the constraint is treated as a boolean (True for within
            the limits and False for outside). If False, the constraint returns
            a float on [0, 1], where 1 is the min separation and 0 is the max.
            Default is True.

        Examples
        --------
        Constrain observations to targets that are between 3 and 35 degrees
        away from the meridian.

        >>> import astropy.units as u
        >>> constraint = MeridianSeparationConstraint(min=3*u.deg, max=35*u.deg)

        This can be useful for observations using German-Equatorial Mounts, to avoid
        flipping the side of the pier during exposures.
        """
        self.min = min if min is not None else 0*u.deg
        self.max = max if max is not None else 180*u.deg
        self.boolean_constraint = boolean_constraint

    def compute_constraint(self, times, observer, targets):
        lst = observer.local_sidereal_time(times)
        meridian = SkyCoord(ra=lst, dec=targets.dec)

        meridian_separation = meridian.separation(targets)

        if self.boolean_constraint:
            mask = (self.min < meridian_separation) & (meridian_separation < self.max)
            return mask
        else:
            rescale = min_best_rescale(meridian_separation, self.min, self.max, less_than_min=0)
            return rescale


class HourAngleConstraint(Constraint):
    """
    Constrain the hour angle of a target.

    The hour angle is measured west from the meridian on the interval
    [-12h, 12h), so it is negative before transit and positive after.
    `~astroplan.MeridianSeparationConstraint` instead limits the angular
    distance on the sky from the meridian, which does not distinguish east
    from west and, at a given hour angle, shrinks toward the poles. This
    constraint limits the hour angle itself, like the hour angle limits of an
    equatorial mount.

    Parameters
    ----------
    min : `~astropy.units.Quantity` or `None`, optional
        Minimum hour angle (inclusive), in [-12h, 12h) and in any angular
        unit. `None` indicates no lower limit. Default is -5.5h.
    max : `~astropy.units.Quantity` or `None`, optional
        Maximum hour angle (inclusive), in (-12h, 12h] and in any angular
        unit. `None` indicates no upper limit. Default is 5.5h.

    Examples
    --------
    To constrain observations to within three hours of the meridian:

    >>> import astropy.units as u
    >>> constraint = HourAngleConstraint(min=-3*u.hourangle, max=3*u.hourangle)

    If ``min`` is greater than ``max``, the window wraps through 12h, e.g. to
    observe circumpolar targets near lower culmination:

    >>> constraint = HourAngleConstraint(min=150*u.deg, max=-150*u.deg)
    """

    def __init__(self, min=-5.5*u.hourangle, max=5.5*u.hourangle):
        if min is None and max is None:
            raise ValueError("HourAngleConstraint requires at least one of "
                             "min or max.")
        self.min = Angle(min if min is not None else -12*u.hourangle).to(u.hourangle)
        self.max = Angle(max if max is not None else 12*u.hourangle).to(u.hourangle)

        if not (self.min.isscalar and self.max.isscalar):
            raise ValueError("The minimum and maximum of the HourAngleConstraint "
                             "must be scalars.")
        # 12h and -12h are the same hour angle, so min=12h, max=-12h would
        # select only that one point rather than every hour angle.
        if not (-12*u.hourangle <= self.min < 12*u.hourangle
                and -12*u.hourangle < self.max <= 12*u.hourangle):
            raise ValueError("The minimum of the HourAngleConstraint must be in "
                             "[-12h, 12h) and the maximum in (-12h, 12h].")

    def compute_constraint(self, times, observer, targets):
        ha = Angle(observer.target_hour_angle(times, targets)).wrap_at(12*u.hourangle)

        if self.min <= self.max:
            return (self.min <= ha) & (ha <= self.max)
        return (self.min <= ha) | (ha <= self.max)


def is_always_observable(constraints, observer, targets, times=None,
                         time_range=None, time_grid_resolution=0.5*u.hour):
    """
    A function to determine whether ``targets`` are always observable throughout
    ``time_range`` given constraints in ``constraints`` for a
    particular ``observer``.

    Parameters
    ----------
    constraints : list or `~astroplan.constraints.Constraint`
        Observational constraint(s)

    observer : `~astroplan.Observer`
        The observer who has constraints ``constraints``

    targets : {list, `~astropy.coordinates.SkyCoord`, `~astroplan.FixedTarget`}
        Target or list of targets

    times : `~astropy.time.Time` (optional)
        Array of times on which to test the constraint

    time_range : `~astropy.time.Time` (optional)
        Lower and upper bounds on time sequence, with spacing
        ``time_grid_resolution``. This will be passed as the first argument into
        `~astroplan.time_grid_from_range`.

    time_grid_resolution : `~astropy.units.Quantity` (optional)
        If ``time_range`` is specified, determine whether constraints are met
        between test times in ``time_range`` by checking constraint at
        linearly-spaced times separated by ``time_grid_resolution``. Default is
        0.5 hours.

    Returns
    -------
    always_observable : `~numpy.ndarray`
        Array of booleans of same length as ``targets`` for whether or not each
        target is always observable in the time range given the constraints.
    """
    if not hasattr(constraints, '__len__'):
        constraints = [constraints]

    applied_constraints = [constraint(observer, targets, times=times,
                                      time_range=time_range,
                                      time_grid_resolution=time_grid_resolution,
                                      grid_times_targets=True)
                           for constraint in constraints]
    constraint_arr = np.logical_and.reduce(applied_constraints)
    return np.all(constraint_arr, axis=1)


def is_observable(constraints, observer, targets, times=None,
                  time_range=None, time_grid_resolution=0.5*u.hour):
    """
    Determines if the ``targets`` are observable during ``time_range`` given
    constraints in ``constraints`` for a particular ``observer``.

    Parameters
    ----------
    constraints : list or `~astroplan.constraints.Constraint`
        Observational constraint(s)

    observer : `~astroplan.Observer`
        The observer who has constraints ``constraints``

    targets : {list, `~astropy.coordinates.SkyCoord`, `~astroplan.FixedTarget`}
        Target or list of targets

    times : `~astropy.time.Time` (optional)
        Array of times on which to test the constraint

    time_range : `~astropy.time.Time` (optional)
        Lower and upper bounds on time sequence, with spacing
        ``time_grid_resolution``. This will be passed as the first argument into
        `~astroplan.time_grid_from_range`.

    time_grid_resolution : `~astropy.units.Quantity` (optional)
        If ``time_range`` is specified, determine whether constraints are met
        between test times in ``time_range`` by checking constraint at
        linearly-spaced times separated by ``time_grid_resolution``. Default is
        0.5 hours.

    Returns
    -------
    ever_observable : `~numpy.ndarray`
        Array of booleans of same length as ``targets`` for whether or not each
        target is ever observable in the time range given the constraints.
    """
    if not hasattr(constraints, '__len__'):
        constraints = [constraints]

    applied_constraints = [constraint(observer, targets, times=times,
                                      time_range=time_range,
                                      time_grid_resolution=time_grid_resolution,
                                      grid_times_targets=True)
                           for constraint in constraints]
    constraint_arr = np.logical_and.reduce(applied_constraints)
    return np.any(constraint_arr, axis=1)


def is_event_observable(constraints, observer, target, times=None,
                        times_ingress_egress=None):
    """
    Determines if the ``target`` is observable at each time in ``times``, given
    constraints in ``constraints`` for a particular ``observer``.

    Parameters
    ----------
    constraints : list or `~astroplan.constraints.Constraint`
        Observational constraint(s)

    observer : `~astroplan.Observer`
        The observer who has constraints ``constraints``

    target : {list, `~astropy.coordinates.SkyCoord`, `~astroplan.FixedTarget`}
        Target

    times : `~astropy.time.Time` (optional)
        Array of mid-event times on which to test the constraints

    times_ingress_egress : `~astropy.time.Time` (optional)
        Array of ingress and egress times for ``N`` events, with shape
        (``N``, 2).

    Returns
    -------
    event_observable : `~numpy.ndarray`
        2D array of booleans with shape ``(n_targets, n_events)`` indicating
        whether each target is observable at each time in ``times`` (or at both
        ingress and egress for each event in ``times_ingress_egress``), given
        the constraints.
    """
    if not hasattr(constraints, '__len__'):
        constraints = [constraints]

    if times is not None:
        applied_constraints = [constraint(observer, target, times=times,
                                          grid_times_targets=True)
                               for constraint in constraints]
        constraint_arr = np.logical_and.reduce(applied_constraints)

    else:
        times_ing = times_ingress_egress[:, 0]
        times_egr = times_ingress_egress[:, 1]
        applied_constraints_ing = [constraint(observer, target, times=times_ing,
                                              grid_times_targets=True)
                                   for constraint in constraints]
        applied_constraints_egr = [constraint(observer, target, times=times_egr,
                                              grid_times_targets=True)
                                   for constraint in constraints]

        constraint_arr = np.logical_and(np.logical_and.reduce(applied_constraints_ing),
                                        np.logical_and.reduce(applied_constraints_egr))
    return constraint_arr


_OBSERVABLE_INTERVALS = ('months', 'weeks', 'days')


def _observable_intervals(constraints, observer, targets, time_range,
                          time_grid_resolution, interval, func_name):
    """
    Shared implementation of `observable_interval` and its
    ``months``/``weeks``/``days`` versions. ``func_name`` is used in the
    warning, so that it names the function the user called.
    """
    if interval not in _OBSERVABLE_INTERVALS:
        raise ValueError(f"interval must be one of {_OBSERVABLE_INTERVALS}, "
                         f"got {interval!r}")
    if not hasattr(constraints, '__len__'):
        constraints = [constraints]

    times = time_grid_from_range(time_range, time_grid_resolution)

    # If the constraints don't include AltitudeConstraint or its subclasses,
    # warn the user that they may get intervals when the target is below the
    # horizon
    altitude_constraint_supplied = any(
        [isinstance(constraint, AltitudeConstraint) for constraint in constraints]
    )
    if not altitude_constraint_supplied:
        message = (f"{func_name} usually expects an AltitudeConstraint or "
                   "AirmassConstraint to ensure targets are above horizon.")
        warnings.warn(message, MissingConstraintWarning)

    # TODO: This method could be sped up a lot by dropping to the trigonometric
    # altitude calculations.
    applied_constraints = [constraint(observer, targets,
                                      times=times,
                                      grid_times_targets=True)
                           for constraint in constraints]
    constraint_arr = np.logical_and.reduce(applied_constraints)

    # Label each grid time once for all targets, and only the times at which
    # at least one target is observable.
    any_observable = np.any(constraint_arr, axis=0)
    utc_datetimes = times[any_observable].utc.datetime
    if interval == 'months':
        # UTC calendar months, as months_observable has always returned
        labels = [t.month for t in utc_datetimes]
    else:
        # The local date on which each night starts: a night runs from noon to
        # noon in the observer's timezone, so it is never split across days.
        half_day = datetime.timedelta(hours=12)
        nights = [(t.replace(tzinfo=datetime.timezone.utc)
                   .astimezone(observer.timezone) - half_day).date()
                  for t in utc_datetimes]
        if interval == 'days':
            labels = nights
        else:
            labels = [(night.isocalendar().year, night.isocalendar().week)
                      for night in nights]

    return [{label for label, ok in zip(labels, observable[any_observable]) if ok}
            for observable in constraint_arr]


def observable_interval(constraints, observer, targets,
                        time_range=_current_year_time_range,
                        time_grid_resolution=0.5*u.hour,
                        interval='months'):
    """
    Determines in which months, weeks or days the specified ``targets`` are
    observable for a specific ``observer``, given the supplied
    ``constraints``.

    Parameters
    ----------
    constraints : list or `~astroplan.constraints.Constraint`
        Observational constraint(s)

    observer : `~astroplan.Observer`
        The observer who has constraints ``constraints``

    targets : {list, `~astropy.coordinates.SkyCoord`, `~astroplan.FixedTarget`}
        Target or list of targets

    time_range : `~astropy.time.Time` (optional)
        Lower and upper bounds on time sequence
        If ``time_range`` is not specified, defaults to current year (localtime)

    time_grid_resolution : `~astropy.units.Quantity` (optional)
        Determine whether constraints are met between test times in
        ``time_range`` by checking constraints at linearly-spaced times
        separated by ``time_grid_resolution``. Default is 0.5 hours.

    interval : {'months', 'weeks', 'days'} (optional)
        The interval to report observability in. Default is ``'months'``.

    Returns
    -------
    observability : list
        List of sets, one set per target, of the intervals in which that target
        is observable. The set is empty if the target is never observable.

        - ``'months'``: integers for UTC calendar months, 1-based so that
          January maps to 1, February maps to 2, etc. The same month in
          different years maps to the same integer. This is what
          `months_observable` returns.
        - ``'days'``: `~datetime.date` objects, one for each night. A night is
          labeled by the local date on which it starts, in the timezone of
          ``observer``, so times from noon on one day to noon on the next all
          count as the same night.
        - ``'weeks'``: ``(year, week)`` tuples giving the ISO year and ISO week
          number (see `~datetime.date.isocalendar`) of each night, labeled as
          for ``'days'``.
    """
    return _observable_intervals(constraints, observer, targets, time_range,
                                 time_grid_resolution, interval,
                                 'observable_interval')


def months_observable(constraints, observer, targets,
                      time_range=_current_year_time_range,
                      time_grid_resolution=0.5*u.hour):
    """
    Determines in which months the specified ``targets`` are observable for a
    specific ``observer``, given the supplied ``constraints``.

    Equivalent to `observable_interval` with ``interval='months'``.

    Parameters
    ----------
    constraints : list or `~astroplan.constraints.Constraint`
        Observational constraint(s)

    observer : `~astroplan.Observer`
        The observer who has constraints ``constraints``

    targets : {list, `~astropy.coordinates.SkyCoord`, `~astroplan.FixedTarget`}
        Target or list of targets

    time_range : `~astropy.time.Time` (optional)
        Lower and upper bounds on time sequence
        If ``time_range`` is not specified, defaults to current year (localtime)

    time_grid_resolution : `~astropy.units.Quantity` (optional)
        Determine whether constraints are met between test times in
        ``time_range`` by checking constraints at linearly-spaced times
        separated by ``time_grid_resolution``. Default is 0.5 hours.

    Returns
    -------
    observable_months : list
        List of sets of unique integers representing each month that a target is
        observable, one set per target. These integers are 1-based so that
        January maps to 1, February maps to 2, etc. Months are UTC calendar
        months, and the same month in different years maps to the same integer.
    """
    return _observable_intervals(constraints, observer, targets, time_range,
                                 time_grid_resolution, 'months',
                                 'months_observable')


def weeks_observable(constraints, observer, targets,
                     time_range=_current_year_time_range,
                     time_grid_resolution=0.5*u.hour):
    """
    Determines in which weeks the specified ``targets`` are observable for a
    specific ``observer``, given the supplied ``constraints``.

    Equivalent to `observable_interval` with ``interval='weeks'``.

    Parameters
    ----------
    constraints : list or `~astroplan.constraints.Constraint`
        Observational constraint(s)

    observer : `~astroplan.Observer`
        The observer who has constraints ``constraints``

    targets : {list, `~astropy.coordinates.SkyCoord`, `~astroplan.FixedTarget`}
        Target or list of targets

    time_range : `~astropy.time.Time` (optional)
        Lower and upper bounds on time sequence
        If ``time_range`` is not specified, defaults to current year (localtime)

    time_grid_resolution : `~astropy.units.Quantity` (optional)
        Determine whether constraints are met between test times in
        ``time_range`` by checking constraints at linearly-spaced times
        separated by ``time_grid_resolution``. Default is 0.5 hours.

    Returns
    -------
    observable_weeks : list
        List of sets of ``(year, week)`` tuples, one set per target, giving the
        ISO year and ISO week number (see `~datetime.date.isocalendar`) of each
        week in which the target is observable. A night counts towards the week
        of the local date on which it starts, in the timezone of ``observer``.
    """
    return _observable_intervals(constraints, observer, targets, time_range,
                                 time_grid_resolution, 'weeks',
                                 'weeks_observable')


def days_observable(constraints, observer, targets,
                    time_range=_current_year_time_range,
                    time_grid_resolution=0.5*u.hour):
    """
    Determines on which nights the specified ``targets`` are observable for a
    specific ``observer``, given the supplied ``constraints``.

    Equivalent to `observable_interval` with ``interval='days'``.

    Parameters
    ----------
    constraints : list or `~astroplan.constraints.Constraint`
        Observational constraint(s)

    observer : `~astroplan.Observer`
        The observer who has constraints ``constraints``

    targets : {list, `~astropy.coordinates.SkyCoord`, `~astroplan.FixedTarget`}
        Target or list of targets

    time_range : `~astropy.time.Time` (optional)
        Lower and upper bounds on time sequence
        If ``time_range`` is not specified, defaults to current year (localtime)

    time_grid_resolution : `~astropy.units.Quantity` (optional)
        Determine whether constraints are met between test times in
        ``time_range`` by checking constraints at linearly-spaced times
        separated by ``time_grid_resolution``. Default is 0.5 hours.

    Returns
    -------
    observable_days : list
        List of sets of `~datetime.date` objects, one set per target. Each
        night is labeled by the local date on which it starts, in the timezone
        of ``observer``, so times from noon on one day to noon on the next all
        count as the same night.
    """
    return _observable_intervals(constraints, observer, targets, time_range,
                                 time_grid_resolution, 'days',
                                 'days_observable')


def observability_table(constraints, observer, targets, times=None,
                        time_range=None, time_grid_resolution=0.5*u.hour):
    """
    Creates a table with information about observability for all the ``targets``
    over the requested ``time_range``, given the constraints in
    ``constraints`` for ``observer``.

    Parameters
    ----------
    constraints : list or `~astroplan.constraints.Constraint`
        Observational constraint(s)

    observer : `~astroplan.Observer`
        The observer who has constraints ``constraints``

    targets : list of `~astroplan.FixedTarget`
        Iterable of target objects with a ``name`` attribute.

    times : `~astropy.time.Time` (optional)
        Array of times on which to test the constraint

    time_range : `~astropy.time.Time` (optional)
        Lower and upper bounds on time sequence, with spacing
        ``time_grid_resolution``. This will be passed as the first argument into
        `~astroplan.time_grid_from_range`. If a single (scalar) time, the table
        will be for a 24 hour period centered on that time.

    time_grid_resolution : `~astropy.units.Quantity` (optional)
        If ``time_range`` is specified, determine whether constraints are met
        between test times in ``time_range`` by checking constraint at
        linearly-spaced times separated by ``time_grid_resolution``. Default is
        0.5 hours.

    Returns
    -------
    observability_table : `~astropy.table.Table`
        A Table containing the observability information for each of the
        ``targets``. The table contains four columns with information about the
        target and its observability: ``'target name'``, ``'ever observable'``,
        ``'always observable'``, and ``'fraction of time observable'``. The
        column ``'time observable'`` will also be present if the ``time_range``
        is given as a scalar. It also contains metadata entries ``'times'``
        (with an array of all the times), ``'observer'`` (the
        `~astroplan.Observer` object), and ``'constraints'`` (containing the
        supplied ``constraints``).
    """
    if not hasattr(constraints, '__len__'):
        constraints = [constraints]

    is_24hr_table = False
    if hasattr(time_range, 'isscalar') and time_range.isscalar:
        time_range = (time_range-12*u.hour, time_range+12*u.hour)
        is_24hr_table = True

    applied_constraints = [constraint(observer, targets, times=times,
                                      time_range=time_range,
                                      time_grid_resolution=time_grid_resolution,
                                      grid_times_targets=True)
                           for constraint in constraints]
    constraint_arr = np.logical_and.reduce(applied_constraints)

    colnames = ['target name', 'ever observable', 'always observable',
                'fraction of time observable']

    target_names = [target.name for target in targets]
    ever_obs = np.any(constraint_arr, axis=1)
    always_obs = np.all(constraint_arr, axis=1)
    frac_obs = np.sum(constraint_arr, axis=1) / constraint_arr.shape[1]

    tab = table.Table(names=colnames, data=[target_names, ever_obs, always_obs,
                                            frac_obs])

    if times is None and time_range is not None:
        times = time_grid_from_range(time_range,
                                     time_resolution=time_grid_resolution)

    if is_24hr_table:
        tab['time observable'] = tab['fraction of time observable'] * 24*u.hour

    tab.meta['times'] = times.datetime
    tab.meta['observer'] = observer
    tab.meta['constraints'] = constraints

    return tab


def min_best_rescale(vals, min_val, max_val, less_than_min=1):
    """
    rescales an input array ``vals`` to be a score (between zero and one),
    where the ``min_val`` goes to one, and the ``max_val`` goes to zero.

    Parameters
    ----------
    vals : `~numpy.ndarray`
        the values that need to be rescaled to be between 0 and 1
    min_val : float
        best value cared about (rescales to 1)
    max_val : float
        worst acceptable value (rescales to 0)
    less_than_min : 0 or 1
        what is returned for ``vals`` below ``min_val``. (in some cases
        anything less than ``min_val`` should also return one,
        in some cases it should return zero)

    Returns
    -------
    rescaled : `~numpy.ndarray`
        Array of floats between 0 and 1 inclusive rescaled so that ``vals``
        equal to ``max_val`` equal 0 and those equal to ``min_val`` equal 1.

    Examples
    --------
    rescale airmasses to between 0 and 1, with the best (1)
    and worst (2.25). All values outside the range should
    return 0.

    >>> from astroplan.constraints import min_best_rescale
    >>> import numpy as np
    >>> airmasses = np.array([1, 1.5, 2, 3, 0])
    >>> min_best_rescale(airmasses, 1, 2.25, less_than_min = 0)  # doctest: +FLOAT_CMP
    array([ 1. ,  0.6,  0.2,  0. , 0. ])
    """
    rescaled = (vals - max_val) / (min_val - max_val)
    below = vals < min_val
    above = vals > max_val
    rescaled[below] = less_than_min
    rescaled[above] = 0

    return rescaled


def max_best_rescale(vals, min_val, max_val, greater_than_max=1):
    """
    rescales an input array ``vals`` to be a score (between zero and one),
    where the ``max_val`` goes to one, and the ``min_val`` goes to zero.

    Parameters
    ----------
    vals : `~numpy.ndarray`
        the values that need to be rescaled to be between 0 and 1
    min_val : float
        worst acceptable value (rescales to 0)
    max_val : float
        best value cared about (rescales to 1)
    greater_than_max : 0 or 1
        what is returned for ``vals`` above ``max_val``. (in some cases
        anything higher than ``max_val`` should also return one,
        in some cases it should return zero)

    Returns
    -------
    rescaled : `~numpy.ndarray`
        Array of floats between 0 and 1 inclusive rescaled so that ``vals``
        equal to ``min_val`` equal 0 and those equal to ``max_val`` equal 1.

    Examples
    --------
    rescale an array of altitudes to be between 0 and 1,
    with the best (60) going to 1 and worst (35) going to
    0. For values outside the range, the rescale should
    return 0 below 35 and 1 above 60.

    >>> from astroplan.constraints import max_best_rescale
    >>> import numpy as np
    >>> altitudes = np.array([20, 30, 40, 45, 55, 70])
    >>> max_best_rescale(altitudes, 35, 60)  # doctest: +FLOAT_CMP
    array([ 0. , 0. , 0.2, 0.4, 0.8, 1. ])
    """
    rescaled = (vals - min_val) / (max_val - min_val)
    below = vals < min_val
    above = vals > max_val
    rescaled[below] = 0
    rescaled[above] = greater_than_max

    return rescaled
