1.0 (2026-12-17)
----------------

New Features
^^^^^^^^^^^^

- Add ``observable_interval``, ``weeks_observable`` and ``days_observable``,
  which generalize ``months_observable`` to other intervals. Days are returned
  as ``datetime.date`` objects and weeks as ``(year, ISO week)`` tuples, both
  labeling each night by the local date on which it starts in the observer's
  timezone. [#531]

- Add a ``constraints`` keyword to ``plot_airmass`` and ``plot_altitude``
  that draws each target's curve dashed wherever any of the given constraints
  is not met, and with a thicker line wherever all of them are met. [#548]

- Add ``HourAngleConstraint`` to constrain a target's hour angle, e.g. to stay
  within the hour angle limits of an equatorial mount. ``min`` and ``max`` are
  angles; if ``min`` is greater than ``max``, the window wraps through 12h. [#560]

- Add ``SGP4SatelliteTarget`` for satellites propagated from TLE or OMM
  elements using the optional ``sgp4`` dependency. Satellite targets can be
  used with observer calculations, constraints and scheduling, and
  ``Schedule.to_table()`` displays their catalog number and element epoch. [#566]

- Add ``MeridianSeparationConstraint`` to constrain a target's angular
  separation from the meridian, e.g. to avoid pier flips on German
  equatorial mounts. [#589]

- Add ``hours_value`` option to ``plot_sky`` to annotate each plotted
  position with a label (e.g. the hour). A per-point ``c`` array in
  ``style_kwargs`` is now masked along with below-horizon positions so
  colormaps stay matched to the plotted points. [#617]

- Add ``AltAzTarget`` for targets defined by a fixed altitude and azimuth
  at a given observing location, with support for time-dependent targets
  in calculations, constraints and scheduling. ``Schedule.to_table()``
  now also includes target type and target information. [#634]

- Add ``use_local_tz`` option to ``plot_altitude``, matching ``plot_airmass``.
  With ``use_local_tz=True``, both functions now plot data at the actual UTC
  times and label the time axis in the timezone of the given datetime(s), so
  ticks and night shading follow daylight saving changes and other times
  plotted on the same axes line up. A naive datetime or a ``Time`` now warns
  and falls back to UTC. [#647]

- Add ``Observer.get_body``, a cached wrapper around
  ``astropy.coordinates.get_body`` for the observer's location, and use it for
  the Sun and Moon positions in ``Observer`` and in the Sun/Moon separation and
  ``AtNightConstraint`` constraints. ``moon_illumination`` and
  ``moon_phase_angle`` accept an ``observer`` argument to reuse its cached
  positions (shifted back to the geocentre, so results are unchanged);
  ``Observer.moon_illumination``, ``Observer.moon_phase`` and
  ``MoonIlluminationConstraint`` use it. [#662]

- ``TimeConstraint`` accepts 1-D ``Time`` arrays for ``min`` and ``max`` to
  define several time windows; a time passes if it falls in any of them. [#665]

- Add a ``moon_alt_limit`` option to ``MoonIlluminationConstraint`` to set the
  altitude below which the Moon is considered to be down. The docstring now
  describes correctly how the constraint behaves when the Moon is down. [#702]

- Accept a one-dimensional NumPy array of targets wherever a list of targets is
  accepted, e.g. in ``is_observable``, ``Observer.altaz`` and ``plot_airmass``. [#704]

- Add a ``cmap`` option to ``plot_schedule_airmass`` to choose the colormap used
  to color the targets. [#705]

- Add ``SunAltitudeConstraint`` to constrain the altitude of the Sun with a minimum
  and/or maximum, e.g. for daytime or twilight observations.
  ``AtNightConstraint`` is now a subclass of it. [#710]

- Add ``MoonAltitudeConstraint`` to constrain the altitude of the Moon with a
  minimum and/or maximum, whatever the target. [#711]

- Add ``EclipsingSystem.next_eclipse``, which returns a table of the next primary
  and secondary eclipses in order of time. [#712]

- Add ``plot_schedule_altitude``, which plots a schedule like
  ``plot_schedule_airmass`` but shows the altitudes of the targets. [#713]


API Changes
^^^^^^^^^^^

- Replace ``pytz`` with the standard library's ``zoneinfo``. ``pytz`` is no
  longer a dependency; ``tzdata`` is required instead so timezone data is
  available on all platforms. ``Observer`` now creates ``zoneinfo.ZoneInfo``
  objects when ``timezone`` is given as a string, so ``Observer.timezone`` no
  longer has pytz-specific methods such as ``localize``. Timezones created with
  ``pytz`` are still accepted. [#601]

- With ``grid_times_targets=True``, a single time and multiple targets
  now return an (M, 1) array instead of (M,), including when passing a
  multi-coordinate ``SkyCoord``. [#634]

- ``Scorer.targets`` now stores the original targets as a list instead
  of combining them into a ``SkyCoord``. [#634]

- ``PriorityScheduler`` now rounds constraint scores to six decimal places
  when choosing observation times, making scheduling more consistent
  and preferring earlier slots when scores are nearly equal. [#634]

- ``Observer.parallactic_angle`` and ``Observer.target_hour_angle`` now
  transform the target to the apparent topocentric ``HADec`` frame before
  computing the hour angle, instead of subtracting the target's input-frame
  (e.g. ICRS) right ascension from the local sidereal time. This accounts for
  precession, nutation, aberration and topocentric parallax, so results
  change by ~0.1-0.4 deg for typical targets at current epochs, and by more
  close to the pole or zenith. ``parallactic_angle`` now also accepts
  ``MoonFlag`` and ``SunFlag`` targets. Its ``kind`` and ``model`` arguments
  are deprecated and ignored. [#644]

- Deprecate ``download_IERS_A``, which no longer did anything useful, and
  stop calling it on import. astroplan now leaves the IERS tables entirely to
  astropy; upgrade ``astropy-iers-data`` to update the bundled tables. The
  ``OldEarthOrientationDataWarning`` it used to issue is also deprecated. The
  IERS FAQ now describes how astropy handles the tables, including caveats
  for astropy versions before 7.2.3. [#670]

- ``AtNightConstraint`` now checks that ``max_solar_altitude`` is an angle
  when it is created, instead of failing later when evaluated. [#695]

- ``AltitudeConstraint`` with ``boolean_constraint=False`` now returns a plain
  array of scores rather than a dimensionless ``Quantity``, like the other
  constraints. [#695]

- ``plot_airmass``, ``plot_altitude`` and ``plot_parallactic`` no longer accept
  ``fmt`` in ``style_kwargs``, because they now use matplotlib's ``plot`` instead
  of the removed ``plot_date``. Use ``linestyle``, ``marker`` and ``color``
  instead. [#703]

- ``MoonSeparationConstraint`` now takes into account whether the Moon is up. If
  only ``min`` is given, the constraint is satisfied whenever the Moon is down. If
  ``max`` is given, it is never satisfied while the Moon is down. The new
  ``moon_alt_limit`` option sets the altitude below which the Moon is considered to
  be down (0 degrees by default); use ``moon_alt_limit=-90*u.deg`` to get the
  previous behavior. [#709]

- ``plot_parallactic`` now plots parallactic angles in degrees by default instead
  of radians, and accepts a ``unit`` keyword argument (e.g. ``unit=u.rad``) to
  choose another angular unit. [#717]


Bug Fixes
^^^^^^^^^

- Fix ``LocalTimeConstraint`` comparing its limits against UTC instead of the
  observer's local time (or the timezone attached to ``min``/``max``). Results
  now change for any observer not in UTC. The constraint also now works on
  multidimensional time grids and no longer overwrites ``min`` when only
  ``max`` is given. [#466]

- Fix the default ``time_range`` of ``months_observable`` ending at the start
  of December 31, so that Dec 31 was never checked. [#531]

- Fix ``PriorityScheduler`` raising ``block already occupied`` for observing
  blocks with durations at or below ``time_resolution``. Block durations are
  now rounded up to the scheduler's time grid; for example, a 55-minute block
  with 2-minute resolution now lasts 56 minutes instead of 54. [#550]

- Fix ``PhaseConstraint`` raising a ``TypeError`` when ``min`` or ``max`` is
  not given, instead of defaulting to the full phase range. [#639]

- Fix rise/set times always being returned as masked ``Time`` objects, even
  when no times are masked. Newer astropy keeps such ``Time`` objects masked,
  which broke coordinate transforms that use them (e.g. ``Observer.tonight``). [#643]

- ``SunSeparationConstraint`` and ``MoonSeparationConstraint`` no longer emit
  ``NonRotationTransformationWarning``. The minimum required astropy version
  is now 6.1. [#649]

- Fix rise, set and meridian transit times with ``which='next'`` (or
  ``'nearest'``) skipping an event shortly after the reference time and
  returning the same event one sidereal day later instead. [#651]

- Fix rise, set, transit, twilight and midnight times coming back masked when
  the next or previous event is slightly more than a day away (e.g. the Sun
  when day length is changing, or the Moon's transit) or falls exactly at the
  reference time. The search now covers one day plus a margin. Also,
  ``which='nearest'`` now returns the event on the other side of the reference
  time instead of a masked time when only one side has an event, and only
  warns when neither side does. [#656]

- Fix ``SequentialScheduler`` raising ``ValueError: longer block than slot``
  when the best block would run past the end of the schedule. Such blocks are
  now skipped, so shorter blocks can still fill the remaining time.
  ``Schedule.insert_slot`` now raises a ``ValueError`` instead of
  ``UnboundLocalError`` when the start time is not in any slot. [#664]

- Fix ``Observer.moon_phase`` failing when called without a time. It now
  uses the current time, like ``Observer.tonight``. ``Observer.moon_illumination``
  now also defaults to the current time, and ``Observer.tonight`` accepts
  anything ``Time`` accepts (e.g. a string), like the other ``Observer``
  methods. [#666]

- Fix ``EclipsingSystem.next_secondary_eclipse_time`` and
  ``next_secondary_ingress_egress_time`` ignoring ``eccentricity`` and
  ``argument_of_periapsis``. They always used phase 0.5, so for an eccentric
  orbit the times they returned did not agree with ``in_secondary_eclipse``.
  Circular orbits are unchanged. ``in_secondary_eclipse`` no longer misses part
  of a window that straddles phase 0 or 1. [#672]

- Fix rise, set, transit, twilight, noon and midnight times dropping the
  ``location`` of the input ``Time``. [#680]

- Fix rise, set and twilight times raising ``IndexError`` when the input
  ``Time`` has an array of locations, one per time. [#692]

- ``EclipsingSystem.next_primary_eclipse_time``, ``next_secondary_eclipse_time``
  and the matching ``*_ingress_egress_time`` methods now accept an array
  ``time``. The secondary methods raised ``ValueError`` for one, and the
  primary methods paired times with eclipses elementwise, giving wrong times
  for ``n_eclipses > 1``. Results now have shape
  ``time.shape + (n_eclipses,)``, plus a trailing axis of 2 for ingress and
  egress, so an array ``time`` with ``n_eclipses=1`` gives shape ``(N, 1)``
  rather than ``(N,)``. Scalar ``time`` results are unchanged. [#693]

- Fix ``PriorityScheduler`` appending an ``AltitudeConstraint`` to the list of
  constraints passed to it every time it ran, and ``SequentialScheduler``
  appending one to the scheduler's or a block's list of constraints. The
  schedulers no longer modify these lists. [#694]

- Fix ``PriorityScheduler`` raising ``IndexError`` for an empty list of
  blocks. It now returns the empty schedule, as ``SequentialScheduler`` does. [#694]

- Fix cached altitudes ignoring the atmospheric settings used for refraction.
  ``AtNightConstraint`` with and without ``force_pressure_zero``, or after the
  observer's pressure, temperature or humidity changed, could reuse solar,
  lunar or target altitudes computed with other settings. [#695]

- Fix ``MoonIlluminationConstraint`` ignoring its ``ephemeris`` argument. [#695]

- Fix the ``TypeError`` raised by ``plot_airmass`` and ``plot_altitude`` when
  ``style_kwargs`` contains a ``label``. The label now replaces the target's name
  in the legend. [#703]

- Fix ``plot_schedule_airmass`` assigning colors to targets in an arbitrary order
  that changed from run to run. Targets are now colored in order of priority. [#705]

- Fix ``plot_schedule_airmass`` returning ``None`` instead of the
  ``matplotlib.axes.Axes`` object described in its docstring. [#705]

- Open-ended ``TimeConstraint`` windows no longer impose artificial limits
  at 1950 and 2120 when the minimum or maximum time is omitted. [#708]

- ``plot_sky`` now formats integer azimuth labels without trailing ``.0`` and adds
  padding so labels (such as ``270°``) no longer overlap the outer plot circle. [#717]

- Fix ``plot_altitude`` shading the wrong ends of the y-axis when
  ``min_region`` or ``max_region`` is set. [#717]


Performance Improvements
^^^^^^^^^^^^^^^^^^^^^^^^

- Improve performance of night-time shading in ``plot_airmass``,
  ``plot_altitude``, and ``plot_schedule_airmass`` by sampling the Sun's
  altitude and interpolating twilight boundaries. Handle missing
  sunrise and twilight events at high latitudes, fix shading across
  multiple nights, and shade empty schedules. The ``show_night`` option
  now uses the darker, graded twilight shading of ``plot_airmass``. [#559]


Other Changes and Additions
^^^^^^^^^^^^^^^^^^^^^^^^^^^

- The Sun helpers (``sun_rise_time``, ``sun_set_time``, ``noon``,
  ``midnight``, ``sun_altaz``, ``is_night`` and ``altaz`` with the Sun) now
  start from ``get_body('sun', ...)`` instead of ``get_sun``; because the AltAz
  transform already applied the topocentric correction, computed altitudes
  change by less than 0.03 arcsec and rise/set times by about a millisecond. [#578]

- Minimum Python version is now 3.12, and Python 3.14 is now tested. Minimum
  versions of numpy (1.26.0) and matplotlib (3.7.3) were bumped to the oldest
  releases available for Python 3.12. [#605, #641]

- The ``oldestdeps`` test environment now uses ``tox-uv`` with uv's ``lowest``
  resolution strategy, so it tests the lower bounds declared in
  ``pyproject.toml`` (plus lower bounds for transitive dependencies in
  ``oldestdeps-constraints.txt``) instead of hand-maintained pins. This
  raised the minimum version of pytest (7.4.0), and
  added minimum versions for astroquery (0.4.7), pytest-astropy (0.11.0) and
  pytest-mpl (0.16.1). [#631]

- Fix documentation that still referred to the removed ``plot_date``, including
  the example plot in the IERS FAQ, and fix a dead documentation link. [#640]

- Add a ``dev`` extra that installs the ``all`` and ``test`` extras plus
  ``tox`` and ``tox-uv``, for running the test environments locally. [#641]

0.10.1 (2024-08-13)
-------------------

- Compatibility with numpy 2.0. [#587]

0.10 (2024-04-04)
-----------------

- Fix compatibility with astropy v6.0.

0.9.1 (2023-09-20)
------------------

- Fix bug when ``FixedTarget`` objects are passed to methods that calculate
  lunar coordinates. [#568]

0.9 (2023-07-27)
----------------

- Fix time range in ``months_observable`` to not be only in 2014. Function now
  accepts argument ``time_range`` and defaults to the current year. [#458]

- Fix ``Observer`` not having longtitude, latitude, and elevation parameters
  as class attributes. They are now properties calculated from the ``location``.

- Documentation revisions and theme update [#563]

0.8 (2021-01-26)
----------------

- Fix Read The Docs compatibility [#497]

- Move to APE 17 infrastructure, change to github actions [#493]

- Update conda channel in favor of conda-forge [#491]

- Fix for astropy cache compatibility [#481]

0.7 (2020-10-27)
----------------

- Fix compatibility with Astropy 4.X


0.6 (2019-10-08)
----------------

- Added documentation for reproducing MMTO sun rise/set times [#434]

- Deprecation of ``MAGIC_TIME`` variable, which used to be returned for targets
  that don't rise or set [#435]

- Replace deprecated astroquery service [#431]

- Fix for the broken IERS patch [#418, #425]

- Add ``GalacticLatitudeConstraint`` to constrain the galactic latitudes of
  targets. This can be useful for planning surveys for which crowding due to
  Galactic point sources is an issue. [#413]


- Add ``n_grid_points`` keyword argument to rise/set/transit functions which
  allows usersto trade off precision for speed. [#424]

0.5 (2019-07-08)
----------------

- ``observability_table`` now accepts scalars as ``time_range`` arguments, and
  gives ``'time observable'`` in this case in the resulting table. [#350]

- Bug fixes [#414, #412, #407, #401]

0.4 (2017-10-23)
----------------

- Added new ``eclipsing`` module for eclipsing binaries and transiting
  exoplanets [#315]

- Fixes for compatibility with astropy Quantity object updates [#336]

- Better PEP8 compatibility [#335]

- Using travis build stages [#330]

0.3 (2017-09-02)
----------------

- ``Observer.altaz`` and ``Constraint.__call__`` no longer returns an (MxN) grid
  of results when called with M ``target``s and N ``times``. Instead, we attempt
  to broadcast the time and target shapes, and an error is raised if this is not
  possible. This change breaks backwards compatibility but an optional argument
  ``grid_times_targets`` has been added to these methods. If set to True,
  the old behaviour is recovered. All ``Observer`` methods for which it is
  relevant have this optional argument.

- Updates for compatibility with astropy v2.0 coordinates implementation
  [#311], updates to astropy-helpers [#309], fix pytest version [#312]

0.2.1 (2016-04-27)
------------------

- Internal changes to the way calculations are done means that astropy>=1.3 is required [#285]

- Fixed bug when scheduling block list is empty [#298]

- Fixed bug in Transitioner object when no transition needed [#295]

- Update to astropy-helpers 1.3.1 [#294] and compatibility fixes for astropy 1.3 [#283]


0.2 (2016-09-20)
----------------

- Fixed bug arising from changes to distutils.ConfigParser [#177, #187, #191]

- Removed the sites module from astroplan, since it was ported to astropy [#168]

- Removed dependence on PyEphem, now using jplephem for the solar system
  ephemeris [#167]

- New API for scheduling observations (still in development)

- New ``plot_finder_image`` function makes quick finder charts [#115]

- Updates to astropy helpers and the package template [#177, #180]
