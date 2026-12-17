# Licensed under a 3-clause BSD style license - see LICENSE.rst
import copy
import datetime
import numpy as np
import astropy.units as u
from astropy.time import Time
from collections.abc import Sequence
import warnings

from ..exceptions import PlotWarning
from ..utils import _set_mpl_style_sheet

__all__ = ['plot_airmass', 'plot_schedule_airmass', 'plot_parallactic',
           'plot_altitude', 'plot_schedule_altitude']


def _secz_to_altitude(secant_z):
    """
    Convert airmass (approximated as the secant of the zenith angle) to
    an altitude (aka elevation) in degrees.

    Parameters
    ----------
    secant_z : float
        Secant of the zenith angle

    Returns
    -------
    altitude : float
        Altitude [degrees]
    """
    return np.degrees(np.pi/2 - np.arccos(1./secant_z))


def _has_twin(ax):
    """
    Solution for detecting twin axes built on `ax`. Courtesy of
    Jake Vanderplas http://stackoverflow.com/a/36209590/1340208
    """
    for other_ax in ax.figure.axes:
        if other_ax is ax:
            continue
        if other_ax.bbox.bounds == ax.bbox.bounds:
            return True
    return False


def _plot_times(time, use_local_tz):
    """Return UTC observation times and the requested display timezone."""
    tzinfo = None
    tzname = 'UTC'

    if use_local_tz:
        if isinstance(time, datetime.datetime):
            if time.tzinfo is not None and time.utcoffset() is not None:
                tzinfo = time.tzinfo
                tzname = time.tzname() or str(tzinfo)
            else:
                warnings.warn(
                    'use_local_tz=True was requested with a timezone-naive '
                    'datetime; using UTC.',
                    PlotWarning
                )

        elif (
            isinstance(time, (list, tuple))
            and len(time) > 0
            and all(isinstance(item, datetime.datetime) for item in time)
        ):
            if all(
                item.tzinfo is not None and item.utcoffset() is not None
                for item in time
            ):
                tzinfo = time[0].tzinfo

                def timezone_key(value):
                    return (
                        getattr(value, 'key', None)
                        or getattr(value, 'zone', None)
                        or str(value)
                    )

                if any(
                    timezone_key(item.tzinfo) != timezone_key(tzinfo)
                    for item in time[1:]
                ):
                    raise ValueError(
                        'All datetimes must use the same timezone when '
                        'use_local_tz=True.'
                    )

                tzname = time[0].tzname() or str(tzinfo)
            else:
                warnings.warn(
                    'use_local_tz=True requires timezone-aware datetimes; '
                    'using UTC.',
                    PlotWarning
                )
        else:
            warnings.warn(
                'use_local_tz=True cannot infer a timezone from this input. '
                'Pass a timezone-aware Python datetime or list of them; '
                'using UTC.',
                PlotWarning
            )

    time_ut = Time(time)

    if time_ut.isscalar:
        time_ut = time_ut + np.linspace(-12, 12, 100) * u.hour
    elif len(time_ut) == 1:
        warnings.warn(
            'You used a Time array of length 1. You probably meant '
            'to use a scalar. (Or maybe a list with length > 1?).',
            PlotWarning
        )

    return time_ut, tzinfo, tzname


def _format_time_axis(ax, time_ut, tzinfo, tzname):
    """
    Set up the time axis for data plotted at the UTC times ``time_ut``: show
    the ticks in ``tzinfo`` (UTC if `None`) and label the axis with the local
    date of the first time and ``tzname``.
    """
    import matplotlib.pyplot as plt
    from matplotlib import dates

    display_tz = tzinfo or datetime.timezone.utc
    ax.xaxis_date()
    ax.set_xlim([time_ut[0].plot_date, time_ut[-1].plot_date])
    ax.xaxis.set_major_locator(dates.AutoDateLocator(tz=display_tz))
    ax.xaxis.set_major_formatter(dates.DateFormatter('%H:%M', tz=display_tz))
    plt.setp(ax.get_xticklabels(), rotation=30, ha='right')

    local_date = time_ut.min().to_datetime(timezone=display_tz).date()
    ax.set_xlabel("Time from {0} [{1}]".format(local_date, tzname))


def _shade_nights(ax, observer, start, end):
    """
    Shade the time between sunset and sunrise, including twilight.
    """
    start_jd = start.utc.jd
    end_jd = end.utc.jd
    if end_jd <= start_jd:
        return

    # Sample the Sun's altitude every five minutes.
    n_intervals = max(1, int(np.ceil((end_jd - start_jd) * 24 * 12)))
    sample_jds = np.linspace(start_jd, end_jd, n_intervals + 1)
    times = Time(sample_jds, format='jd', scale='utc')
    sun_altitudes = observer.sun_altaz(times).alt.to_value(u.deg)

    horizons = np.array([-18, -12, -6, 0])
    bands = np.searchsorted(horizons, sun_altitudes)
    changes = np.flatnonzero(np.diff(bands))

    # Interpolate the times when the Sun crosses a twilight boundary.
    crossing_altitudes = horizons[np.minimum(bands[changes], bands[changes + 1])]
    fractions = ((crossing_altitudes - sun_altitudes[changes]) /
                 (sun_altitudes[changes + 1] - sun_altitudes[changes]))
    crossings = (sample_jds[changes] +
                 fractions * (sample_jds[changes + 1] - sample_jds[changes]))

    boundaries = np.concatenate(([start_jd], crossings, [end_jd]))
    alphas = np.array([0.4, 0.3, 0.2, 0.1, 0.0])
    alphas = alphas[np.r_[bands[0], bands[changes + 1]]]
    plot_times = Time(boundaries, format='jd', scale='utc').plot_date

    for left, right, alpha in zip(plot_times[:-1], plot_times[1:], alphas):
        if alpha > 0:
            ax.axvspan(left, right, ymin=0, ymax=1, color='grey', alpha=alpha, linewidth=0)


# Line width factor for the part of a curve where constraints are met
_MET_LINEWIDTH_FACTOR = 2


def _normalize_targets(targets):
    """Return a sequence of targets, rejecting non-1D arrays."""
    if isinstance(targets, np.ndarray):
        if targets.ndim != 1:
            raise ValueError("An array of targets must be one-dimensional.")
        return list(targets)
    if not isinstance(targets, Sequence):
        return [targets]
    return targets


def _constraint_violations(constraints, observer, targets, times):
    """
    Evaluate ``constraints`` once for all ``targets`` and return a boolean
    array of shape (n_targets, n_times), True where any constraint is not met.

    Score constraints (``boolean_constraint=False``) count as met wherever
    their score is non-zero. Returns `None` if there are no constraints
    (``constraints`` is `None` or empty).
    """
    if constraints is None:
        return None
    if not hasattr(constraints, '__len__'):
        constraints = [constraints]
    if len(constraints) == 0:
        return None

    met = np.logical_and.reduce([
        np.asarray(constraint(observer, targets, times=times, grid_times_targets=True)) > 0
        for constraint in constraints
    ])
    return ~met


def _plot_curve(ax, plot_times, y_values, label, style_kwargs, violated=None):
    """
    Plot one target's curve. If ``violated`` (a boolean array, True where a
    constraint is not met) is given, the curve is drawn with a thicker line
    where all constraints are met, and with a dashed line of the normal width,
    in the same color, where they are not.

    The dashed part extends one sample into the neighbouring samples, so it
    joins the solid curve and a violation of a single sample is still visible.

    A ``label`` in ``style_kwargs`` takes precedence over the ``label`` argument.
    """
    style_kwargs = dict(style_kwargs)
    label = style_kwargs.pop('label', label)

    if violated is None:
        return ax.plot(plot_times, y_values, label=label, **style_kwargs)

    import matplotlib as mpl

    y_values = np.ma.asarray(y_values)
    y = u.Quantity(np.ma.getdata(y_values)).value.astype(float)
    y[np.ma.getmaskarray(y_values)] = np.nan

    violated = np.asarray(violated, dtype=bool)
    dashed = violated.copy()
    dashed[1:] |= violated[:-1]
    dashed[:-1] |= violated[1:]

    default_linewidth = mpl.rcParams['lines.linewidth']
    linewidth = style_kwargs.get('linewidth', style_kwargs.get('lw', default_linewidth))
    met_kwargs = {key: val for key, val in style_kwargs.items() if key not in ('lw', 'linewidth')}
    met_kwargs['linewidth'] = _MET_LINEWIDTH_FACTOR * linewidth
    line, = ax.plot(plot_times, np.where(violated, np.nan, y), label=label, **met_kwargs)

    dashed_kwargs = {key: val for key, val in style_kwargs.items()
                     if key not in ('c', 'color', 'ls', 'linestyle')}
    ax.plot(plot_times, np.where(dashed, y, np.nan), color=line.get_color(), linestyle='--',
            label='_nolegend_', **dashed_kwargs)
    return line


def plot_airmass(targets, observer, time, ax=None, style_kwargs=None,
                 style_sheet=None, brightness_shading=False,
                 altitude_yaxis=False, min_airmass=1.0, min_region=None,
                 max_airmass=3.0, max_region=None, use_local_tz=False,
                 constraints=None):
    r"""
    Plots airmass as a function of time for a given target.

    If a `~matplotlib.axes.Axes` object already exists, an additional
    airmass plot will be "stacked" on it.  Otherwise, creates a new
    `~matplotlib.axes.Axes` object and plots airmass on top of that.

    When a scalar `~astropy.time.Time` object is passed in (e.g.,
    ``Time('2000-1-1')``), the resulting plot will use a 24-hour window
    centered on the time indicated, with airmass sampled at regular
    intervals throughout.
    However, the user can control the exact number and frequency of airmass
    calculations used by passing in a non-scalar `~astropy.time.Time`
    object. For instance, ``Time(['2000-1-1 23:00:00', '2000-1-1
    23:30:00'])`` will result in a plot with only two airmass measurements.

    For examples with plots, visit the documentation of
    :ref:`plots_time_dependent`.

    Parameters
    ----------
    targets : list or array of `~astroplan.FixedTarget` objects
        The celestial bodies of interest.
        If a single object is passed it will be converted to a list.

    observer : `~astroplan.Observer`
        The person, telescope, observatory, etc. doing the observing.

    time : `~astropy.time.Time`
        If scalar (e.g., ``Time('2000-1-1')``), will result in plotting target
        airmasses at 100 evenly spaced points over a 24-hour window.
        If non-scalar (e.g., ``Time(['2000-1-1'])``, ``[Time('2000-1-1')]``,
        ``Time(['2000-1-1', '2000-1-2'])``),
        will result in plotting data at the exact times specified.

    ax : `~matplotlib.axes.Axes` or None, optional.
        The `~matplotlib.axes.Axes` object to be drawn on.
        If None, uses the current ``Axes``.

    style_kwargs : dict or None, optional.
        A dictionary of keywords passed into `~matplotlib.pyplot.plot`
        to set plotting styles. A ``label`` replaces the name of the
        target in the legend; it applies to every target in ``targets``, so
        to label targets separately, plot them one at a time.

    style_sheet : dict or `None` (optional)
        matplotlib style sheet to use. To see available style sheets in
        astroplan, print *astroplan.plots.available_style_sheets*. Defaults
        to `None` (uses the current matplotlib style).

    brightness_shading : bool
        Shade background of plot to scale roughly with sky brightness. Dark
        shading signifies times when the sun is below the horizon. Default
        is `False`.

    altitude_yaxis : bool
        Add alternative y-axis on the right side of the figure with target
        altitude. Default is `False`.

    min_airmass : float
        Lower limit of y-axis airmass range in the plot. Default is ``1.0``.

    max_airmass : float
        Upper limit of y-axis airmass range in the plot. Default is ``3.0``.

    min_region : float
        If set, defines an interval between ``min_airmass`` and ``min_region``
        that will be shaded. Default is `None`.

    max_region : float
        If set, defines an interval between ``max_airmass`` and ``max_region``
        that will be shaded. Default is `None`.

    use_local_tz : bool
        If ``True`` and ``time`` is a timezone-aware Python datetime, or a list
        of them in the same timezone, show the time axis in that timezone.
        Otherwise a warning is issued and UTC is used. Defaults to ``False``.

    constraints : `~astroplan.Constraint` or list of `~astroplan.Constraint` (optional)
        Constraint(s) to show on the curves. Each target's curve is drawn
        dashed wherever any constraint is not met, and with a thicker line
        wherever all are met. Constraints that return a score instead of a
        boolean count as met wherever the score is non-zero.

    Returns
    -------
    ax : `~matplotlib.axes.Axes`
        An ``Axes`` object with added airmass vs. time plot.

    Notes
    -----
    The y-axis is inverted and shows airmasses between 1.0 and 3.0 by default.
    To change these, pass ``min_airmass``/``max_airmass`` or use
    ``ax.<set attribute>`` before drawing or saving the plot.

    """
    # Import matplotlib, set style sheet
    if style_sheet is not None:
        _set_mpl_style_sheet(style_sheet)

    import matplotlib.pyplot as plt

    # Set up plot axes and style if needed.
    if ax is None:
        ax = plt.gca()
    if style_kwargs is None:
        style_kwargs = {}
    style_kwargs = dict(style_kwargs)

    if 'lw' not in style_kwargs:
        style_kwargs.setdefault('linewidth', 1.5)
    if 'ls' not in style_kwargs and 'linestyle' not in style_kwargs:
        style_kwargs.setdefault('linestyle', '-')

    time_ut, tzinfo, tzname = _plot_times(time, use_local_tz)

    targets = _normalize_targets(targets)

    # Evaluate every constraint once for all targets (targets x times mask)
    violated = _constraint_violations(constraints, observer, targets, time_ut)

    for i, target in enumerate(targets):
        # Calculate airmass
        airmass = observer.altaz(time_ut, target).secz
        # Mask out nonsense airmasses
        masked_airmass = np.ma.array(airmass, mask=airmass < 1)

        # Some checks & info for labels.
        try:
            target_name = target.name
        except AttributeError:
            target_name = ''

        # Plot data (at the UTC times; the axis shows the requested timezone)
        _plot_curve(ax, time_ut.plot_date, masked_airmass, target_name, style_kwargs,
                    violated=None if violated is None else violated[i])

    # Format and label the time axis
    _format_time_axis(ax, time_ut, tzinfo, tzname)

    # Shade background during night time
    if brightness_shading:
        _shade_nights(ax, observer, time_ut.min(), time_ut.max())

    # Invert y-axis and set limits.
    y_lim = ax.get_ylim()
    if y_lim[1] > y_lim[0]:
        ax.invert_yaxis()
    ax.set_ylim([max_airmass, min_airmass])

    # Draw lo/hi limit regions, if present
    ymax, ymin = ax.get_ylim()       # should be (hi_limit, lo_limit)

    if max_region is not None:
        ax.axhspan(ymax, max_region, facecolor='#F9EB4E', alpha=0.10)
    if min_region is not None:
        ax.axhspan(min_region, ymin, facecolor='#F9EB4E', alpha=0.10)

    # Set labels.
    ax.set_ylabel("Airmass")

    if altitude_yaxis and not _has_twin(ax):
        altitude_ticks = np.array([90, 60, 50, 40, 30, 20])
        airmass_ticks = 1./np.cos(np.radians(90 - altitude_ticks))

        ax2 = ax.twinx()
        ax2.invert_yaxis()
        ax2.set_yticks(airmass_ticks)
        ax2.set_yticklabels(altitude_ticks)
        ax2.set_ylim(ax.get_ylim())
        ax2.set_ylabel('Altitude [degrees]')

    # Redraw figure for interactive sessions.
    ax.figure.canvas.draw()

    # Output.
    return ax


def plot_altitude(targets, observer, time, ax=None, style_kwargs=None,
                  style_sheet=None, brightness_shading=False,
                  airmass_yaxis=False, min_altitude=0, min_region=None,
                  max_altitude=90, max_region=None, use_local_tz=False,
                  constraints=None):
    r"""
    Plots altitude as a function of time for a given target.

    If a `~matplotlib.axes.Axes` object already exists, an additional
    altitude plot will be "stacked" on it.  Otherwise, creates a new
    `~matplotlib.axes.Axes` object and plots altitude on top of that.

    When a scalar `~astropy.time.Time` object is passed in (e.g.,
    ``Time('2000-1-1')``), the resulting plot will use a 24-hour window
    centered on the time indicated, with altitude sampled at regular
    intervals throughout.
    However, the user can control the exact number and frequency of altitude
    calculations used by passing in a non-scalar `~astropy.time.Time`
    object. For instance, ``Time(['2000-1-1 23:00:00', '2000-1-1
    23:30:00'])`` will result in a plot with only two altitude measurements.

    For examples with plots, visit the documentation of
    :ref:`plots_time_dependent`.

    Parameters
    ----------
    targets : list or array of `~astroplan.FixedTarget` objects
        The celestial bodies of interest.
        If a single object is passed it will be converted to a list.

    observer : `~astroplan.Observer`
        The person, telescope, observatory, etc. doing the observing.

    time : `~astropy.time.Time`
        If scalar (e.g., ``Time('2000-1-1')``), will result in plotting target
        altitudes at 100 evenly spaced points over a 24-hour window.
        If non-scalar (e.g., ``Time(['2000-1-1'])``, ``[Time('2000-1-1')]``,
        ``Time(['2000-1-1', '2000-1-2'])``),
        will result in plotting data at the exact times specified.

    ax : `~matplotlib.axes.Axes` or None, optional.
        The `~matplotlib.axes.Axes` object to be drawn on.
        If None, uses the current ``Axes``.

    style_kwargs : dict or None, optional.
        A dictionary of keywords passed into `~matplotlib.pyplot.plot`
        to set plotting styles. A ``label`` replaces the name of the
        target in the legend; it applies to every target in ``targets``, so
        to label targets separately, plot them one at a time.

    style_sheet : dict or `None` (optional)
        matplotlib style sheet to use. To see available style sheets in
        astroplan, print *astroplan.plots.available_style_sheets*. Defaults
        to `None` (uses the current matplotlib style).

    brightness_shading : bool
        Shade background of plot to scale roughly with sky brightness. Dark
        shading signifies times when the sun is below the horizon. Default
        is `False`.

    airmass_yaxis : bool
        Add alternative y-axis on the right side of the figure with target
        airmass. Default is `False`.

    min_altitude : float
        Lower limit of y-axis altitude range in the plot (in degrees).
        Default is ``0``.

    max_altitude : float
        Upper limit of y-axis altitude range in the plot (in degrees).
        Default is ``90``.

    min_region : float
        If set, defines an interval between ``min_altitude`` and ``min_region``
        that will be shaded. Default is `None`.

    max_region : float
        If set, defines an interval between ``max_altitude`` and ``max_region``
        that will be shaded. Default is `None`.

    use_local_tz : bool
        If ``True`` and ``time`` is a timezone-aware Python datetime, or a list
        of them in the same timezone, show the time axis in that timezone.
        Otherwise a warning is issued and UTC is used. Defaults to ``False``.

    constraints : `~astroplan.Constraint` or list of `~astroplan.Constraint` (optional)
        Constraint(s) to show on the curves. Each target's curve is drawn
        dashed wherever any constraint is not met, and with a thicker line
        wherever all are met. Constraints that return a score instead of a
        boolean count as met wherever the score is non-zero.

    Returns
    -------
    ax : `~matplotlib.axes.Axes`
        An ``Axes`` object with added altitude vs. time plot.
    """
    # Import matplotlib, set style sheet
    if style_sheet is not None:
        _set_mpl_style_sheet(style_sheet)

    import matplotlib.pyplot as plt

    # Set up plot axes and style if needed.
    if ax is None:
        ax = plt.gca()
    if style_kwargs is None:
        style_kwargs = {}
    style_kwargs = dict(style_kwargs)
    if 'ls' not in style_kwargs and 'linestyle' not in style_kwargs:
        style_kwargs.setdefault('linestyle', '-')
    if 'lw' not in style_kwargs:
        style_kwargs.setdefault('linewidth', 1.5)

    time_ut, tzinfo, tzname = _plot_times(time, use_local_tz)

    targets = _normalize_targets(targets)

    # Evaluate every constraint once for all targets (targets x times mask)
    violated = _constraint_violations(constraints, observer, targets, time_ut)

    for i, target in enumerate(targets):
        # Calculate altitude
        altitude = observer.altaz(time_ut, target).alt
        # Mask out nonsense altitudes
        masked_altitude = np.ma.array(altitude, mask=altitude < 0)

        # Some checks & info for labels.
        try:
            target_name = target.name
        except AttributeError:
            target_name = ''

        # Plot data
        _plot_curve(ax, time_ut.plot_date, masked_altitude, target_name, style_kwargs,
                    violated=None if violated is None else violated[i])

    # Format and label the time axis
    _format_time_axis(ax, time_ut, tzinfo, tzname)

    # Shade background during night time
    if brightness_shading:
        _shade_nights(ax, observer, time_ut.min(), time_ut.max())

    # Invert y-axis and set limits.
    # y_lim = ax.get_ylim()
    # if y_lim[1] > y_lim[0]:
    #     ax.invert_yaxis()
    ax.set_ylim([min_altitude, max_altitude])

    # Draw lo/hi limit regions, if present
    ymin, ymax = ax.get_ylim()

    if max_region is not None:
        ax.axhspan(max_region, ymax, facecolor='#F9EB4E', alpha=0.10)
    if min_region is not None:
        ax.axhspan(ymin, min_region, facecolor='#F9EB4E', alpha=0.10)

    # Set labels.
    ax.set_ylabel("Altitude")

    if airmass_yaxis and not _has_twin(ax):
        # altitude_ticks = np.array([90, 60, 50, 40, 30, 20])
        # airmass_ticks = 1./np.cos(np.radians(90 - altitude_ticks))

        airmass_ticks = np.array([1, 2, 3])
        altitude_ticks = 90 - np.degrees(np.arccos(1/airmass_ticks))

        ax2 = ax.twinx()
        # ax2.invert_yaxis()
        ax2.set_yticks(altitude_ticks)
        ax2.set_yticklabels(airmass_ticks)
        ax2.set_ylim(ax.get_ylim())
        ax2.set_ylabel('Airmass')

    # Redraw figure for interactive sessions.
    ax.figure.canvas.draw()

    # Output.
    return ax


def _plot_schedule(schedule, show_night, cmap, plot_function, empty_ylim,
                   empty_ylabel, transitions_y):
    """
    Plot the scheduled blocks over the curves drawn by ``plot_function`` for
    each target; see `plot_schedule_airmass` and `plot_schedule_altitude`.

    ``empty_ylim`` and ``empty_ylabel`` are used for the y-axis if there are no
    targets to plot. ``transitions_y`` is where to draw the line, on the lower
    edge of the plot, that puts the transitions in the legend.
    """
    import matplotlib.pyplot as plt
    from matplotlib import dates
    blocks = copy.copy(schedule.scheduled_blocks)
    sorted_blocks = sorted(schedule.observing_blocks, key=lambda x: x.priority)
    # unique targets, in order of their highest-priority block
    targets = list(dict.fromkeys(block.target for block in sorted_blocks))
    ts = (schedule.start_time +
          np.linspace(0, (schedule.end_time - schedule.start_time).value, 100) * u.day)
    targ_to_color = {}
    colors = plt.get_cmap(cmap)(np.linspace(0, 1, len(targets)))

    ax = plt.gca()
    if show_night:
        ax.xaxis_date()
        _shade_nights(ax, schedule.observer, schedule.start_time, schedule.end_time)
        if not targets:
            ax.set_xlim(schedule.start_time.plot_date, schedule.end_time.plot_date)
            ax.xaxis.set_major_formatter(dates.DateFormatter('%H:%M'))
            plt.setp(ax.get_xticklabels(), rotation=30, ha='right')
            ax.set_ylim(empty_ylim)
            ax.set_ylabel(empty_ylabel)
            ax.set_xlabel('Time from {0} [UTC]'.format(schedule.start_time.datetime.date()))

    # with the default colormap, lighter, bluer colors indicate higher priority
    for target, color in zip(targets, colors):
        plot_function(target, schedule.observer, ts, ax=ax,
                      style_kwargs=dict(color=color))
        targ_to_color[target] = color

    for block in blocks:
        if hasattr(block, 'target'):
            ax.axvspan(block.start_time.plot_date, block.end_time.plot_date,
                       fc=targ_to_color[block.target], lw=0, alpha=.6)
        else:
            ax.axvspan(block.start_time.plot_date, block.end_time.plot_date,
                       color='k')
    ax.axhline(transitions_y, color='k', label='Transitions')

    return ax


def plot_schedule_airmass(schedule, show_night=False, cmap='cool'):
    """
    Plots when observations of targets are scheduled to occur superimposed
    upon plots of the airmasses of the targets.

    Parameters
    ----------
    schedule : `~astroplan.Schedule`
        a schedule object output by a scheduler
    show_night : bool
        Shades the night-time on the plot
    cmap : str or `~matplotlib.colors.Colormap`, optional
        Colormap used to color the targets. Colors are spaced evenly over the
        colormap in order of priority, starting with the highest-priority
        target. Default is ``'cool'``.

    Returns
    -------
    ax :  `~matplotlib.axes.Axes`
        An ``Axes`` object with added airmass and schedule vs. time plot.
    """
    return _plot_schedule(schedule, show_night, cmap, plot_airmass,
                          empty_ylim=[3.0, 1.0], empty_ylabel='Airmass',
                          transitions_y=3)


def plot_schedule_altitude(schedule, show_night=False, cmap='cool'):
    """
    Plots when observations of targets are scheduled to occur superimposed
    upon plots of the altitudes of the targets.

    Parameters
    ----------
    schedule : `~astroplan.Schedule`
        a schedule object output by a scheduler
    show_night : bool
        Shades the night-time on the plot
    cmap : str or `~matplotlib.colors.Colormap`, optional
        Colormap used to color the targets. Colors are spaced evenly over the
        colormap in order of priority, starting with the highest-priority
        target. Default is ``'cool'``.

    Returns
    -------
    ax :  `~matplotlib.axes.Axes`
        An ``Axes`` object with added altitude and schedule vs. time plot.
    """
    return _plot_schedule(schedule, show_night, cmap, plot_altitude,
                          empty_ylim=[0, 90], empty_ylabel='Altitude',
                          transitions_y=0)


def plot_parallactic(target, observer, time, ax=None, style_kwargs=None,
                     style_sheet=None, unit=u.deg):
    """
    Plots parallactic angle as a function of time for a given target.

    If a `~matplotlib.axes.Axes` object already exists, an additional
    parallactic angle plot will be "stacked" on it.  Otherwise, creates a
    new `~matplotlib.axes.Axes` object and plots on top of that.

    When a scalar `~astropy.time.Time` object is passed in (e.g.,
    ``Time('2000-1-1')``), the resulting plot will use a 24-hour window
    centered on the time indicated, with parallactic angle sampled at
    regular intervals throughout.
    However, the user can control the exact number and frequency of parallactic
    angle calculations used by passing in a non-scalar `~astropy.time.Time`
    object. For instance, ``Time(['2000-1-1 23:00:00', '2000-1-1 23:30:00'])``
    will result in a plot with only two parallactic angle measurements.

    For examples with plots, visit the documentation of
    :ref:`plots_time_dependent`.

    Parameters
    ----------
    target : `~astroplan.FixedTarget`
        The celestial body of interest.

    observer : `~astroplan.Observer`
        The person, telescope, observatory, etc. doing the observing.

    time : `~astropy.time.Time`
        If scalar (e.g., ``Time('2000-1-1')``), will result in plotting target
        parallactic angle at 100 evenly spaced points over a 24-hour window.
        If non-scalar (e.g., ``Time(['2000-1-1'])``, ``[Time('2000-1-1')]``,
        ``Time(['2000-1-1', '2000-1-2'])``),
        will result in plotting data at the exact times specified.

    ax : `~matplotlib.axes.Axes` or None, optional.
        The ``Axes`` object to be drawn on.
        If None, uses the current ``Axes``.

    style_kwargs : dict or None, optional.
        A dictionary of keywords passed into `~matplotlib.pyplot.plot`
        to set plotting styles.

    style_sheet : dict or `None` (optional)
        matplotlib style sheet to use. To see available style sheets in
        astroplan, print *astroplan.plots.available_style_sheets*. Defaults
        to `None` (uses the current matplotlib style).

    unit : `~astropy.units.UnitBase` or str, optional
        Angular unit for the parallactic angle y-axis. Defaults to degrees
        (``astropy.units.deg``).

    Returns
    -------
    ax :  `~matplotlib.axes.Axes`
        An ``Axes`` object with added parallactic angle vs. time plot.

    """
    # Import matplotlib, set style sheet
    if style_sheet is not None:
        _set_mpl_style_sheet(style_sheet)

    import matplotlib.pyplot as plt

    from matplotlib import dates

    # Set up plot axes and style if needed.
    if ax is None:
        ax = plt.gca()
    if style_kwargs is None:
        style_kwargs = {}
    style_kwargs = dict(style_kwargs)
    if 'ls' not in style_kwargs and 'linestyle' not in style_kwargs:
        style_kwargs.setdefault('linestyle', '-')

    # Populate time window if needed.
    time = Time(time)
    if time.isscalar:
        time = time + np.linspace(-12, 12, 100)*u.hour
    elif len(time) == 1:
        warnings.warn('You used a Time array of length 1.  You probably meant '
                      'to use a scalar. (Or maybe a list with length > 1?).',
                      PlotWarning)

    # Calculate parallactic angle.
    unit = u.Unit(unit)
    p_angle = observer.parallactic_angle(time, target).to_value(unit)

    # Some checks & info for labels.
    assert len(time) == len(p_angle)

    if not hasattr(target, 'name'):
        target_name = ''
    else:
        target_name = target.name
    style_kwargs.setdefault('label', target_name)

    # Plot data.
    ax.plot(time.plot_date, p_angle, **style_kwargs)

    # Format the time axis
    ax.xaxis_date()
    date_formatter = dates.DateFormatter('%H:%M')
    ax.xaxis.set_major_formatter(date_formatter)
    plt.setp(ax.get_xticklabels(), rotation=30, ha='right')

    # Set labels.
    ax.set_ylabel(f"Parallactic Angle [{unit}]")
    ax.set_xlabel("Time from {0} [UTC]".format(min(time).datetime.date()))

    # Redraw figure for interactive sessions.
    ax.figure.canvas.draw()

    return ax
