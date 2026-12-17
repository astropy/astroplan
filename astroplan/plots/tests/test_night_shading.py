# Licensed under a 3-clause BSD style license - see LICENSE.rst

from datetime import datetime, timedelta, timezone

import astropy.units as u
import numpy as np
import pytest
from astropy.coordinates import SkyCoord
from astropy.time import Time

from astroplan import FixedTarget, Observer, Schedule
from astroplan.plots import (plot_airmass, plot_altitude, plot_schedule_airmass,
                             plot_schedule_altitude)
from astroplan.plots.time_dependent import _shade_nights

plt = pytest.importorskip("matplotlib.pyplot")


def _observer(latitude):
    return Observer(latitude=latitude * u.deg, longitude=0 * u.deg)


def _target():
    return FixedTarget(coord=SkyCoord(ra=0 * u.deg, dec=20 * u.deg), name="Target")


@pytest.mark.parametrize("plot_function", [plot_airmass, plot_altitude])
@pytest.mark.parametrize(
    "latitude, date, has_shading",
    [
        (35, "2020-06-19", True),
        (60, "2020-06-19", True),
        (75, "2020-06-19", False),
        (75, "2020-12-19", True),
    ],
)
def test_night_shading_latitudes(plot_function, latitude, date, has_shading):
    observer = _observer(latitude)
    times = Time(date) + np.linspace(0, 3, 5) * u.day
    fig, ax = plt.subplots()

    plot_function(_target(), observer, times, ax=ax, brightness_shading=True)

    assert bool(ax.patches) == has_shading
    assert all(shading_patch.get_alpha() > 0 for shading_patch in ax.patches)

    if latitude == 60:
        # Astronomical twilight does not occur in summer.
        assert all(shading_patch.get_alpha() < 0.4 for shading_patch in ax.patches)

    plt.close(fig)


def test_night_shading_does_not_cover_daytime():
    observer = _observer(49)
    times = Time("2020-06-19") + np.linspace(0, 4, 13) * u.day
    noon = Time("2020-06-20 12:00:00").plot_date
    fig, ax = plt.subplots()

    plot_airmass(_target(), observer, times, ax=ax, brightness_shading=True)

    assert ax.patches

    for shading_patch in ax.patches:
        x = (
            shading_patch.get_path()
            .transformed(shading_patch.get_patch_transform())
            .vertices[:, 0]
        )
        assert not (x.min() <= noon <= x.max())

    plt.close(fig)


@pytest.mark.parametrize("date", [
    "2020-03-24",
    "2020-04-14",
    "2020-05-14",
])
def test_night_shading_boundaries(date):
    observer = Observer(latitude=32 * u.deg, longitude=-111 * u.deg)
    start = Time(date)
    end = start + 1 * u.day
    fig, ax = plt.subplots()

    _shade_nights(ax, observer, start, end)

    # Find expected crossings with a one-minute altitude scan.
    scan_times = start + np.arange(24 * 60 + 1) * u.min
    sun_altitudes = observer.sun_altaz(scan_times).alt.to_value(u.deg)
    bands = np.searchsorted([-18, -12, -6, 0], sun_altitudes)
    expected_edges = scan_times.plot_date[1:][np.diff(bands) != 0]

    # Extract the boundaries of the plotted shading.
    edges = []
    for shading_patch in ax.patches:
        x = shading_patch.get_path().transformed(
            shading_patch.get_patch_transform()).vertices[:, 0]
        edges.extend([x.min(), x.max()])

    edges = np.unique(edges)
    edges = edges[(edges > start.plot_date + 1e-7) &
                  (edges < end.plot_date - 1e-7)]

    np.testing.assert_allclose(
        edges, expected_edges, rtol=0, atol=2 / (24 * 60)
    )

    plt.close(fig)


@pytest.mark.parametrize("plot_function, ylabel, ylim", [
    (plot_schedule_airmass, "Airmass", [3.0, 1.0]),
    (plot_schedule_altitude, "Altitude", [0, 90]),
])
def test_empty_schedule_night_shading(plot_function, ylabel, ylim):
    schedule = Schedule(Time("2020-12-19"), Time("2020-12-22"))
    schedule.observer = _observer(35)
    fig, ax = plt.subplots()
    plt.sca(ax)

    plot_function(schedule, show_night=True)

    assert ax.patches
    assert ax.get_ylabel() == ylabel
    assert ax.get_xlabel() == "Time from 2020-12-19 [UTC]"
    np.testing.assert_allclose(ax.get_ylim(), ylim)
    np.testing.assert_allclose(
        ax.get_xlim(),
        [schedule.start_time.plot_date, schedule.end_time.plot_date],
        rtol=0, atol=1e-8
    )

    plt.close(fig)


def test_night_shading_local_timezone():
    observer = _observer(35)
    time = datetime(2020, 6, 19, 20, tzinfo=timezone(timedelta(hours=2)))
    fig, (ax_utc, ax_local) = plt.subplots(2, 1)

    plot_airmass(_target(), observer, time, ax=ax_utc,
                 brightness_shading=True)
    plot_airmass(_target(), observer, time, ax=ax_local,
                 brightness_shading=True, use_local_tz=True)

    # Both plots retain the same underlying UTC coordinates.
    np.testing.assert_allclose(
        ax_local.lines[0].get_xdata(),
        ax_utc.lines[0].get_xdata(),
        rtol=0, atol=1e-8
    )

    # Night shading must use the same UTC coordinates as the plotted data.
    assert ax_utc.patches
    assert len(ax_local.patches) == len(ax_utc.patches)

    for utc_patch, local_patch in zip(ax_utc.patches, ax_local.patches):
        utc_x = utc_patch.get_path().transformed(
            utc_patch.get_patch_transform()).vertices[:, 0]
        local_x = local_patch.get_path().transformed(
            local_patch.get_patch_transform()).vertices[:, 0]

        np.testing.assert_allclose(
            local_x, utc_x, rtol=0, atol=1e-8
        )
        assert local_patch.get_alpha() == utc_patch.get_alpha()

    # 18:00 UTC should display as 20:00 in the requested UTC+02:00 timezone.
    formatter = ax_local.xaxis.get_major_formatter()
    utc_time = datetime(2020, 6, 19, 18, tzinfo=timezone.utc)
    assert formatter(Time(utc_time).plot_date) == "20:00"

    plt.close(fig)


@pytest.mark.parametrize("plot_function", [plot_airmass, plot_altitude])
def test_local_timezone_naive_datetime(plot_function):
    from astroplan.exceptions import PlotWarning

    observer = _observer(35)
    time = datetime(2020, 6, 19, 20)
    fig, (ax_utc, ax_local) = plt.subplots(2, 1)

    try:
        plot_function(_target(), observer, time, ax=ax_utc)

        with pytest.warns(PlotWarning, match="timezone-naive"):
            plot_function(
                _target(), observer, time, ax=ax_local,
                use_local_tz=True
            )

        np.testing.assert_allclose(
            ax_local.lines[0].get_xdata(),
            ax_utc.lines[0].get_xdata(),
            rtol=0, atol=1e-8
        )
        assert ax_local.get_xlabel().endswith("[UTC]")
    finally:
        plt.close(fig)


@pytest.mark.parametrize("plot_function", [plot_airmass, plot_altitude])
def test_local_timezone_datetime_list(plot_function):
    offset = timezone(timedelta(hours=2))
    local_times = [
        datetime(2020, 6, 19, 20, tzinfo=offset),
        datetime(2020, 6, 19, 21, tzinfo=offset),
    ]
    expected_utc = [
        item.astimezone(timezone.utc) for item in local_times
    ]

    observer = _observer(35)
    fig, ax = plt.subplots()

    try:
        plot_function(
            _target(), observer, local_times, ax=ax,
            use_local_tz=True
        )

        np.testing.assert_allclose(
            ax.lines[0].get_xdata(),
            Time(expected_utc).plot_date,
            rtol=0, atol=1e-8
        )

        formatter = ax.xaxis.get_major_formatter()
        assert formatter(Time(expected_utc[0]).plot_date) == "20:00"
    finally:
        plt.close(fig)


@pytest.mark.parametrize("plot_function", [plot_airmass, plot_altitude])
def test_local_timezone_dst_transition(plot_function):
    from zoneinfo import ZoneInfo

    observer = _observer(35)
    time = datetime(
        2020, 3, 8, 0,
        tzinfo=ZoneInfo("US/Eastern")
    )
    fig, (ax_utc, ax_local) = plt.subplots(2, 1)

    try:
        plot_function(
            _target(), observer, time, ax=ax_utc,
            brightness_shading=True
        )
        plot_function(
            _target(), observer, time, ax=ax_local,
            brightness_shading=True, use_local_tz=True
        )

        # Both plots represent the same actual instants in UTC.
        np.testing.assert_allclose(
            ax_local.lines[0].get_xdata(),
            ax_utc.lines[0].get_xdata(),
            rtol=0, atol=1e-8
        )

        # The twilight shading must also remain aligned.
        assert len(ax_local.patches) == len(ax_utc.patches)

        for utc_patch, local_patch in zip(
            ax_utc.patches, ax_local.patches
        ):
            utc_x = utc_patch.get_path().transformed(
                utc_patch.get_patch_transform()
            ).vertices[:, 0]
            local_x = local_patch.get_path().transformed(
                local_patch.get_patch_transform()
            ).vertices[:, 0]

            np.testing.assert_allclose(
                local_x, utc_x, rtol=0, atol=1e-8
            )
            assert local_patch.get_alpha() == utc_patch.get_alpha()

        # US/Eastern jumps from 01:59 to 03:00 on this date.
        formatter = ax_local.xaxis.get_major_formatter()
        before_dst = Time(
            datetime(2020, 3, 8, 6, 30, tzinfo=timezone.utc)
        )
        after_dst = Time(
            datetime(2020, 3, 8, 7, 30, tzinfo=timezone.utc)
        )

        assert formatter(before_dst.plot_date) == "01:30"
        assert formatter(after_dst.plot_date) == "03:30"
    finally:
        plt.close(fig)


@pytest.mark.parametrize("plot_function", [plot_airmass, plot_altitude])
def test_night_shading_descending_times(plot_function):
    observer = _observer(35)
    ascending = Time("2020-06-19") + np.linspace(0, 3, 5) * u.day
    descending = ascending[::-1]
    fig, (ax_ascending, ax_descending) = plt.subplots(2, 1)

    plot_function(_target(), observer, ascending, ax=ax_ascending,
                  brightness_shading=True)
    plot_function(_target(), observer, descending, ax=ax_descending,
                  brightness_shading=True)

    assert ax_ascending.patches
    assert len(ax_ascending.patches) == len(ax_descending.patches)

    for ascending_patch, descending_patch in zip(
        ax_ascending.patches, ax_descending.patches
    ):
        ascending_x = ascending_patch.get_path().transformed(
            ascending_patch.get_patch_transform()).vertices[:, 0]
        descending_x = descending_patch.get_path().transformed(
            descending_patch.get_patch_transform()).vertices[:, 0]

        np.testing.assert_allclose(
            [ascending_x.min(), ascending_x.max()],
            [descending_x.min(), descending_x.max()],
            rtol=0, atol=1e-8
        )
        assert ascending_patch.get_alpha() == descending_patch.get_alpha()

    plt.close(fig)


@pytest.mark.mpl_image_compare(baseline_dir="baseline_images")
def test_multi_night_shading_image():
    observer = _observer(35)
    times = Time("2020-06-19") + np.linspace(0, 3, 289) * u.day
    fig, ax = plt.subplots()

    plot_airmass(_target(), observer, times, ax=ax, brightness_shading=True)

    fig.tight_layout()
    return fig
