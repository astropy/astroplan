# Licensed under a 3-clause BSD style license - see LICENSE.rst
import warnings
import numpy as np
import pytest

from astropy.coordinates import EarthLocation, SkyCoord
from astropy import units as u
from astropy.time import Time

from astroplan.exceptions import PlotWarning

try:
    import matplotlib  # noqa
    HAS_MATPLOTLIB = True
except ImportError:
    HAS_MATPLOTLIB = False


# TODO: replace this with actual plot checks once these
# issues are resolved:
# https://github.com/astropy/astroplan/issues/65
# https://github.com/astropy/astroplan/issues/74
@pytest.mark.skipif('not HAS_MATPLOTLIB')
@pytest.mark.mpl_image_compare(baseline_dir='baseline_images')
def test_image_example():
    import matplotlib.pyplot as plt

    fig = plt.figure()
    ax = fig.add_subplot(1, 1, 1)
    ax.plot([1, 2, 3])

    return fig


@pytest.mark.skipif('not HAS_MATPLOTLIB')
@pytest.mark.mpl_image_compare(baseline_dir='baseline_images')
def test_timezone():
    import datetime
    import zoneinfo

    import matplotlib.pyplot as plt

    from astroplan import Observer
    from astroplan.plots.time_dependent import plot_airmass

    betelgeuse = SkyCoord(88.79293899*u.deg, 7.407064*u.deg, frame='icrs')
    subaru = EarthLocation.from_geodetic(-155.4761111111111*u.deg,
                                         19.825555555555564*u.deg, 4139*u.m)
    observer = Observer(subaru)
    # Eastern time... because you're remote-operating Subaru from home...?
    # Use a fixed time so the image is reproducible.
    time_ET = datetime.datetime(2020, 1, 15, 20, 0,
                                tzinfo=zoneinfo.ZoneInfo('US/Eastern'))

    fig, ax = plt.subplots()
    plot_airmass(betelgeuse, observer, time_ET, ax=ax, use_local_tz=True)
    fig.tight_layout()

    return fig


@pytest.mark.skipif('not HAS_MATPLOTLIB')
def test_plot_altitude():
    import matplotlib.pyplot as plt

    from astroplan import Observer
    from astroplan.target import FixedTarget
    from astroplan.plots.time_dependent import plot_altitude

    location = EarthLocation.from_geodetic(lon=0*u.deg, lat=51*u.deg, height=0*u.m)
    observer = Observer(location=location)
    target = FixedTarget(coord=SkyCoord(ra=10*u.deg, dec=45*u.deg), name='test')
    time = Time('2024-01-01 00:00:00')

    fig, ax = plt.subplots()
    result = plot_altitude(target, observer, time, ax=ax)
    assert result is ax
    plt.close(fig)


@pytest.mark.skipif('not HAS_MATPLOTLIB')
def test_plot_altitude_regions():
    import matplotlib.pyplot as plt

    from astroplan import Observer
    from astroplan.target import FixedTarget
    from astroplan.plots.time_dependent import plot_altitude

    location = EarthLocation.from_geodetic(lon=0*u.deg, lat=51*u.deg, height=0*u.m)
    observer = Observer(location=location)
    target = FixedTarget(coord=SkyCoord(ra=10*u.deg, dec=45*u.deg), name='test')
    time = Time('2024-01-01 00:00:00')

    fig, ax = plt.subplots()
    plot_altitude(target, observer, time, ax=ax, min_altitude=10, max_altitude=85,
                  min_region=20, max_region=75)
    spans = sorted(
        (extents.ymin, extents.ymax)
        for extents in (patch.get_path().get_extents(patch.get_patch_transform())
                        for patch in ax.patches)
    )
    assert spans == [(10, 20), (75, 85)]
    plt.close(fig)


@pytest.mark.skipif('not HAS_MATPLOTLIB')
def test_plot_altitude_local_timezone():
    import datetime
    import zoneinfo

    import matplotlib.pyplot as plt

    from astroplan import Observer
    from astroplan.target import FixedTarget
    from astroplan.plots.time_dependent import plot_altitude

    location = EarthLocation.from_geodetic(
        lon=0 * u.deg,
        lat=51 * u.deg,
        height=0 * u.m
    )
    observer = Observer(location=location)
    target = FixedTarget(
        coord=SkyCoord(ra=10 * u.deg, dec=45 * u.deg),
        name='test'
    )

    time = datetime.datetime(
        2020, 1, 15, 20, 0,
        tzinfo=zoneinfo.ZoneInfo('US/Eastern')
    )

    fig, ax = plt.subplots()
    try:
        result = plot_altitude(
            target,
            observer,
            time,
            ax=ax,
            use_local_tz=True,
            brightness_shading=True
        )

        assert result is ax
        assert ax.get_xlabel().endswith('[EST]')
    finally:
        plt.close(fig)


@pytest.mark.skipif('not HAS_MATPLOTLIB')
def test_plot_altitude_single_time_array_warning():
    import matplotlib.pyplot as plt

    from astroplan import Observer
    from astroplan.target import FixedTarget
    from astroplan.plots.time_dependent import plot_altitude

    location = EarthLocation.from_geodetic(
        lon=0 * u.deg, lat=51 * u.deg, height=0 * u.m
    )
    observer = Observer(location=location)
    target = FixedTarget(
        coord=SkyCoord(ra=10 * u.deg, dec=45 * u.deg),
        name='test'
    )
    time = Time(['2024-01-01 00:00:00'])

    fig, ax = plt.subplots()
    try:
        with warnings.catch_warnings():
            warnings.filterwarnings(
                'ignore',
                message='Attempting to set identical low and high xlims',
                category=UserWarning
            )

            with pytest.warns(
                PlotWarning,
                match='Time array of length 1'
            ):
                result = plot_altitude(
                    target, observer, time, ax=ax
                )

        assert result is ax
    finally:
        plt.close(fig)


@pytest.mark.skipif('not HAS_MATPLOTLIB')
def test_plot_parallactic():
    import matplotlib.pyplot as plt

    from astroplan import Observer
    from astroplan.target import FixedTarget
    from astroplan.plots.time_dependent import plot_parallactic

    location = EarthLocation.from_geodetic(lon=0*u.deg, lat=51*u.deg, height=0*u.m)
    observer = Observer(location=location)
    target = FixedTarget(coord=SkyCoord(ra=10*u.deg, dec=45*u.deg), name='test')
    times = Time('2024-01-01 00:00:00') + np.linspace(-6, 6, 5)*u.hour
    expected = observer.parallactic_angle(times, target)

    fig, ax = plt.subplots()
    result = plot_parallactic(target, observer, Time('2024-01-01 00:00:00'), ax=ax)
    assert result is ax
    assert ax.get_ylabel() == "Parallactic Angle [deg]"
    assert len(ax.lines[0].get_ydata()) == 100
    plt.close(fig)

    fig, ax = plt.subplots()
    result = plot_parallactic(target, observer, times, ax=ax)
    assert result is ax
    assert ax.get_ylabel() == "Parallactic Angle [deg]"
    np.testing.assert_allclose(ax.lines[0].get_ydata(), expected.to_value(u.deg))
    plt.close(fig)

    for unit in (u.rad, 'rad'):
        fig, ax = plt.subplots()
        plot_parallactic(target, observer, times, ax=ax, unit=unit)
        assert ax.get_ylabel() == "Parallactic Angle [rad]"
        np.testing.assert_allclose(ax.lines[0].get_ydata(), expected.to_value(u.rad))
        plt.close(fig)

    fig, ax = plt.subplots()
    with pytest.raises(u.UnitConversionError):
        plot_parallactic(target, observer, times, ax=ax, unit=u.m)
    plt.close(fig)


def _plot_sky_setup():
    from astroplan import Observer
    from astroplan.target import FixedTarget

    location = EarthLocation.from_geodetic(lon=0*u.deg, lat=51*u.deg, height=0*u.m)
    observer = Observer(location=location)
    # Circumpolar-ish target that dips below the horizon for part of the day
    target = FixedTarget(coord=SkyCoord(ra=10*u.deg, dec=20*u.deg), name='test')
    time = Time('2024-01-01 00:00:00') + np.arange(24)*u.hour
    above = observer.altaz(time, target).alt >= 0*u.deg
    # Make sure the test exercises masking of below-horizon points
    assert 0 < above.sum() < len(time)
    return observer, target, time, above


@pytest.mark.skipif('not HAS_MATPLOTLIB')
def test_plot_sky_defaults():
    import matplotlib.pyplot as plt

    from astroplan.plots import plot_sky

    observer, target, time, above = _plot_sky_setup()
    fig = plt.figure()
    ax = fig.add_subplot(projection='polar')
    result = plot_sky(target, observer, time, ax=ax)
    assert result is ax
    assert len(ax.texts) == 0
    assert len(ax.collections[0].get_offsets()) == above.sum()
    plt.close(fig)


@pytest.mark.skipif('not HAS_MATPLOTLIB')
def test_plot_sky_hours_value():
    import matplotlib.pyplot as plt

    from astroplan.plots import plot_sky

    observer, target, time, above = _plot_sky_setup()
    hours = np.arange(len(time)) + 0.25
    fig = plt.figure()
    ax = fig.add_subplot(projection='polar')
    plot_sky(target, observer, time, ax=ax, hours_value=list(hours))

    offsets = ax.collections[0].get_offsets()
    assert [t.get_text() for t in ax.texts] == [f"{h:.1f}" for h in hours[above]]
    np.testing.assert_allclose([t.xy for t in ax.texts], offsets)
    plt.close(fig)


@pytest.mark.skipif('not HAS_MATPLOTLIB')
def test_plot_sky_hours_value_scalar_time():
    import matplotlib.pyplot as plt

    from astroplan.plots import plot_sky

    observer, target, time, above = _plot_sky_setup()
    t = time[above][0]
    fig = plt.figure()
    ax = fig.add_subplot(projection='polar')
    plot_sky(target, observer, t, ax=ax, hours_value=3)
    assert [t.get_text() for t in ax.texts] == ["3.0"]
    plt.close(fig)


@pytest.mark.skipif('not HAS_MATPLOTLIB')
def test_plot_sky_hours_value_wrong_length():
    import matplotlib.pyplot as plt

    from astroplan.plots import plot_sky

    observer, target, time, _ = _plot_sky_setup()
    fig = plt.figure()
    ax = fig.add_subplot(projection='polar')
    with pytest.raises(ValueError, match="same length"):
        plot_sky(target, observer, time, ax=ax, hours_value=[1, 2])
    plt.close(fig)


@pytest.mark.skipif('not HAS_MATPLOTLIB')
def test_plot_sky_color_array_masked():
    import matplotlib.pyplot as plt

    from astroplan.plots import plot_sky

    observer, target, time, above = _plot_sky_setup()
    values = np.arange(len(time), dtype=float)
    fig = plt.figure()
    ax = fig.add_subplot(projection='polar')
    plot_sky(target, observer, time, ax=ax,
             style_kwargs={'c': values, 'cmap': 'viridis'})
    np.testing.assert_array_equal(ax.collections[0].get_array(), values[above])
    plt.close(fig)


@pytest.mark.skipif('not HAS_MATPLOTLIB')
def test_plot_sky_single_color():
    import matplotlib.pyplot as plt
    from matplotlib.colors import to_rgba

    from astroplan.plots import plot_sky

    observer, target, time, above = _plot_sky_setup()
    fig = plt.figure()
    ax = fig.add_subplot(projection='polar')
    plot_sky(target, observer, time, ax=ax, style_kwargs={'c': 'red'})
    np.testing.assert_allclose(ax.collections[0].get_facecolor()[0], to_rgba('red'))
    plt.close(fig)


@pytest.mark.skipif('not HAS_MATPLOTLIB')
def test_plot_sky_theta_labels():
    import matplotlib.pyplot as plt

    from astroplan.plots import plot_sky

    observer, target, time, _ = _plot_sky_setup()
    fig = plt.figure()
    ax = fig.add_subplot(projection='polar')
    plot_sky(target, observer, time, ax=ax)
    labels = [t.get_text() for t in ax.get_xticklabels()]
    assert labels == ['N\n0° Az', '45°', 'E\n90°', '135°', 'S\n180°', '225°', 'W\n270°', '']
    assert ax.xaxis.majorTicks[0].get_pad() == 12
    plt.close(fig)

    fig = plt.figure()
    ax = fig.add_subplot(projection='polar')
    plot_sky(target, observer, time, ax=ax, az_label_offset=0.5*u.deg)
    labels = [t.get_text() for t in ax.get_xticklabels()]
    assert labels[0] == 'N\n0.5° Az'
    assert labels[6] == 'W\n270.5°'
    plt.close(fig)
