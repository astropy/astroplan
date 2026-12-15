# Licensed under a 3-clause BSD style license - see LICENSE.rst

import astropy.units as u
import numpy as np
import pytest
from astropy.coordinates import SkyCoord
from astropy.time import Time

from astroplan import FixedTarget, Observer, ObservingBlock, Schedule, TransitionBlock
from astroplan.plots import plot_schedule_airmass

plt = pytest.importorskip("matplotlib.pyplot")


@pytest.fixture
def schedule():
    """
    A schedule whose targets are A, B, C, D in order of priority, but not in
    order of time. A is observed twice.
    """
    start = Time("2020-01-01 00:00")
    schedule = Schedule(start, start + 6*u.hour)
    schedule.observer = Observer(latitude=0*u.deg, longitude=0*u.deg)
    targets = {name: FixedTarget(SkyCoord(ra*u.deg, 5*u.deg), name=name)
               for name, ra in zip('ABCD', (60, 80, 100, 120))}
    for i, (name, priority) in enumerate([('C', 3), ('A', 1), ('B', 2), ('D', 4), ('A', 5)]):
        schedule.insert_slot(start + i*u.hour,
                             ObservingBlock(targets[name], 30*u.minute, priority))
    schedule.insert_slot(start + 30*u.minute,
                         TransitionBlock.from_duration(10*u.minute))
    return schedule


@pytest.mark.parametrize("kwargs, cmap", [
    ({}, 'cool'),
    ({'cmap': 'viridis'}, 'viridis'),
    ({'cmap': plt.get_cmap('plasma')}, 'plasma'),
])
def test_schedule_airmass_colors(kwargs, cmap, schedule):
    """
    Colors span the whole colormap in order of priority, and each block has
    the color of its target's airmass curve (#616).
    """
    fig, ax = plt.subplots()
    assert plot_schedule_airmass(schedule, **kwargs) is ax

    colors = dict(zip('ABCD', plt.get_cmap(cmap)(np.linspace(0, 1, 4))))
    curves = [line for line in ax.lines if line.get_label() in colors]
    assert [line.get_label() for line in curves] == list('ABCD')
    for line in curves:
        np.testing.assert_allclose(line.get_color(), colors[line.get_label()])

    expected_patches = [colors['C'], (0, 0, 0), colors['A'], colors['B'],
                        colors['D'], colors['A']]
    assert len(ax.patches) == len(expected_patches)
    for patch, color in zip(ax.patches, expected_patches):
        np.testing.assert_allclose(patch.get_facecolor()[:3], color[:3])
    plt.close(fig)


def test_schedule_airmass_same_name_targets():
    """
    Distinct target objects with the same name (or unnamed) still match each
    block's shaded span to its own airmass curve.
    """
    start = Time("2020-01-01 00:00")
    schedule = Schedule(start, start + 3*u.hour)
    schedule.observer = Observer(latitude=0*u.deg, longitude=0*u.deg)
    t1 = FixedTarget(SkyCoord(60*u.deg, 5*u.deg), name=None)
    t2 = FixedTarget(SkyCoord(100*u.deg, 5*u.deg), name=None)
    schedule.insert_slot(start, ObservingBlock(t1, 30*u.minute, 1))
    schedule.insert_slot(start + 1*u.hour, ObservingBlock(t2, 30*u.minute, 2))

    fig, ax = plt.subplots()
    plot_schedule_airmass(schedule)

    expected = plt.get_cmap('cool')(np.linspace(0, 1, 2))
    curves = [line for line in ax.lines if line.get_label() != 'Transitions']
    assert len(curves) == 2
    assert len(ax.patches) == 2
    for curve, patch, color in zip(curves, ax.patches, expected):
        np.testing.assert_allclose(curve.get_color(), color)
        np.testing.assert_allclose(patch.get_facecolor()[:3], color[:3])
    plt.close(fig)
