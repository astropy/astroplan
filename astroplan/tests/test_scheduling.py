# Licensed under a 3-clause BSD style license - see LICENSE.rst

from itertools import pairwise

import astropy.units as u
import numpy as np
import pytest
from astropy.coordinates import EarthLocation, ITRS, SkyCoord
from astropy.time import Time
try:
    import sgp4  # noqa: F401
    HAS_SGP4 = True
except ImportError:
    HAS_SGP4 = False

from astroplan.utils import time_grid_from_range
from astroplan.observer import Observer
from astroplan.target import FixedTarget, AltAzTarget, get_skycoord
from astroplan.satellite import SGP4SatelliteTarget
from astroplan.constraints import (AirmassConstraint, AltitudeConstraint, AtNightConstraint,
                                   _get_altaz,
                                   MoonIlluminationConstraint, PhaseConstraint)
from astroplan.periodic import EclipsingSystem
from astroplan.tests.sites import site_observer
from astroplan.scheduling import (ObservingBlock, PriorityScheduler, SequentialScheduler,
                                  Transitioner, TransitionBlock, Schedule, Slot, Scorer)

vega = FixedTarget(coord=SkyCoord(ra=279.23473479 * u.deg, dec=38.78368896 * u.deg),
                   name="Vega")
rigel = FixedTarget(coord=SkyCoord(ra=78.63446707 * u.deg, dec=8.20163837 * u.deg),
                    name="Rigel")
polaris = FixedTarget(coord=SkyCoord(ra=37.95456067 * u.deg,
                                     dec=89.26410897 * u.deg), name="Polaris")

apo = Observer(EarthLocation(-1463969.30185172, -5166673.34223433, 3434985.71204565, unit='m'),
               name='APO')
targets = [vega, polaris, rigel]
default_time = Time('2016-02-06 03:00:00')
only_at_night = [AtNightConstraint()]


def test_observing_block():
    block = ObservingBlock(rigel, 1*u.minute, 0, configuration={'filter': 'b'})
    assert block.configuration['filter'] == 'b'
    assert block.target == rigel
    times_per_exposure = [1*u.minute, 4*u.minute, 15*u.minute, 5*u.minute]
    numbers_of_exposures = [100, 4, 3, 12]
    readout_time = 0.5*u.minute
    for index in range(len(times_per_exposure)):
        block = ObservingBlock.from_exposures(vega, 0, times_per_exposure[index],
                                              numbers_of_exposures[index], readout_time)
        assert (block.duration == numbers_of_exposures[index] *
                (times_per_exposure[index] + readout_time))


def test_slot():
    start_time = Time('2016-02-06 03:00:00')
    end_time = start_time + 24 * u.hour
    slot = Slot(start_time, end_time)
    slots = slot.split_slot(start_time, start_time+1*u.hour)
    assert len(slots) == 2
    assert slots[0].end == slots[1].start


def test_schedule():
    start_time = Time('2016-02-06 03:00:00')
    end_time = start_time + 24 * u.hour
    schedule = Schedule(start_time, end_time)
    assert schedule.slots[0].start == start_time
    assert schedule.slots[0].end == end_time
    assert schedule.slots[0].duration == 24*u.hour
    schedule.new_slots(0, start_time, end_time)
    assert len(schedule.slots) == 1
    new_slots = schedule.new_slots(0, start_time+1*u.hour, start_time+4*u.hour)
    assert np.abs(new_slots[0].duration - 1*u.hour) < 1*u.second
    assert np.abs(new_slots[1].duration - 3*u.hour) < 1*u.second
    assert np.abs(new_slots[2].duration - 20*u.hour) < 1*u.second


def test_schedule_to_table():
    location = EarthLocation.from_geodetic(10*u.deg, 45*u.deg, 0*u.m)
    start = Time("2026-02-05T00:00:00", scale="utc")
    end = Time("2026-02-05T00:20:00", scale="utc")

    fixed = FixedTarget(SkyCoord(ra=10*u.deg, dec=20*u.deg), name="fixed")
    horiz = AltAzTarget(
        alt=50 * u.deg,
        az=200 * u.deg,
        location=location,
        name="horiz",
        pressure=1000.0 * u.hPa,
    )
    block_fixed = ObservingBlock(
        fixed, 600 * u.second, priority=1, constraints=[AirmassConstraint(max=4)]
    )
    block_horiz = ObservingBlock(
        horiz, 600 * u.second, priority=1, constraints=[AirmassConstraint(max=4)]
    )

    schedule = Schedule(start, end)
    schedule.insert_slot(start, block_fixed)
    schedule.insert_slot(start + 600*u.second, block_horiz)

    tab = schedule.to_table(show_transitions=False, show_unused=False)

    assert "target type" in tab.colnames
    assert "target info" in tab.colnames

    assert tab["target"][0] == "fixed"
    assert tab["target type"][0] == "FixedTarget"
    info = tab["target info"][0]
    assert "00h40m00s +20d00m00s" in info.lower()

    def _as_quantity(value):
        if isinstance(value, u.Quantity):
            return value
        return float(value) * u.deg

    assert _as_quantity(tab["ra"][0]) == 10.0 * u.deg
    assert _as_quantity(tab["dec"][0]) == 20.0 * u.deg

    assert tab["target"][1] == "horiz"
    assert tab["target type"][1] == "AltAzTarget"
    info = tab["target info"][1]
    assert "alt=50" in info.lower()
    assert "az=200" in info.lower()
    assert "pressure=1000.000 hPa" in info
    assert tab["ra"][1] == ""
    assert tab["dec"][1] == ""


def test_schedule_insert_slot():
    start = Time('2016-02-06 03:00:00')
    schedule = Schedule(start, start + 5*u.hour)
    # testing for when float comparison doesn't work, does it start/end at the right time
    duration = 2*u.hour + 1*u.second
    end_time = start + duration
    block = TransitionBlock.from_duration(duration)
    schedule.insert_slot(end_time - duration, block)
    assert end_time - duration == start
    assert len(schedule.slots) == 2
    assert schedule.slots[0].start == start
    schedule = Schedule(start, start + 5*u.hour)
    # testing for when float evaluation does work
    duration = 2*u.hour
    end_time = start + duration
    block = TransitionBlock.from_duration(duration)
    schedule.insert_slot(end_time - duration, block)
    assert (end_time - duration).jd == start.jd
    assert len(schedule.slots) == 2
    assert schedule.slots[0].start.jd == start.jd


def test_schedule_insert_slot_outside_schedule():
    start = Time('2016-02-06 03:00:00')
    schedule = Schedule(start, start + 5*u.hour)
    block = TransitionBlock.from_duration(10*u.minute)
    with pytest.raises(ValueError, match='not in any slot'):
        schedule.insert_slot(start + 6*u.hour, block)


def test_schedule_change_slot_block():
    start = Time('2016-02-06 03:00:00')
    schedule = Schedule(start, start + 5 * u.hour)
    duration = 2 * u.hour
    block = TransitionBlock.from_duration(duration)
    schedule.insert_slot(start, block)
    # check that it has the correct duration
    assert np.abs(schedule.slots[0].end - duration - start) < 1*u.second
    new_duration = 1*u.minute
    new_block = TransitionBlock.from_duration(new_duration)
    schedule.change_slot_block(0, new_block)
    # check the duration changed properly, and slots are still consecutive/don't overlap
    assert np.abs(schedule.slots[0].end - new_duration - start) < 1*u.second
    assert schedule.slots[1].start == schedule.slots[0].end


def test_transitioner(observer_dependent_target):
    blocks = [ObservingBlock(t, 55 * u.minute, i) for i, t in enumerate(targets)]
    slew_rate = 1 * u.deg / u.second
    trans = Transitioner(slew_rate=slew_rate)
    start_time = Time('2016-02-06 03:00:00')
    transition = trans(blocks[0], blocks[2], start_time, apo)
    aaz = _get_altaz(start_time, apo,
                     get_skycoord([blocks[0].target, blocks[2].target]))['altaz']
    sep = aaz[0].separation(aaz[1])
    assert isinstance(transition, TransitionBlock)
    assert transition.duration == sep/slew_rate
    blocks = [ObservingBlock(vega, 10*u.minute, 0, configuration={'filter': 'v'}),
              ObservingBlock(vega, 10*u.minute, 0, configuration={'filter': 'i'}),
              ObservingBlock(rigel, 10*u.minute, 0, configuration={'filter': 'i'})]
    trans = Transitioner(slew_rate, instrument_reconfig_times={'filter': {('v', 'i'): 2*u.minute,
                                                                          'default': 5*u.minute}})
    transition1 = trans(blocks[0], blocks[1], start_time, apo)
    transition2 = trans(blocks[0], blocks[2], start_time, apo)
    transition3 = trans(blocks[1], blocks[0], start_time, apo)
    assert np.abs(transition1.duration - 2*u.minute) < 1*u.second
    assert np.abs(transition2.duration - 2*u.minute - transition.duration) < 1*u.second
    # to test the default transition
    assert np.abs(transition3.duration - 5*u.minute) < 1*u.second
    assert transition1.components is not None

    observer_dependent = ObservingBlock(observer_dependent_target, 10 * u.minute, 0)
    transition = trans(blocks[0], observer_dependent, start_time, apo)
    assert isinstance(transition, TransitionBlock)


default_transitioner = Transitioner(slew_rate=1 * u.deg / u.second)


def test_priority_scheduler():
    constraints = [AirmassConstraint(3, boolean_constraint=False)]
    blocks = [ObservingBlock(t, 55*u.minute, i) for i, t in enumerate(targets)]
    start_time = Time('2016-02-06 03:00:00')
    end_time = start_time + 18*u.hour
    scheduler = PriorityScheduler(transitioner=default_transitioner,
                                  constraints=constraints, observer=apo,
                                  time_resolution=2*u.minute)
    schedule = Schedule(start_time, end_time)
    scheduler(blocks, schedule)
    assert len(schedule.observing_blocks) == 3
    assert all(np.abs(block.end_time - block.start_time - block.duration) <
               1*u.second for block in schedule.scheduled_blocks)
    assert all([schedule.observing_blocks[0].target == polaris,
                schedule.observing_blocks[1].target == rigel,
                schedule.observing_blocks[2].target == vega])
    # polaris and rigel both peak just before the start time
    assert schedule.slots[0].block.target == polaris
    assert schedule.slots[2].block.target == rigel
    # test that the scheduler does not error when called with a partially
    # filled schedule
    scheduler(blocks, schedule)
    scheduler(blocks, schedule)

    # Check if the order of equal values is respected:
    # 1. For equal priorities in blocks
    # 2. For equal scores (boolean_constraint)
    constraints = [AirmassConstraint(3, boolean_constraint=True)]
    scheduler.constraints = constraints
    # Any resolution coarser than this may result in gaps between the blocks
    scheduler.time_resolution = 20*u.second
    # This only happens with more than 16 items or so
    targets_18 = [polaris, polaris, polaris, polaris, polaris, polaris,
                  polaris, polaris, polaris, polaris, polaris, polaris,
                  polaris, polaris, polaris, polaris, polaris, polaris]
    blocks = [ObservingBlock(t, 4*u.minute, 5, name=i) for i, t in enumerate(targets_18)]

    schedule = Schedule(start_time, end_time)
    scheduler(blocks, schedule)

    for i, t in enumerate(targets_18):
        # Order of blocks
        block = schedule.observing_blocks[i]
        assert block.name == i
        if i < len(targets_18) - 1:
            # Same score for all timeslots, should be filled from the start without gaps
            assert block.end_time.isclose(schedule.observing_blocks[i+1].start_time)


@pytest.mark.parametrize(('duration', 'expected'), [
    (1*u.minute, 2*u.minute),
    (2*u.minute, 2*u.minute),
    (3*u.minute, 4*u.minute),
])
def test_priority_scheduler_short_blocks(duration, expected):
    start = Time('2016-02-06 03:00:00')
    schedule = Schedule(start, start + 30*u.minute)
    blocks = [ObservingBlock(polaris, duration, i) for i in range(4)]
    scheduler = PriorityScheduler(constraints=[], observer=apo,
                                  transitioner=Transitioner(),
                                  time_resolution=2*u.minute)
    scheduler(blocks, schedule)

    scheduled = schedule.observing_blocks
    assert len(scheduled) == len(blocks)
    assert all(block.duration == expected for block in scheduled)
    assert all(a.end_time <= b.start_time for a, b in pairwise(scheduled))


@pytest.mark.parametrize(('start_offset', 'duration', 'resolution', 'filled'), [
    (1*u.minute, 2*u.minute, 2*u.minute, [0, 1]),
    (2*u.minute, 2*u.minute, 2*u.minute, [1]),
    (2.2*u.second, 1.5*u.second, 0.75*u.second, [2, 3, 4]),
    (2.25*u.second, 1.5*u.second, 0.75*u.second, [3, 4]),
])
def test_priority_scheduler_prefilled_indices(start_offset, duration, resolution, filled):
    start = Time('2016-02-06 03:00:00')
    schedule = Schedule(start, start + 8*resolution)
    block = ObservingBlock(polaris, duration, 0)
    schedule.insert_slot(start + start_offset, block)

    scheduler = PriorityScheduler(constraints=[], observer=apo,
                                  transitioner=Transitioner(),
                                  time_resolution=resolution)
    scheduler.schedule = schedule
    times = time_grid_from_range([schedule.start_time, schedule.end_time],
                                 time_resolution=resolution)

    expected = np.ones(len(times), bool)
    expected[filled] = False
    assert np.array_equal(scheduler._get_filled_indices(times), expected)


def test_priority_scheduler_subsecond_slot():
    start = Time('2016-02-06 03:00:00')
    schedule = Schedule(start, start + 10*u.second)
    later = ObservingBlock(polaris, 3*u.second, 0)
    schedule.insert_slot(start + 1.2*u.second, later)
    scheduler = PriorityScheduler(constraints=[], observer=apo,
                                  transitioner=Transitioner(),
                                  time_resolution=0.3*u.second)
    scheduler.schedule = schedule
    scheduler._global_constraints = []

    # One second past the requested start is already inside the next block.
    earlier = ObservingBlock(polaris, 0.3*u.second, 1)
    requested = start + 0.3*u.second
    assert scheduler.attempt_insert_block(earlier, requested, 1)
    assert schedule.observing_blocks == [earlier, later]
    assert earlier.start_time.isclose(requested)
    assert earlier.end_time.isclose(start + 0.6*u.second)
    assert later.start_time.isclose(start + 1.2*u.second)


def test_priority_scheduler_single_time():
    start = Time('2016-02-06 03:00:00')
    schedule = Schedule(start, start + 1*u.minute)
    scheduler = PriorityScheduler(constraints=[], observer=apo,
                                  transitioner=Transitioner(),
                                  time_resolution=2*u.minute)
    scheduler.schedule = schedule
    times = time_grid_from_range([schedule.start_time, schedule.end_time],
                                 time_resolution=2*u.minute)

    assert len(times) == 1
    assert scheduler._get_filled_indices(times).tolist() == [True]

    schedule.insert_slot(start, ObservingBlock(polaris, 30*u.second, 0))
    assert scheduler._get_filled_indices(times).tolist() == [False]


@pytest.mark.parametrize('resolution', [1*u.minute, 2*u.minute])
def test_priority_scheduler_reused_block(resolution):
    start = Time('2016-02-06 03:00:00')
    first = Schedule(start, start + 30*u.minute)
    scheduler = PriorityScheduler(constraints=[], observer=apo,
                                  transitioner=Transitioner(),
                                  time_resolution=2*u.minute)
    scheduler([ObservingBlock(polaris, 2*u.minute, 0)], first)

    # Reuse a scheduled block at a different position and resolution.
    block = first.observing_blocks[0]
    second = Schedule(start, start + 30*u.minute)
    second.insert_slot(start + 10*u.minute, block)
    scheduler = PriorityScheduler(constraints=[], observer=apo,
                                  transitioner=Transitioner(),
                                  time_resolution=resolution)
    blocks = [ObservingBlock(polaris, resolution, i) for i in range(12)]
    scheduler(blocks, second)

    scheduled = second.observing_blocks
    assert len(scheduled) == len(blocks) + 1
    assert block.start_time == start + 10*u.minute
    assert all(a.end_time <= b.start_time for a, b in pairwise(scheduled))
    assert not hasattr(block, 'start_idx')
    assert not hasattr(block, 'end_idx')


def test_priority_scheduler_partial_window(capsys):
    start = Time('2016-02-06 03:00:00')
    schedule = Schedule(start, start + 31*u.minute)
    blocks = [ObservingBlock(polaris, 1*u.minute, i) for i in range(16)]
    scheduler = PriorityScheduler(constraints=[], observer=apo,
                                  transitioner=Transitioner(),
                                  time_resolution=2*u.minute)
    scheduler(blocks, schedule)

    assert len(schedule.observing_blocks) == 15
    assert all(block.end_time <= schedule.end_time
               for block in schedule.observing_blocks)
    assert capsys.readouterr().out == ''


@pytest.mark.parametrize(('duration', 'resolution', 'steps'), [
    (2.1*u.second, 0.3*u.second, 7),
    (1.1*u.minute, 6.6*u.second, 10),
])
def test_priority_scheduler_rounding_precision(duration, resolution, steps):
    start = Time('2016-02-06 03:00:00')
    schedule = Schedule(start, start + 12*resolution)
    scheduler = PriorityScheduler(constraints=[], observer=apo,
                                  transitioner=Transitioner(),
                                  time_resolution=resolution)
    scheduler([ObservingBlock(polaris, duration, 0)], schedule)

    assert len(schedule.observing_blocks) == 1
    assert schedule.observing_blocks[0].duration == steps*resolution
    assert scheduler._n_grid_steps(duration) == steps


@pytest.mark.parametrize('start_offset', [0, 10])
def test_priority_scheduler_prefilled_transition(start_offset):
    start = Time('2016-02-06 03:00:00')
    schedule = Schedule(start, start + 30*u.minute)
    schedule.insert_slot(start + start_offset*u.minute,
                         ObservingBlock(polaris, 2*u.minute, 0))

    scheduler = PriorityScheduler(constraints=[], observer=apo,
                                  transitioner=Transitioner(slew_rate=1*u.deg/u.second),
                                  time_resolution=2*u.minute)
    scheduler([ObservingBlock(rigel, 2*u.minute, 1)], schedule)

    blocks = schedule.scheduled_blocks
    assert len(schedule.observing_blocks) == 2
    assert len(blocks) == 3
    assert blocks[0].target == (polaris if start_offset == 0 else rigel)
    assert isinstance(blocks[1], TransitionBlock)
    assert blocks[0].end_time <= blocks[1].start_time
    assert blocks[1].end_time <= blocks[2].start_time
    assert blocks[1].duration >= 2*u.minute
    assert (
        blocks[1].duration
        == scheduler._n_grid_steps(blocks[1].duration) * scheduler.time_resolution
    )


def test_sequential_scheduler():
    constraints = [AirmassConstraint(2.5, boolean_constraint=False)]
    blocks = [ObservingBlock(t, 55 * u.minute, i) for i, t in enumerate(targets)]
    start_time = Time('2016-02-06 03:00:00')
    end_time = start_time + 18 * u.hour
    scheduler = SequentialScheduler(constraints=constraints, observer=apo,
                                    transitioner=default_transitioner,
                                    gap_time=15*u.minute)
    schedule = Schedule(start_time, end_time)
    scheduler(blocks, schedule)
    assert len(schedule.observing_blocks) > 0
    assert all(np.abs(block.end_time - block.start_time - block.duration) <
               1*u.second for block in schedule.scheduled_blocks)
    assert all([schedule.observing_blocks[0].target == rigel,
                schedule.observing_blocks[1].target == polaris,
                schedule.observing_blocks[2].target == vega])
    # vega rises late, so its start should be later
    assert schedule.observing_blocks[2].start_time > start_time + 8*u.hour
    # test that the scheduler does not error when called with a partially
    # filled schedule
    scheduler(blocks, schedule)
    scheduler(blocks, schedule)


def test_sequential_scheduler_block_past_end():
    # The third 70-minute block no longer fits in the 3 hours; it used to be
    # chosen anyway and insert_slot raised "longer block than slot". It should
    # be skipped, and the shorter block should fill the remaining time.
    start_time = Time('2016-02-06 03:00:00')
    end_time = start_time + 3*u.hour
    durations = [70, 70, 70, 20] * u.minute
    blocks = [ObservingBlock(polaris, d, 0) for d in durations]
    scheduler = SequentialScheduler(constraints=[], observer=apo,
                                    transitioner=default_transitioner,
                                    gap_time=5*u.minute)
    schedule = Schedule(start_time, end_time)
    scheduler(blocks, schedule)
    scheduled = schedule.observing_blocks
    assert [b.duration.to_value(u.minute) for b in scheduled] == pytest.approx([70, 70, 20])
    assert all(b.end_time <= end_time for b in scheduled)


def test_scheduling_target_down():
    # Polaris never rises at Las Campanas
    lco = site_observer('LCO')
    block = [ObservingBlock(polaris, 1 * u.min, 0)]
    start_time = Time('2016-02-06 03:00:00')
    end_time = start_time + 3*u.day
    scheduler1 = SequentialScheduler(only_at_night, lco, default_transitioner,
                                     gap_time=2*u.hour)
    schedule = Schedule(start_time, end_time)
    schedule1 = scheduler1(block, schedule)
    assert len(schedule1.observing_blocks) == 0
    scheduler2 = PriorityScheduler(only_at_night, lco, default_transitioner,
                                   time_resolution=30 * u.minute)
    schedule = Schedule(start_time, end_time)
    schedule2 = scheduler2(block, schedule)
    assert len(schedule2.observing_blocks) == 0


def test_scheduling_during_day():
    block = [ObservingBlock(polaris, 1 * u.min, 0)]
    day = Time('2016-02-06 03:00:00')
    start_time = apo.midnight(day) + 10*u.hour
    end_time = start_time + 6*u.hour
    scheduler1 = SequentialScheduler(only_at_night, apo, default_transitioner,
                                     gap_time=30*u.minute)
    schedule = Schedule(start_time, end_time)
    schedule1 = scheduler1(block, schedule)
    assert len(schedule1.observing_blocks) == 0
    scheduler2 = PriorityScheduler(only_at_night, apo, default_transitioner,
                                   time_resolution=2 * u.minute)
    schedule = Schedule(start_time, end_time)
    schedule2 = scheduler2(block, schedule)
    assert len(schedule2.observing_blocks) == 0
# bring this back when MoonIlluminationConstraint is working properly


def test_scheduling_moon_up():
    block = [ObservingBlock(polaris, 30 * u.min, 0)]
    # on february 23 the moon was up between the start/end times defined below
    day = Time('2016-02-23 03:00:00')
    start_time = apo.midnight(day) - 2 * u.hour
    end_time = start_time + 6 * u.hour
    constraints = [AtNightConstraint(), MoonIlluminationConstraint(max=0)]
    scheduler1 = SequentialScheduler(constraints, apo, default_transitioner,
                                     gap_time=30*u.minute)
    schedule = Schedule(start_time, end_time)
    schedule1 = scheduler1(block, schedule)
    assert len(schedule1.observing_blocks) == 0
    scheduler2 = PriorityScheduler(constraints, apo, default_transitioner,
                                   time_resolution=20*u.minute)
    schedule = Schedule(start_time, end_time)
    schedule2 = scheduler2(block, schedule)
    assert len(schedule2.observing_blocks) == 0


def test_schedule_eclipsers():
    loc = EarthLocation(*u.Quantity((5327448.9957829,
                                     -1718665.73869569,
                                     3051566.90295403), unit=u.m))
    lapalma = Observer(location=loc)
    nnser = FixedTarget(coord=SkyCoord("15 52 56.131 +12 54 44.68", unit=(u.hour, u.deg)),
                        name='NN Ser')
    period = 0.1300801417*u.d
    nnser_eclipses = EclipsingSystem(Time(57459.8372148, format='mjd'),
                                     period, duration=0.15*period)

    # schedule an eclipse. Do this by having a constraint which is only
    # valid in the narrow phase range you want observed, and an OB whose
    # duration is only slightly shorter than the phase constraint.
    # This block can then only be scheduled covering the eclipse.
    pc = PhaseConstraint(nnser_eclipses, min=0.9, max=0.1)
    # make OB one minute shorter than duration to allow scheduling
    block = [ObservingBlock(nnser, 0.2*period - 1*u.min, 0)]

    constraints = [pc]
    start_time = Time('2017-05-24 22:00:00')
    end_time = Time('2017-05-24 23:20:00')
    scheduler = PriorityScheduler(constraints, lapalma, default_transitioner,
                                  time_resolution=10*u.s)
    schedule = Schedule(start_time, end_time)
    scheduled = scheduler(block, schedule)
    # check scheduled at all
    assert len(scheduled.observing_blocks) == 1
    sblock = scheduled.observing_blocks[0]
    ingress, egress = nnser_eclipses.next_primary_ingress_egress_time(Time('2017-05-24T22:00:00')).T
    # check whole eclipse was scheduled
    assert sblock.start_time < ingress
    assert sblock.end_time > egress


def test_scorer(observer_dependent_target):
    constraint = AirmassConstraint(max=4)
    times = time_grid_from_range(Time(['2016-02-06 00:00', '2016-02-06 08:00']),
                                 time_resolution=20*u.minute)
    c = constraint(apo, [vega, rigel], times, grid_times_targets=True)
    block = ObservingBlock(vega, 1*u.hour, 0, constraints=[constraint])
    block2 = ObservingBlock(rigel, 1*u.hour, 0, constraints=[constraint])
    scorer = Scorer.from_start_end([block, block2], apo, Time('2016-02-06 00:00'),
                                   Time('2016-02-06 08:00'))
    assert scorer.targets == [vega, rigel]
    scores = scorer.create_score_array(time_resolution=20*u.minute)
    assert np.array_equal(c, scores)

    constraint2 = AirmassConstraint(max=2, boolean_constraint=False)
    c2 = constraint2(apo, [vega, rigel], times, grid_times_targets=True)
    block = ObservingBlock(vega, 1*u.hour, 0, constraints=[constraint])
    block2 = ObservingBlock(rigel, 1*u.hour, 0, constraints=[constraint2])
    # vega's score should be = c[0], rigel's should be =  c2[1]
    scorer = Scorer.from_start_end([block, block2], apo, Time('2016-02-06 00:00'),
                                   Time('2016-02-06 08:00'))
    scores = scorer.create_score_array(time_resolution=20 * u.minute)
    assert np.array_equal(c[0], scores[0])
    assert np.array_equal(c2[1], scores[1])

    block = ObservingBlock(vega, 1*u.hour, 0)
    block2 = ObservingBlock(rigel, 1*u.hour, 0)
    scorer = Scorer.from_start_end([block, block2], apo, Time('2016-02-06 00:00'),
                                   Time('2016-02-06 08:00'), [constraint2])
    scores = scorer.create_score_array(time_resolution=20 * u.minute)
    # the ``global_constraint``: constraint2 should have applied to the blocks
    assert np.array_equal(c2, scores)

    observer_dependent = ObservingBlock(observer_dependent_target, 1 * u.hour, 0)
    scorer = Scorer.from_start_end(
        [observer_dependent], apo, Time("2016-02-06 00:00"), Time("2016-02-06 01:00")
    )
    scores = scorer.create_score_array(time_resolution=20 * u.minute)
    assert scores.shape == (1, 3)


def test_scorer_mixed_targets():
    location = EarthLocation.from_geodetic(10*u.deg, 45*u.deg, 0*u.m)
    observer = Observer(location=location, pressure=0*u.bar, temperature=0*u.deg_C,
                        relative_humidity=0.0, timezone="UTC")

    start = Time("2026-02-05T00:00:00", scale="utc")
    end = Time("2026-02-05T01:00:00", scale="utc")

    fixed = FixedTarget(SkyCoord(ra=10*u.deg, dec=20*u.deg), name="fixed")
    horiz = AltAzTarget(alt=50*u.deg, az=200*u.deg, location=location, name="horiz")

    blocks = [
        ObservingBlock(fixed, 300*u.second, priority=1, constraints=[AirmassConstraint(max=4)]),
        ObservingBlock(horiz, 300*u.second, priority=1, constraints=[AirmassConstraint(min=4)]),
    ]

    schedule = Schedule(start, end)
    scorer = Scorer(blocks, observer, schedule, global_constraints=[AirmassConstraint(max=4)])

    score = scorer.create_score_array(time_resolution=10*u.minute)

    assert score.shape == (len(blocks), 6)  # 1 hour / 10 min


@pytest.mark.skipif(not HAS_SGP4, reason="sgp4 is not installed")
def test_priority_scheduler_SGP4SatelliteTarget():
    iss = SGP4SatelliteTarget(tle=(
        "1 25544U 98067A   23215.27256123  .00041610  00000-0  73103-3 0  9990",
        "2 25544  51.6403  95.2411 0000623 157.9606 345.0624 15.50085581409092",
    ), name="ISS (ZARYA)")
    start_time = iss.epoch

    satellite_itrs = iss.get_teme(start_time).transform_to(ITRS(obstime=start_time))
    satellite_location = EarthLocation.from_geocentric(*satellite_itrs.cartesian.xyz)
    lon, lat, _ = satellite_location.to_geodetic()
    observer = Observer(location=EarthLocation.from_geodetic(lon, lat, 0*u.m),
                        pressure=0*u.bar)

    block = ObservingBlock(iss, 30*u.second, 0)
    scheduler = PriorityScheduler(
        transitioner=default_transitioner,
        constraints=[AirmassConstraint(max=10)],
        observer=observer,
        time_resolution=10*u.second,
    )
    schedule = Schedule(start_time, start_time + 5*u.minute)
    scheduler([block], schedule)
    assert len(schedule.observing_blocks) == 1

    table = schedule.to_table()
    row = table[table["target type"] == "SGP4SatelliteTarget"][0]
    assert row["target info"].startswith("#25544 epoch 2023-08-03 06:32:29")
    assert "ra" in table.colnames
    assert "dec" in table.colnames
    assert row["ra"] == ""
    assert row["dec"] == ""

    # Transitioner
    transition = default_transitioner(ObservingBlock(vega, 30*u.second, 0), block,
                                      start_time, observer)
    assert isinstance(transition, TransitionBlock)

    # Scorer with mixed blocks
    blocks = [ObservingBlock(vega, 30*u.second, 0), block]
    scorer = Scorer.from_start_end(
        blocks, observer, start_time, start_time + 5*u.minute,
        [AirmassConstraint(max=10)]
    )
    scores = scorer.create_score_array(time_resolution=10*u.second)
    assert scores.shape[0] == 2


@pytest.mark.parametrize('global_constraints', [[AtNightConstraint()], None])
@pytest.mark.parametrize('scheduler_class', [PriorityScheduler, SequentialScheduler])
def test_scheduler_does_not_modify_constraints(scheduler_class, global_constraints):
    """
    Running a scheduler, repeatedly, does not change the lists of constraints
    passed to it or to the blocks (#681).
    """
    start = Time('2016-02-06 03:00:00')
    block_constraints = [MoonIlluminationConstraint(max=1)]
    scheduler = scheduler_class(constraints=global_constraints, observer=apo,
                                transitioner=Transitioner(),
                                time_resolution=5*u.minute)
    # The block with its own constraints has the highest priority, so it is
    # scheduled first
    blocks = [ObservingBlock(rigel, 10*u.minute, 0, constraints=block_constraints),
              ObservingBlock(polaris, 10*u.minute, 1)]

    for _ in range(3):
        schedule = scheduler(blocks, Schedule(start, start + 2*u.hour))

    assert scheduler.constraints is global_constraints
    if global_constraints is not None:
        assert len(global_constraints) == 1
    assert len(block_constraints) == 1
    assert blocks[0].constraints is block_constraints
    assert blocks[1].constraints is None

    # The scheduled blocks still keep targets above the horizon
    assert len(schedule.observing_blocks) == 2
    for block in schedule.observing_blocks:
        assert any(isinstance(c, AltitudeConstraint) for c in block.constraints)


@pytest.mark.parametrize('scheduler_class', [PriorityScheduler, SequentialScheduler])
def test_scheduler_no_blocks(scheduler_class):
    """
    Scheduling an empty list of blocks gives an empty schedule (#682).
    """
    start = Time('2016-02-06 03:00:00')
    scheduler = scheduler_class(constraints=[], observer=apo,
                                transitioner=Transitioner(),
                                time_resolution=5*u.minute)
    schedule = scheduler([], Schedule(start, start + 2*u.hour))
    assert schedule.observing_blocks == []
    assert schedule.scheduled_blocks == []
