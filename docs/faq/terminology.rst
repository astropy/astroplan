.. _terminology:

***********
Terminology
***********

Scheduling
==========

Scheduling observations is a common task in astronomy, but terminology varies
across observatories. Here we define the scheduling terms as they are used in
`astroplan` for consistency across the code and documentation.

Core concepts
-------------

* **observing block** (**OB**, `~astroplan.ObservingBlock`): an observation of
  a target for a specified duration, priority, optional instrument
  configuration (e.g., filter), and optional per-block constraints.
* **priority**: numeric value assigned to an **observing block** that defines
  its precedence when scheduling. Lower numbers indicate higher priority
  (for example, ``1`` has higher priority than ``2``).
* **constraint** (`~astroplan.Constraint`): a condition on when a target can be
  observed (such as altitude, airmass, night time, or Moon separation).
  Constraints can be applied globally to all blocks in a scheduler or attached
  to individual observing blocks.
* **score**: the value returned by evaluating a **constraint** at a given time
  and target. Depending on the constraint's ``boolean_constraint`` setting,
  scores are either boolean (``True``/``False``) or floating-point values in
  ``[0, 1]`` where ``0`` means unobservable and ``1`` is ideal.
* **scorer** (`~astroplan.Scorer`): evaluates global and per-block constraints
  over a time grid and multiplies their **scores** into a combined score array
  for all **observing blocks**.
* **transitioner** (`~astroplan.Transitioner`) and **transition block**
  (`~astroplan.TransitionBlock`): computes the time needed to move between two
  consecutive **observing blocks** (telescope slew plus instrument
  reconfigurations such as filter changes) and creates a corresponding
  transition block, which the **scheduler** inserts into the schedule.
* **schedule** (`~astroplan.Schedule`) and **slot** (`~astroplan.Slot`): a
  time span partitioned into slots that are either open (unscheduled) or
  occupied by an **observing block** or **transition block**.
* **scheduler** (`~astroplan.Scheduler`): uses the **scores** of a list of
  **observing blocks** and a (required) **transitioner** to place the blocks
  into a **schedule**.

Built-in schedulers
-------------------

`astroplan` provides two built-in `~astroplan.Scheduler` implementations (and
users can subclass `~astroplan.Scheduler` to write custom ones; see
:ref:`scheduling-user_defined_schedulers`):

* **Sequential** (`~astroplan.SequentialScheduler`): steps forward from the
  start of the schedule and repeatedly schedules the remaining **observing
  block** with the highest **score** at the current time (accounting for any
  transition time).
* **Priority** (`~astroplan.PriorityScheduler`): sorts **observing blocks** by
  **priority** (highest priority first) and schedules each block at the open
  time slot where it achieves its highest **score**.
