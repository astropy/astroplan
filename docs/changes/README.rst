:orphan:

Changelog
=========

This directory contains "news fragments": short files with
**reStructuredText** describing a change, which are collected into
``CHANGES.rst`` when a release is made. Until then, they are shown as the
unreleased version on the changelog page of the documentation.

Each pull request with a user-facing change should add a file named
``<PULL REQUEST>.<TYPE>.rst``, where ``<PULL REQUEST>`` is the pull request
number and ``<TYPE>`` is one of:

* ``feature``: New feature.
* ``api``: API change, including changes in behavior or results.
* ``bugfix``: Bug fix.
* ``perf``: Performance improvement (significant enough to be measurable
  using the public API).
* ``other``: Other changes and additions, e.g. to dependencies or
  supported Python versions.

For example, ``123.feature.rst`` would contain::

    Add a ``my_new_feature`` option to ``my_favorite_function``.

Use full sentences, and double backticks for code. Don't add the pull request
number to the text; it is appended automatically.

A pull request may add more than one file, e.g. a new feature and a related
API change. To add more than one entry of the same type, add a counter:
``123.bugfix.rst`` and ``123.bugfix.2.rst``.

Pull requests without user-facing changes (e.g. to tests or CI) don't need a
file; a maintainer will add the ``no-changelog-entry-needed`` label.

To preview the changelog, install ``towncrier`` and run::

    towncrier build --draft --version 1.0

When making a release, ``towncrier build --version <VERSION>`` adds the new
version to ``CHANGES.rst`` and deletes the fragments.
