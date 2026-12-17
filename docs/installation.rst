.. include:: references.txt

.. _installation:

************
Installation
************

Requirements
============

**astroplan** works on Linux, macOS, and Windows.
It requires Python 3.12+ as well as numpy, astropy, and tzdata.
Additional features are available when you install `Matplotlib`_
and `astroquery`_.

Installation
============

You can install the stable version of astroplan from PyPI with::

    pip install astroplan

or from anaconda::

    conda install -c conda-forge astroplan

Alternatively, you can install the latest developer version of astroplan by
cloning the git repository::

    git clone https://github.com/astropy/astroplan

...then installing the package with::

    cd astroplan
    pip install .

Testing
=======

If you want to check that all the tests are running correctly with your Python
configuration, run the following from the top-level directory of a copy of the
`source code <https://github.com/astropy/astroplan>`__::

    pip install -e ".[test]"
    pytest astroplan docs

If there are no errors, you are good to go!

.. note::
    If you want to run the tests that access the internet, run
    ``pytest astroplan docs --remote-data=any`` with an active internet
    connection.  Also, if you want the tests that check plotting to work,
    you need `Matplotlib`_ and `pytest-mpl`_.

More
====

astroplan is an `astropy <https://astropy.org>`__ coordinated package, so installation
and testing for the two are quite similar! Please see
:ref:`astropy's installation page <astropy:installing-astropy>`
for more information.
