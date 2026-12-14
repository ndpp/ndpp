import os
import sys

import pytest

# Make the test helper modules importable
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))


def pytest_addoption(parser):
    parser.addoption('--run-slow', action='store_true', default=False,
                     help='run slow tests (full processing of neutron data)')
    parser.addoption('--run-openmc', action='store_true', default=False,
                     help='run end-to-end checks against OpenMC (needs the '
                     'openmc executable, OPENMC_CROSS_SECTIONS and many cores)')


def pytest_configure(config):
    config.addinivalue_line('markers', 'slow: takes minutes to run')
    config.addinivalue_line('markers',
                            'openmc: runs OpenMC on real data (--run-openmc)')


def pytest_collection_modifyitems(config, items):
    skip_slow = pytest.mark.skip(reason='needs --run-slow')
    skip_openmc = pytest.mark.skip(reason='needs --run-openmc')
    for item in items:
        if item.get_closest_marker('openmc') is not None:
            if not config.getoption('--run-openmc'):
                item.add_marker(skip_openmc)
        elif (item.get_closest_marker('slow') is not None
              and not config.getoption('--run-slow')):
            item.add_marker(skip_slow)
