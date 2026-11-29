"""How srm_1d finds openMotor's motorlib/mathlib.

Inside openMotor (from source or a packaged exe) motorlib is already imported
and there may be no checkout on disk to find, as in a frozen exe. srm_1d must
use the host's copy instead of raising, or the openMotor plugin fails to load.
"""
import sys

import pytest

import srm_1d.fmm_grain as fg


@pytest.fixture
def fresh_setup(monkeypatch):
    fg._setup_openmotor_path()  # real setup, so motorlib/mathlib are imported
    monkeypatch.setattr(fg, '_OPENMOTOR_PATH_CONFIGURED', False)
    return monkeypatch


def test_uses_host_motorlib_without_a_checkout(fresh_setup):
    fresh_setup.setattr(fg, '_find_openmotor_root', lambda: None)
    path_before = list(sys.path)
    fg._setup_openmotor_path()
    assert fg._OPENMOTOR_PATH_CONFIGURED
    assert sys.path == path_before


def test_host_motorlib_skips_the_search(fresh_setup):
    def search():
        raise AssertionError('searched for a checkout although motorlib is imported')
    fresh_setup.setattr(fg, '_find_openmotor_root', search)
    fg._setup_openmotor_path()
    assert fg._OPENMOTOR_PATH_CONFIGURED


def test_no_checkout_and_no_motorlib_still_raises(fresh_setup):
    fresh_setup.setattr(fg, '_find_openmotor_root', lambda: None)
    # A None entry makes `import motorlib` raise ImportError.
    fresh_setup.setitem(sys.modules, 'motorlib', None)
    with pytest.raises(ImportError, match='openMotor checkout not found'):
        fg._setup_openmotor_path()
    assert not fg._OPENMOTOR_PATH_CONFIGURED
