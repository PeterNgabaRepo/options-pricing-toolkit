"""Runs the MATLAB code in Octave (skipped if Octave is not installed)."""
import itertools
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest

from options_pricing import black_scholes_formula

ROOT = Path(__file__).resolve().parents[1]
pytestmark = pytest.mark.skipif(shutil.which('octave') is None, reason = 'Octave is not installed')


def run_octave(*args):
    result = subprocess.run(['octave', '--no-gui', '--quiet', *args], cwd = ROOT, capture_output = True, text = True)
    assert result.returncode == 0, result.stderr
    return result.stdout


def test_octave_suite():
    assert 'All Octave tests passed' in run_octave('tests/octave/run_tests.m')


def largest_difference():
    """Largest |Python - MATLAB| price over a grid, and the number of prices."""
    grid = list(itertools.product([80, 100, 120], [90, 110], [.1, 2], [.01, .06], [.1, .5], [0, .03], [1, 0]))
    calls = '\n'.join(f"printf('%.17g\\n', BSPrice({S},{K},{T},{r},{vol},{q},{is_call}));"
                      for S, K, T, r, vol, q, is_call in grid)
    setup = "addpath('matlab'); if ~exist('normcdf'), addpath('tests/octave/shim'); end\n"
    matlab = np.array(run_octave('--eval', setup + calls).split(), dtype = float)
    python = np.array([black_scholes_formula(S, K, T, r, vol, 'call' if is_call else 'put', q)
                       for S, K, T, r, vol, q, is_call in grid])
    assert matlab.shape == python.shape
    return np.max(np.abs(matlab - python)), len(grid)


def test_python_and_matlab_prices_agree():
    assert largest_difference()[0] < 1e-8
