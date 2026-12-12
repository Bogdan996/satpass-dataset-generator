"""Юнит-тесты защитных веток: нулевое движение, битый чекпоинт, неизвестный режим."""
from __future__ import annotations

from types import SimpleNamespace

import pytest

from satpass_gen import passes, state
from satpass_gen.build_rows import build_all_pass_rows, build_pass_rows
from satpass_gen.orbit_filter import is_leo


def test_zero_mean_motion_is_not_leo_and_does_not_crash():
    sat = SimpleNamespace(no_kozai=0.0, ecco=0.1)
    assert is_leo(sat) is False


def test_corrupt_state_file_raises_clear_error(tmp_path):
    (tmp_path / "_state_0.json").write_text("{not json")
    with pytest.raises(RuntimeError, match="corrupt worker state file"):
        state.load(str(tmp_path), 0)


def test_unknown_observation_arc_mode_rejected():
    with pytest.raises(ValueError, match="unknown observation_arc.mode"):
        passes.find_observation_arcs(
            None, 0.0, 1.0, 5.0, lambda jd: jd, arc_config={"mode": "bogus"}
        )


def test_n_obs_below_three_rejected():
    with pytest.raises(ValueError, match="n_obs must be >= 3"):
        build_all_pass_rows(None, 0, [], 2, None, 0.0, 0.0)
    with pytest.raises(ValueError, match="n_obs must be >= 3"):
        build_pass_rows(None, 0, 0, 1.0, 1.1, 2, None, 0.0, 0.0)


def test_scalar_inputs_accepted_by_loader_and_geometry():
    import numpy as np

    from satpass_gen import ckernels_loader as K
    from satpass_gen.geometry import make_altitude_fn, station_ecef

    # Скалярная JD для GMST оборачивается в массив длины 1.
    assert K.gmst(2460000.5).shape == (1,)

    class FakeSat:
        def sgp4_array(self, jd, fr):
            n = len(jd)
            return (
                np.zeros(n, dtype=np.int32),
                np.tile(np.array([7000.0, 0.0, 0.0]), (n, 1)),
                np.zeros((n, 3)),
            )

    fn = make_altitude_fn(FakeSat(), station_ecef(55.7558, 37.6173, 0.156), 55.7558, 37.6173)
    assert fn(2460000.5).shape == ()
    assert fn(np.array([2460000.5, 2460000.6])).shape == (2,)
