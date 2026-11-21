"""Phase 1b task 4: truck-scale design example (indicative)."""
import numpy as np
import pytest

from analytical2d import study
from analytical2d.params import TEST13

Q13 = 14034.0


@pytest.fixture(scope="module")
def design():
    return study.truck_design(q13=Q13, Vs=(0.1,), LDs=(0.5, 1.0, 3.0, 6.0), Us=(35.8, 500.0),
                              t_chs=(1042.0, 900.0), N=60)


def test_radius_for_limit_inverts_1D_rise():
    R = study._R_for_limit(Q13, 200.0, TEST13.keff, 40.0)
    assert study._dT_1D_robin(Q13, R, 200.0, TEST13.keff) == pytest.approx(40.0, rel=1e-12)


def test_geometry_volume_and_source_scaling(design):
    cur, _ = design
    assert np.allclose(np.pi * cur.R_m ** 2 * cur.L_m, cur.V_m3)
    assert np.allclose(cur.Bi_L, cur.Bi_r * cur.L_m / cur.R_m)
    q900 = cur[cur.t_ch == 900.0].q_W_m3.iloc[0]
    assert q900 == pytest.approx(Q13 * 1042 / 900)


def test_2D_rise_below_infinite_cylinder_and_converging(design):
    cur, _ = design
    assert (cur.dTmax_K <= cur.dTmax_1D_K * (1 + 1e-9)).all()
    long = cur[cur.LD == 6.0]
    assert np.allclose(long.dTmax_K, long.dTmax_1D_K, rtol=1e-3)


def test_test13_geometry_reproduces_model_B():
    # Test 13 volume and L/D with U = 35.8: same T_max rise as phase 1 (309.60 - 282.5 K)
    cur, _ = study.truck_design(q13=14034.13, Vs=(TEST13.V,), LDs=(TEST13.LD,),
                                Us=(TEST13.U,), t_chs=(1042.0,))
    assert cur.dTmax_K.iloc[0] == pytest.approx(309.60 - TEST13.T_inf, abs=0.02)


def test_limits_table(design):
    _, lim = design
    assert set(lim.dT_limit_K) == {20.0, 40.0}
    assert (lim.R_max_1D_m > 0).all()
