"""Phase 1b task 2: transient 2D finite-volume solver."""
import numpy as np
import pytest

from analytical2d import fd, transient as tr
from analytical2d import reference as ref
from analytical2d.params import TEST13

Q = 14000.0


@pytest.mark.parametrize("Bi_r,Bi_L", [(3.9, 2.0), (np.inf, np.inf), (3.9, 0.0)])
def test_steady_limit_equals_steady_fd(Bi_r, Bi_L):
    p = TEST13.with_LD(1.0)
    src = tr.Sources.constant(Q, 290.0)
    r = tr.run(p, Bi_r, Bi_L, src, Nr=20, Nz=40, dt=2000.0, t_end=4e5, w=1.0, T0=290.0)
    f = fd.solve(p.eps, Bi_r, Bi_L, 20, 40)
    T_ref = 290.0 if np.isinf(Bi_r) else p.T_inf
    assert np.allclose(r.T_field, T_ref + Q * p.R ** 2 / p.keff * f.theta, atol=1e-8)


def test_adiabatic_uniform_source_rises_linearly():
    src = tr.Sources.constant(Q, 0.0)
    r = tr.run(TEST13, 0.0, 0.0, src, Nr=10, Nz=4, dt=10.0, t_end=1000.0)
    assert np.allclose(r.T_field, 281.0 + Q * 1000.0 / TEST13.rhoc_eff, atol=1e-9)


@pytest.mark.parametrize("Bi_r,Bi_L,inlet", [(3.9, 2.0, False), (3.9, 30.0, True),
                                             (np.inf, np.inf, False)])
def test_energy_conservation(Bi_r, Bi_L, inlet):
    t = np.linspace(0, 1000, 11)
    src = tr.Sources(t, 2e4 * np.exp(-t / 500), 4e3 + 0 * t, 281 + 0.01 * t)
    r = tr.run(TEST13.with_LD(1.0), Bi_r, Bi_L, src, Nr=20, Nz=30, dt=5.0, t_end=1000.0,
               inlet=inlet)
    assert r.energy_rel_err < 1e-10          # report criterion: < 1 %
    assert r.E_out[-1] > 0 and r.E_acc[-1] > 0


def test_crank_nicolson_second_order_in_time():
    t = np.linspace(0, 400, 401)
    src = tr.Sources(t, 2e4 * np.exp(-t / 100), 0 * t, 281 + 0 * t)
    p = TEST13.with_LD(1.0)
    T = [tr.run(p, 3.9, 2.0, src, Nr=10, Nz=10, dt=d, t_end=400.0, n_be=0).at(400.0)["T_axis_mid"]
         for d in (20.0, 10.0, 5.0)]
    order = np.log2(abs((T[0] - T[1]) / (T[1] - T[2])))
    assert 1.8 < order < 2.2


def test_grid_convergence_second_order():
    src = tr.Sources.constant(Q, 290.0)
    p = TEST13.with_LD(1.0)
    T = [tr.run(p, 3.9, 2.0, src, Nr=n, Nz=n, dt=50.0, t_end=500.0).at(500.0)["T_axis_mid"]
         for n in (10, 20, 40)]
    order = np.log2(abs((T[0] - T[1]) / (T[1] - T[2])))
    assert 1.7 < order < 2.3


def test_mixed_walls_rejected():
    with pytest.raises(ValueError):
        tr.run(TEST13, np.inf, 2.0, tr.Sources.constant(Q, 290.0), Nr=4, Nz=4, t_end=1.0)


julia = pytest.mark.skipif(not (ref.outputs_dir() / "charge_temperature_profiles.csv").exists(),
                           reason="Julia outputs not found")


@julia
def test_model_A_tracks_julia_wall_temperature():
    h = ref.source_history()
    r = tr.run(TEST13, np.inf, np.inf, tr.Sources.from_history(h), Nr=20, Nz=40, dt=2.0)
    assert r.T_wall_mid[-1] == pytest.approx(h.T_wall.iloc[-1], abs=1e-9)
    assert r.energy_rel_err < 1e-10


@julia
def test_julia_timing_parsed():
    jt = ref.julia_timing()
    assert jt["n_r"] == 601 and len(jt["timing_s"]) == 3 and all(v > 0 for v in jt["timing_s"])


@julia
def test_cost_table_runs():
    from analytical2d import study
    df = study.cost_table(repeats=1)
    assert (df["median_s"] > 0).all()
    series_t = df[df.method.str.contains("series")]["median_s"]
    assert series_t.max() < df[df.method.str.contains("Steady FD")]["median_s"].iloc[0]
