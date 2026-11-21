"""Inputs extracted from the HydrogenAdsorption.jl run (skipped if the CSVs are absent)."""
import numpy as np
import pytest
from analytical2d import reference as ref
from analytical2d.params import TEST13

pytestmark = pytest.mark.skipif(not (ref.outputs_dir() / "charge_temperature_profiles.csv").exists(),
                                reason="Julia outputs not found")


@pytest.fixture(scope="module")
def st():
    return ref.reference_state()


def test_peak_at_end_of_charge(st):
    assert st.t_star == pytest.approx(TEST13.t_ch)
    assert st.P == pytest.approx(TEST13.P_ch, rel=2e-3)


def test_profiles_geometry():
    r, t, T = ref.read_profiles("temperature")
    assert r[0] == 0.0 and r[-1] == pytest.approx(TEST13.R)
    assert T.shape == (r.size, t.size)


def test_centre_wall_difference_is_17K(st):
    # the "17 K centre-wall" of the CR2 slides is T(0) - T(R) (bed side); vs steel: +0.05 K
    assert st.T_centre - st.T_bed_wall == pytest.approx(16.6, abs=0.05)
    assert abs(st.T_bed_wall - st.T_steel) < 0.1


def test_adsorption_source_two_ways(st):
    # from d(n_a bar)/dt (1-s dense output) and from dm_ads/dt (mass file): same physics
    assert st.q_ads == pytest.approx(st.q_ads_mass, rel=1e-3)


def test_compression_source(st):
    # actual dP/dt at t* is above the linear-ramp estimate (4.35 kW/m3)
    assert 4.3e3 < st.q_comp < 5.2e3
    assert st.q_comp == pytest.approx(TEST13.eps_b * st.dPdt)


def test_profile_mean_matches_summary(st):
    r, T = ref.profile_at(st.t_star)
    mean = np.trapezoid(2 * r * T, r) / TEST13.R ** 2
    assert mean == pytest.approx(st.T_mean, abs=0.01)


@pytest.mark.skipif(not ref.JULIA_SOURCE.exists(), reason="original Julia folder not present")
@pytest.mark.parametrize("name", ref.BUNDLED_FILES)
def test_bundled_copy_identical_to_julia_outputs(name):
    assert (ref.DEFAULT_OUTPUTS / name).read_bytes() == (ref.JULIA_SOURCE / name).read_bytes()


@pytest.mark.skipif(not ref.JULIA_SOURCE.exists(), reason="original Julia folder not present")
@pytest.mark.parametrize("name", ref.JULIA_SCRIPTS)
def test_julia_scripts_copied_verbatim(name):
    copy = ref._HERE.parent / "scripts" / "julia" / name
    assert copy.read_bytes() == (ref.JULIA_SOURCE.parent / name).read_bytes()
