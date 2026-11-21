"""Phase-1 studies: verification tables, comparison with the Julia run and sensitivity.

Every function returns a pandas DataFrame (numbers for the report); figures are made in
``scripts/make_phase1_results.py`` / ``notebooks/results.ipynb`` from these frames.
"""
import numpy as np
import pandas as pd

from . import fd, reference, series
from .params import TEST13, Test13, eps_from_LD

INF = np.inf
N_TERMS = 150


def dT_scale(p: Test13, q: float) -> float:
    """Temperature scale q R^2/keff, K."""
    return q * p.R ** 2 / p.keff


# ---------------------------------------------------------------- verification
def verification_table(Nr=200, Nz=400) -> pd.DataFrame:
    """Series vs FD (max relative error on the FD grid) and energy balances."""
    cases = [("A", 1.0, INF, INF), ("A", 3.85, INF, INF),
             ("B", 0.5, 3.9, 8.0), ("B", 1.0, 3.9, 2.0), ("B", 3.85, 3.9, 1.0),
             ("B", TEST13.LD, TEST13.Bi_r, TEST13.Bi_L)]
    rows = []
    for model, LD, Bir, BiL in cases:
        eps = eps_from_LD(LD)
        sol = series.Solution(eps, Bir, BiL, 400 if model == "A" else N_TERMS)
        f = fd.solve(eps, Bir, BiL, Nr, Nz)
        th = sol.theta(f.xi, f.eta)
        jm = f.eta.size // 2
        eb_s, eb_f = sol.energy_balance(), f.energy_balance()
        rows.append(dict(
            model=model, LD=LD, Bi_r=Bir, Bi_L=BiL, N_terms=sol.N,
            theta_series_axis_mid=sol.theta(f.xi[0], f.eta[jm]),
            theta_fd_axis_mid=f.theta[jm, 0],
            rel_err_axis_mid=(sol.theta(f.xi[0], f.eta[jm]) - f.theta[jm, 0]) / f.theta[jm, 0],
            max_err_over_max=np.max(np.abs(th - f.theta)) / f.theta.max(),
            series_lateral=eb_s["lateral"], series_caps=eb_s["caps"],
            series_energy_rel_err=eb_s["rel_err"], fd_energy_rel_err=eb_f["rel_err"]))
    return pd.DataFrame(rows)


def convergence_table(p: Test13 = TEST13, Ns=(5, 10, 20, 50, 100, 150, 200)) -> pd.DataFrame:
    """Theta at the axis and at the wall (mid-height) vs number of terms."""
    rows = []
    for model, Bir, BiL in [("A", INF, INF), ("B", p.Bi_r, p.Bi_L)]:
        for N in Ns:
            sol = series.Solution(p.eps, Bir, BiL, N)
            rows.append(dict(model=model, N=N, theta_axis=sol.theta(0.0, 0.5),
                             theta_wall=sol.theta(1.0, 0.5), theta_xi098=sol.theta(0.98, 0.5)))
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- result 1
def julia_comparison(p: Test13 = TEST13):
    """Mid-plane radial profile of models A and B vs T(r, t*) of HydrogenAdsorption.jl.

    Returns (profiles DataFrame on the Julia radial grid, summary DataFrame, state).
    Model A: T_w = T(R, t*), q = q_ads + q_comp (and q_net = q - [rho c] dT_mean/dt).
    Model B: T_inf, Bi_r, Bi_L of Test 13, same q.
    """
    st = reference.reference_state(p)
    r, T_j = reference.profile_at(st.t_star)
    xi = r / p.R
    A = series.model_A(p.eps, 400)
    B = series.model_B(p.eps, p.Bi_r, p.Bi_L, N_TERMS)
    B1 = series.model_B(p.eps, p.Bi_r, 0.0, N_TERMS)      # adiabatic caps = 1D Robin
    thA, thB, thB1 = A.theta(xi, 0.5), B.theta(xi, 0.5), B1.theta(xi, 0.5)
    prof = pd.DataFrame(dict(
        r_m=r, xi=xi, T_julia=T_j,
        T_A=st.T_bed_wall + dT_scale(p, st.q_total) * thA,
        T_A_qnet=st.T_bed_wall + dT_scale(p, st.q_net) * thA,
        T_B=p.T_inf + dT_scale(p, st.q_total) * thB,
        T_B_qnet=p.T_inf + dT_scale(p, st.q_net) * thB,
        T_B_1D=p.T_inf + dT_scale(p, st.q_total) * thB1))
    mean = lambda T: np.trapezoid(2 * xi * T, xi)
    rows = []
    for col in ["T_julia", "T_A", "T_A_qnet", "T_B", "T_B_qnet", "T_B_1D"]:
        T = prof[col].to_numpy()
        rows.append(dict(case=col, T_axis=T[0], T_wall=T[-1], dT_axis_wall=T[0] - T[-1],
                         T_mean_midplane=mean(T), err_axis=T[0] - T_j[0],
                         rel_err_rise_axis=(T[0] - T_j[0]) / (T_j[0] - T_j[-1]),
                         max_abs_err=np.max(np.abs(T - T_j))))
    return prof, pd.DataFrame(rows), st


# ---------------------------------------------------------------- result 2
def LD_sensitivity(p: Test13 = TEST13, q: float | None = None,
                   LDs=(0.25, 0.5, 1, 2, 3, 3.85, 5, 10)) -> pd.DataFrame:
    """Peak and volume-mean rise vs L/D at fixed R (model A, and model B with Bi_L = U L/keff).

    Ratios are to the infinite cylinder: 0.25 and 0.125 (model A); for model B, to the
    1D Robin solution (adiabatic caps) 1/4 + 1/(2 Bi_r) and 1/8 + 1/(2 Bi_r).
    """
    q = q if q is not None else reference.reference_state(p).q_total
    rows = []
    for LD in LDs:
        pp = p.with_LD(LD)
        A = series.model_A(pp.eps, 200)
        B = series.model_B(pp.eps, pp.Bi_r, pp.Bi_L, N_TERMS)
        th1max, th1mean = 0.25 + 0.5 / pp.Bi_r, 0.125 + 0.5 / pp.Bi_r
        rows.append(dict(
            LD=LD, eps=pp.eps, Bi_L=pp.Bi_L,
            A_theta_max=A.theta_max(), A_ratio_max=A.theta_max() / 0.25,
            A_theta_mean=A.theta_volume_mean(), A_ratio_mean=A.theta_volume_mean() / 0.125,
            A_dTmax_K=dT_scale(pp, q) * A.theta_max(),
            B_theta_max=B.theta_max(), B_ratio_max=B.theta_max() / th1max,
            B_theta_mean=B.theta_volume_mean(), B_ratio_mean=B.theta_volume_mean() / th1mean,
            B_Tmax_K=pp.T_inf + dT_scale(pp, q) * B.theta_max(),
            B_Tmean_K=pp.T_inf + dT_scale(pp, q) * B.theta_volume_mean()))
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- result 3
def biot_sensitivity(p: Test13 = TEST13, q: float | None = None, LDs=(1.0, 3.85),
                     Bi_r=(0.5, 1, 2, 3.9, 10, 30, 100, INF),
                     Bi_L=(0.0, 1.0, 3.0, 10.0, 30.0, INF)) -> pd.DataFrame:
    """T_max = T_inf + q R^2/keff Theta(0, 1/2) (model B) on a grid of Bi_r, Bi_L."""
    q = q if q is not None else reference.reference_state(p).q_total
    rows = []
    for LD in LDs:
        pp = p.with_LD(LD)
        for br in Bi_r:
            for bl in Bi_L:
                sol = series.model_B(pp.eps, br, bl, N_TERMS)
                rows.append(dict(LD=LD, Bi_r=br, Bi_L=bl, theta_max=sol.theta_max(),
                                 theta_mean=sol.theta_volume_mean(),
                                 Tmax_K=pp.T_inf + dT_scale(pp, q) * sol.theta_max(),
                                 Tmean_K=pp.T_inf + dT_scale(pp, q) * sol.theta_volume_mean()))
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- result 5
def field_map(p: Test13, LD: float, q: float, nr=81, nz=241):
    """Model B field T(r, z) for the Test 13 walls at a given L/D (fixed R).

    Returns (r, z, T[nz, nr]).
    """
    pp = p.with_LD(LD)
    sol = series.model_B(pp.eps, pp.Bi_r, pp.Bi_L, N_TERMS)
    r = np.linspace(0, pp.R, nr)
    z = np.linspace(0, pp.L, nz)
    return r, z, series.temperature(sol, r, z, pp.R, pp.L, q, pp.keff, pp.T_inf)


# ---------------------------------------------------------------- phase 1b, task 1
def h3_accumulation_table(p: Test13 = TEST13, N: int = 400) -> pd.DataFrame:
    """Mid-plane T(0), T(R) of models A and B for H3 (inlet enthalpy) on/off x accumulation on/off.

    Accumulation on: q -> q - [rho c]eff dT_mean/dt at t*. H3 on: Pi = (mdot/V) cpg R^2/keff
    with T_H2 relative to the model's reference temperature (T_w for A, T_inf for B).
    Also reports the 1D closed form of model A (infinite cylinder) and the Julia values.
    """
    st = reference.reference_state(p)
    dT_j = st.T_centre - st.T_bed_wall
    rows = []
    for model, Tref, Bir, BiL in [("A", st.T_bed_wall, INF, INF), ("B", p.T_inf, p.Bi_r, p.Bi_L)]:
        for acc in (False, True):
            q = st.q_net if acc else st.q_total
            for h3 in (False, True):
                Pi = p.Pi if h3 else 0.0
                thH2 = p.theta_H2(q, Tref) if h3 else 0.0
                sol = series.Solution(p.eps, Bir, BiL, N, Pi=Pi, theta_H2=thH2)
                th0, th1 = sol.theta(np.array([0.0, 1.0]), 0.5)
                sc = dT_scale(p, q)
                th1D = series.theta_infinite_cylinder(np.array([0.0, 1.0]), Bir, Pi, thH2)
                rows.append(dict(
                    model=model, H3=h3, accumulation=acc, q_W_m3=q, Pi=Pi, theta_H2=thH2,
                    T_axis=Tref + sc * th0, T_wall=Tref + sc * th1,
                    dT_axis_wall=sc * (th0 - th1), dT_axis_wall_1D=sc * (th1D[0] - th1D[1]),
                    err_vs_julia_K=sc * (th0 - th1) - dT_j,
                    rel_err_vs_julia=(sc * (th0 - th1) - dT_j) / dT_j))
    df = pd.DataFrame(rows)
    df.attrs["julia"] = dict(T_axis=st.T_centre, T_wall=st.T_bed_wall, dT=dT_j)
    return df


def h3_closed_form(p: Test13 = TEST13, accumulation: bool = False, T_ref: float | None = None):
    """Model A, infinite cylinder, H3 on: theta(0) = q_eff/(keff m^2) (1 - 1/I0(mR)), K."""
    from scipy.special import i0
    st = reference.reference_state(p)
    T_w = st.T_bed_wall if T_ref is None else T_ref
    q = st.q_net if accumulation else st.q_total
    m2 = p.mdot / p.V * p.cpg / p.keff
    q_eff = q + p.mdot / p.V * p.cpg * (p.T_H2 - T_w)
    return q_eff / (p.keff * m2) * (1 - 1 / i0(np.sqrt(m2) * p.R))


def h3_fd_check(p: Test13 = TEST13, cases=None, Nr=200, Nz=400) -> pd.DataFrame:
    """Series vs FD with the inlet term (Pi, Theta_H2 of Test 13) for models A and B."""
    st = reference.reference_state(p)
    cases = cases or [("A", 1.0, INF, INF), ("A", p.LD, INF, INF),
                      ("B", 1.0, p.Bi_r, 2.0), ("B", p.LD, p.Bi_r, p.Bi_L)]
    rows = []
    for model, LD, Bir, BiL in cases:
        Tref = st.T_bed_wall if model == "A" else p.T_inf
        thH2 = p.theta_H2(st.q_total, Tref)
        eps = eps_from_LD(LD)
        sol = series.Solution(eps, Bir, BiL, 400, Pi=p.Pi, theta_H2=thH2)
        f = fd.solve(eps, Bir, BiL, Nr, Nz, Pi=p.Pi, theta_H2=thH2)
        th = sol.theta(f.xi, f.eta)
        jm = f.eta.size // 2
        rows.append(dict(model=model, LD=LD, Bi_r=Bir, Bi_L=BiL, Pi=p.Pi, theta_H2=thH2,
                         theta_series_axis_mid=th[jm, 0], theta_fd_axis_mid=f.theta[jm, 0],
                         rel_err_axis_mid=(th[jm, 0] - f.theta[jm, 0]) / f.theta[jm, 0],
                         max_err_over_max=np.max(np.abs(th - f.theta)) / f.theta.max(),
                         series_energy_rel_err=sol.energy_balance()["rel_err"],
                         fd_energy_rel_err=f.energy_balance()["rel_err"]))
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- phase 1b, task 2
def _julia_sources(p: Test13):
    from . import transient
    h = reference.source_history(p)
    return h, transient.Sources.from_history(h)


def transient_vs_julia(p: Test13 = TEST13, Nr=100, dt=1.0, every=10.0):
    """Check 1: Robin lateral wall (Bi_r), adiabatic ends (Bi_L = 0) -> 1D transient vs Julia.

    Same uniform sources as Julia (1-s dense output), constant [rho c]eff, T0 = 281 K,
    pseudo-steady wall coefficient U (no steel inertia). H3 off and on.
    Returns (time series DataFrame every ``every`` s, summary DataFrame).
    """
    from . import transient
    h, src = _julia_sources(p)
    runs = {h3: transient.run(p, p.Bi_r, 0.0, src, Nr=Nr, Nz=2, dt=dt, inlet=h3)
            for h3 in (False, True)}
    t = np.arange(0.0, p.t_ch + 0.5, every)
    ts = pd.DataFrame(dict(t=t, T0_julia=np.interp(t, h.t, h.T_centre),
                           TR_julia=np.interp(t, h.t, h.T_wall),
                           Tmean_julia=np.interp(t, h.t, h.T_mean),
                           T_steel_julia=np.interp(t, h.t, h.T_steel),
                           q_W_m3=src.q(t)))
    rows = []
    for h3, r in runs.items():
        tag = "_H3" if h3 else ""
        ts[f"T0_tr{tag}"] = np.interp(t, r.t, r.T_axis_mid)
        ts[f"TR_tr{tag}"] = np.interp(t, r.t, r.T_wall_mid)
        ts[f"Tmean_tr{tag}"] = np.interp(t, r.t, r.T_mean)
        T0j, TRj = np.interp(r.t, h.t, h.T_centre), np.interp(r.t, h.t, h.T_wall)
        e = r.at(p.t_ch)
        rows.append(dict(case="transient 1D, H3 " + ("on" if h3 else "off"),
                         T0_tstar=e["T_axis_mid"], TR_tstar=e["T_wall_mid"],
                         dT_tstar=e["T_axis_mid"] - e["T_wall_mid"], Tmean_tstar=e["T_mean"],
                         err_T0_tstar=e["T_axis_mid"] - h.T_centre.iloc[-1],
                         err_TR_tstar=e["T_wall_mid"] - h.T_wall.iloc[-1],
                         max_abs_err_T0=np.max(np.abs(r.T_axis_mid - T0j)),
                         max_abs_err_TR=np.max(np.abs(r.T_wall_mid - TRj)),
                         energy_rel_err=r.energy_rel_err))
    rows.append(dict(case="HydrogenAdsorption.jl", T0_tstar=h.T_centre.iloc[-1],
                     TR_tstar=h.T_wall.iloc[-1],
                     dT_tstar=h.T_centre.iloc[-1] - h.T_wall.iloc[-1],
                     Tmean_tstar=h.T_mean.iloc[-1]))
    return ts, pd.DataFrame(rows)


def h1_validation(p: Test13 = TEST13, LDs=(0.5, 1.0, 3.85), Nr=50, Nz=100, dt=1.0):
    """Check 2: transient 2D vs pseudo-steady series at t*, for several L/D (fixed R).

    Model A: walls at T_w(t) = Julia T(R,t). Model B: Robin walls, same U on lateral wall
    and end caps (Bi_L = U L/keff, = 30 at the Test 13 L/D). Pseudo-steady: series with the
    sources at t* (q), and with q - [rho c]eff dT_mean/dt taken from the transient run.
    Error of H1: (dT_ps - dT_tr)/dT_tr, dT = T(0,L/2) - T(R,L/2) at t*.
    Returns (table, {(model, LD): TransientResult}).
    """
    from . import transient
    h, src = _julia_sources(p)
    ts = p.t_ch
    q = float(src.q(ts))
    rows, runs = [], {}
    for LD in LDs:
        pp = p.with_LD(LD)
        for model in ("A", "B"):
            Bir, BiL = (INF, INF) if model == "A" else (pp.Bi_r, pp.Bi_L)
            r = transient.run(pp, Bir, BiL, src, Nr=Nr, Nz=Nz, dt=dt)
            runs[(model, LD)] = r
            e = r.at(ts)
            dTm = np.gradient(r.T_mean, r.t)[-1]
            q_net = q - pp.rhoc_eff * dTm
            sol = series.Solution(pp.eps, Bir, BiL, 400 if model == "A" else N_TERMS)
            th0, th1 = sol.theta(np.array([0.0, 1.0]), 0.5)
            Tref = float(src.Tw(ts)) if model == "A" else pp.T_inf
            dT_tr = e["T_axis_mid"] - e["T_wall_mid"]
            sc, scn = dT_scale(pp, q), dT_scale(pp, q_net)
            rows.append(dict(
                model=model, LD=LD, Bi_r=Bir, Bi_L=BiL,
                T0_tr=e["T_axis_mid"], TR_tr=e["T_wall_mid"], dT_tr=dT_tr, Tmean_tr=e["T_mean"],
                dTmean_dt_tr=dTm, q=q, q_net=q_net,
                T0_ps=Tref + sc * th0, TR_ps=Tref + sc * th1, dT_ps=sc * (th0 - th1),
                T0_ps_net=Tref + scn * th0, dT_ps_net=scn * (th0 - th1),
                err_T0_ps_K=Tref + sc * th0 - e["T_axis_mid"],
                rel_err_dT_ps=(sc * (th0 - th1) - dT_tr) / dT_tr,
                err_T0_ps_net_K=Tref + scn * th0 - e["T_axis_mid"],
                rel_err_dT_ps_net=(scn * (th0 - th1) - dT_tr) / dT_tr,
                energy_rel_err=r.energy_rel_err))
    return pd.DataFrame(rows), runs


def transient_convergence(p: Test13 = TEST13, LD=1.0, grids=((25, 50), (50, 100), (100, 200)),
                          dts=(4.0, 2.0, 1.0), base_grid=(50, 100), base_dt=1.0):
    """Grid and time-step convergence of T(0,L/2,t*) and dT at t* (model B, Test 13 walls)."""
    from . import transient
    _, src = _julia_sources(p)
    pp = p.with_LD(LD)
    rows = []
    for kind, cases in (("grid", [(g, base_dt) for g in grids]),
                        ("dt", [(base_grid, d) for d in dts])):
        for (Nr, Nz), d in cases:
            r = transient.run(pp, pp.Bi_r, pp.Bi_L, src, Nr=Nr, Nz=Nz, dt=d)
            e = r.at(p.t_ch)
            rows.append(dict(study=kind, LD=LD, Nr=Nr, Nz=Nz, dt=d, T0_tstar=e["T_axis_mid"],
                             dT_tstar=e["T_axis_mid"] - e["T_wall_mid"], Tmean=e["T_mean"],
                             energy_rel_err=r.energy_rel_err))
    df = pd.DataFrame(rows)
    for kind in ("grid", "dt"):
        m = df["study"] == kind
        T = df.loc[m, "T0_tstar"].to_numpy()
        df.loc[m, "diff_to_finest_K"] = T - T[-1]
        if T.size >= 3 and T[-2] != T[-1]:      # from the three finest levels
            df.loc[m, "observed_order"] = np.log2(abs((T[-3] - T[-2]) / (T[-2] - T[-1])))
    return df


# ---------------------------------------------------------------- phase 1b, task 3
def _median_time(fn, repeats):
    import time
    ts = []
    for _ in range(repeats):
        t0 = time.perf_counter()
        fn()
        ts.append(time.perf_counter() - t0)
    return float(np.median(ts)), float(np.min(ts))


def cost_table(p: Test13 = TEST13, repeats=7) -> pd.DataFrame:
    """Wall-clock time (median of repeats, time.perf_counter) of each solver, Test 13 geometry.

    Series: eigenvalues + coefficients + T(0, L/2) and the full field on 81 x 241 points.
    FD: assembly + sparse direct solve. Transient: 0-1042 s, dt = 1 s, CN, LU once.
    Julia: times written by the Julia run in extra/t13_base/meta.txt (601 radial nodes):
    @elapsed of the IDA solve of each stage (charge, dormant, discharge; cycle_runner.jl).
    The first stage of a fresh Julia session may include JIT compilation.
    """
    from . import transient
    xi, eta = np.linspace(0, 1, 81), np.linspace(0, 1, 241)
    _, src = _julia_sources(p)
    cases = [
        ("Model A series, point T(0,L/2)", "N = 400",
         lambda: series.model_A(p.eps, 400).theta(0.0, 0.5)),
        ("Model A series, field 81x241", "N = 400",
         lambda: series.model_A(p.eps, 400).theta(xi, eta)),
        ("Model B series, point T(0,L/2)", f"N = {N_TERMS}",
         lambda: series.model_B(p.eps, p.Bi_r, p.Bi_L, N_TERMS).theta(0.0, 0.5)),
        ("Model B series, field 81x241", f"N = {N_TERMS}",
         lambda: series.model_B(p.eps, p.Bi_r, p.Bi_L, N_TERMS).theta(xi, eta)),
        ("Steady FD (model B)", "200 x 400 cells",
         lambda: fd.solve(p.eps, p.Bi_r, p.Bi_L, 200, 400)),
        ("Transient FD 2D (model B), 0-1042 s", "50 x 100 cells, dt = 1 s",
         lambda: transient.run(p, p.Bi_r, p.Bi_L, src, Nr=50, Nz=100, dt=1.0)),
        ("Transient FD 1D (Robin), 0-1042 s", "100 cells, dt = 1 s",
         lambda: transient.run(p, p.Bi_r, 0.0, src, Nr=100, Nz=2, dt=1.0)),
    ]
    rows = []
    for name, res, fn in cases:
        fn()                                                 # warm-up (imports, caches)
        rep = repeats if "Transient" not in name and "FD" not in name else max(3, repeats // 2)
        med, mn = _median_time(fn, rep)
        rows.append(dict(method=name, resolution=res, repeats=rep, median_s=med, min_s=mn))
    jt = reference.julia_timing()
    if "timing_s" in jt:
        rows.append(dict(method="HydrogenAdsorption.jl, charge 0-1042 s (IDA, meta.txt)",
                         resolution=f"{jt.get('n_r', '?')} radial nodes", repeats=1,
                         median_s=jt["timing_s"][0], min_s=np.nan))
        rows.append(dict(method="HydrogenAdsorption.jl, full cycle charge+dormant+discharge",
                         resolution=f"{jt.get('n_r', '?')} radial nodes", repeats=1,
                         median_s=sum(jt["timing_s"]), min_s=np.nan))
    rows.append(dict(method="Conradie et al. (literature), per cycle", resolution="601 nodes",
                     repeats=np.nan, median_s=48.0, min_s=np.nan))
    df = pd.DataFrame(rows)
    df["speed_ratio_vs_julia_charge"] = df["median_s"] / (jt.get("timing_s", [np.nan])[0])
    return df


# ---------------------------------------------------------------- phase 1b, task 4
def _dT_1D_robin(q, R, U, keff):
    """Peak rise over the bath of an infinite cylinder with Robin wall: qR^2/(4k) + qR/(2U)."""
    return q * R ** 2 / (4 * keff) + q * R / (2 * U)


def _R_for_limit(q, U, keff, dT):
    """Radius at which the infinite-cylinder peak rise equals dT (positive root)."""
    a, b = q / (4 * keff), q / (2 * U)
    return (-b + np.sqrt(b * b + 4 * a * dT)) / (2 * a)


def truck_design(p: Test13 = TEST13, q13: float | None = None, Vs=(0.1, 0.5),
                 LDs=None, Us=(35.8, 200.0, 500.0), t_chs=(1042.0, 900.0),
                 limits=(20.0, 40.0), N=N_TERMS):
    """INDICATIVE truck-scale example: model B, same bed and isotherm, fixed bed volume V.

    q = q_Test13 (1042 s / t_ch) (uniform, per unit volume); R = (V/(2 pi L/D))^(1/3);
    the same U on lateral wall and end caps: Bi_r = U R/keff, Bi_L = U L/keff (= Bi_r L/R).
    dT_max = T(0, L/2) - T_inf. Returns (curves DataFrame, limits DataFrame).
    Limits: smallest L/D in the scanned range above which dT_max stays below the limit,
    and the radius that gives the limit for an infinite cylinder (1D Robin, upper bound),
    with the L/D a single vessel would need and the number of tubes of that radius at L/D = 6.
    Validity of the pseudo-steady assumption (H1): Fo = alpha t_ch/R^2 (Test 13: 0.76) and
    the adiabatic bound q t_ch/[rho c]eff that no transient rise can exceed.
    """
    q13 = q13 if q13 is not None else reference.reference_state(p).q_total
    LDs = np.round(np.arange(0.5, 6.0001, 0.25), 4) if LDs is None else np.asarray(LDs)
    rows = []
    for V in Vs:
        for U in Us:
            for tch in t_chs:
                q = q13 * p.t_ch / tch
                for LD in LDs:
                    R = (V / (2 * np.pi * LD)) ** (1 / 3)
                    L = 2 * LD * R
                    Bir, BiL = U * R / p.keff, U * L / p.keff
                    th = series.model_B(R / L, Bir, BiL, N).theta_max()
                    rows.append(dict(V_m3=V, U=U, t_ch=tch, q_W_m3=q, LD=LD, R_m=R, L_m=L,
                                     Bi_r=Bir, Bi_L=BiL, dTmax_K=q * R ** 2 / p.keff * th,
                                     dTmax_1D_K=_dT_1D_robin(q, R, U, p.keff),
                                     Fo=p.keff / p.rhoc_eff * tch / R ** 2,
                                     dT_adiabatic_K=q * tch / p.rhoc_eff))
    cur = pd.DataFrame(rows)
    lim = []
    for (V, U, tch), d in cur.groupby(["V_m3", "U", "t_ch"]):
        d = d.sort_values("LD")
        q = d.q_W_m3.iloc[0]
        for dT in limits:
            ok = (d.dTmax_K <= dT).to_numpy()
            LDv, y = d.LD.to_numpy(), d.dTmax_K.to_numpy()
            if ok.all():
                LD_min = LDv[0]
            elif not ok[-1]:
                LD_min = np.nan
            else:
                k = np.where(~ok)[0][-1]              # last failing point; interpolate in log
                f = (np.log(y[k]) - np.log(dT)) / (np.log(y[k]) - np.log(y[k + 1]))
                LD_min = LDv[k] + f * (LDv[k + 1] - LDv[k])
            R1 = _R_for_limit(q, U, p.keff, dT)
            lim.append(dict(V_m3=V, U=U, t_ch=tch, q_W_m3=q, dT_limit_K=dT,
                            LD_min_in_range=LD_min,
                            R_at_LD_min_m=(V / (2 * np.pi * LD_min)) ** (1 / 3)
                            if np.isfinite(LD_min) else np.nan,
                            dTmax_at_LD6_K=y[-1], R_max_1D_m=R1,
                            LD_needed_1D=V / (2 * np.pi * R1 ** 3),
                            n_tubes_at_LD6=V / (12 * np.pi * R1 ** 3),
                            Fo_at_R_max=p.keff / p.rhoc_eff * tch / R1 ** 2,
                            dT_adiabatic_K=q * tch / p.rhoc_eff))
    return cur, pd.DataFrame(lim)
