"""Test 13 parameters (Conradie et al.; Richard et al.) and derived numbers."""
from dataclasses import dataclass, replace
import math

R_GAS = 8.314  # J/(mol K), same value as HydrogenAdsorption.jl


@dataclass(frozen=True)
class Test13:
    # geometry
    R: float = 0.0469          # bed radius, m
    L: float = 0.361           # equivalent cylindrical length, m
    V: float = 2.4946e-3       # bed volume, m3
    # bed
    eps_b: float = 0.49
    rho_s: float = 517.6       # kg/m3
    cps: float = 825.0         # J/(kg K)
    ks: float = 0.646          # W/(m K)
    kg: float = 0.206          # W/(m K)
    rhoc_eff: float = 2.69e5   # J/(m3 K), charge average
    # gas
    cpg: float = 14700.0
    cvg: float = 10134.0
    M_H2: float = 2.0159e-3    # kg/mol
    # modified Dubinin-Astakhov isotherm
    n0: float = 71.6           # mol/kg
    p0: float = 1470e6         # Pa
    alpha: float = 3080.0      # J/mol
    beta: float = 18.9         # J/(mol K)
    b: float = 2.0
    # operation
    mdot: float = 2.023e-5     # kg/s
    t_ch: float = 1042.0       # s
    P_ch: float = 9.27e6       # Pa, pressure at end of charge
    T_inf: float = 282.5       # K, bath
    T_H2: float = 297.6        # K, inlet gas
    # wall
    h: float = 36.0            # W/(m2 K)
    e_w: float = 3.9e-3        # m
    k_w: float = 13.0          # W/(m K)
    U_z: float | None = None   # end-cap coefficient; None -> same as lateral U

    # ---- derived numbers ----
    @property
    def keff(self) -> float:
        """Effective conductivity (1-eps_b) ks + eps_b kg (0.430 W/(m K))."""
        return (1 - self.eps_b) * self.ks + self.eps_b * self.kg

    @property
    def U(self) -> float:
        """Pseudo-steady wall coefficient [(e/2)/k_w + 1/h]^-1 (35.8 W/(m2 K))."""
        return 1.0 / (0.5 * self.e_w / self.k_w + 1.0 / self.h)

    @property
    def Uz(self) -> float:
        return self.U if self.U_z is None else self.U_z

    @property
    def Bi_r(self) -> float:
        return self.U * self.R / self.keff

    @property
    def Bi_L(self) -> float:
        return self.Uz * self.L / self.keff

    @property
    def eps(self) -> float:
        """Aspect parameter R/L."""
        return self.R / self.L

    @property
    def LD(self) -> float:
        return self.L / (2 * self.R)

    @property
    def Pi(self) -> float:
        """Inlet-enthalpy number (mdot/V) cpg R^2/keff (0.61 for Test 13), option H3."""
        return self.mdot / self.V * self.cpg * self.R ** 2 / self.keff

    def theta_H2(self, q_ref: float, T_ref: float) -> float:
        """Dimensionless inlet temperature keff (T_H2 - T_ref)/(q_ref R^2)."""
        return self.keff * (self.T_H2 - T_ref) / (q_ref * self.R ** 2)

    @property
    def m_s(self) -> float:
        """Adsorbent mass rho_s (1-eps_b) V."""
        return self.rho_s * (1 - self.eps_b) * self.V

    def with_LD(self, LD: float, keep: str = "R") -> "Test13":
        """Copy with a new L/D, keeping R (default) or the volume V."""
        if keep == "R":
            return replace(self, L=2 * LD * self.R)
        R = (self.V / (2 * math.pi * LD)) ** (1 / 3)
        return replace(self, R=R, L=2 * LD * R)


TEST13 = Test13()


def eps_from_LD(LD: float) -> float:
    """eps = R/L = 1/(2 L/D)."""
    return 1.0 / (2.0 * LD)
