# dnadt.py (third-party code, unmodified)

`dnadt.py` is copied byte for byte from the package "dn_a/dt package for project P24
(IIQ3843, 2026)" that Prof. F. Huerta (PUC Chile) sent for this project. Its README states that
it was prepared for G. Forgione in December 2026 and that the code may be used, modified and
extended. The file is not modified here
(SHA-256 `e23317e33525eaa5d6c714f3906231b2863d48e8a6f4c82798e92e135a5d47f2`).

What it is, in the words of its README and docstring: an analytical adsorption rate dn_a/dt
for H2 charging of an activated-carbon tank, from the 0-D lumped model of Xiao et al. and the
Dubinin-Astakhov isotherm.

**Acknowledgement.** The equations of `dnadt.py` come from the IPre work of M. I. Pérez and
M. Torres, as provided by F. Huerta.

How this repository uses it: `analytical2d/ndot.py` (provider `source="prof"`, the default)
loads this file and calls `Params`, `dH_DA`, `dnadt_exact`, `solve_ode` and `q_source` without
changing them. The rest of the package (tutorial notebook, digitised Xiao data, original IPre
notebooks and notes) is not included in this repository.
