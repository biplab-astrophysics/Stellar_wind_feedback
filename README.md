# Stellar Wind Feedback in PLUTO

A sink-particle stellar-wind feedback scheme for [PLUTO 4.4-patch3](http://plutocode.ph.unito.it/),
built on Ankush Mandal's sink-particle fork. A massive star-cluster sink (10⁴ M☉) injects
time-dependent wind mass, energy, and momentum into a 3D hydrodynamic grid, driving a
wind-blown bubble. Wind rates are taken from STARBURST99 population synthesis.

**Status:** validation stage. The injection operator is conservative to machine precision
in a uniform medium and reproduces the Weaver (1977) self-similar bubble. Cooling,
a cavity temperature ceiling, and the fractal-cloud production runs are in progress.

**Author:** Biplab Chandra (IUCAA) · Advisor: Dipanjan Mukherjee

---

## Physics

The scheme deposits wind mass, energy, and momentum onto a 3×3×3 (27-cell) stencil
centred on the sink each timestep.

**Wind source.** Cumulative SB99 output (Kroupa IMF, Geneva high-mass-loss tracks, Z = Z☉)
is fit with tanh³ functions and differentiated analytically to give injection rates
Ṁ_w, Ė_w, and ṗ_w as functions of cluster age. The kinetic fraction f_kin(t) = ṗ²/(2ṀĖ)
is read from a tabulated file (`f_kin_fraction.dat`); it is a Cauchy–Schwarz coherence
fraction of the wind population, not a wind speed.

**Deposition scheme (raw + energy governor).** Momentum is deposited using Hopkins et al.
(2018) solid-angle vector weights, which satisfy Σ w̄_b = 0 (momentum conservation) and
Σ |w̄_b| = 1. A scalar correction factor ψ is solved from the discrete lab-frame energy
conservation constraint (Hopkins Appendix E, Eq. E2):

    A ψ² + B ψ = 1
    A = Σ_b w'_b μ_b
    B = √(2 m_ej / ℰ) · Σ_b w'_b (v_ba · p̂_b)
    ψ = MIN[1, 2 / (B + √(B² + 4A))]

with the frame-invariant energy budget

    ℰ = f_kin (1 − f_host) Ė Δt + ½ m_ej Σ_b w'_b |v_ba|²

Unlike the boosted supernova closure, **no boost factor √(1 + m_b/Δm_b) and no terminal
momentum cap p_t are applied.** These are sub-grid closures for unresolved blastwave
phases; here the wind reverse shock (R₁ ≈ 15–38 dx) is resolved, so PdV work is done on
the grid. The governor sleeps (ψ = 1) in static or mild conditions and throttles only when
the outflow cross-term would overdraw the energy budget.

**Host cell carve-out (f_host).** With a centred sink the solid-angle kernel gives the host
cell zero weight, so it would receive nothing and rarefy without limit (asymptotic dt
collapse). To prevent this, the host receives a fraction f_host = 1/ns³ (= 3.7% for ns = 3)
of the mass and energy as pure internal energy with zero wind momentum; the 26 neighbours
share the remaining (1 − f_host).

**Validation target:** the Weaver (1977) self-similar wind-blown bubble,
R₂ ∝ t^0.6, P_b ∝ t^−0.8.

---

## Simulation setup

| Parameter        | Value                                    |
|------------------|------------------------------------------|
| Code             | PLUTO 4.4-patch3 (Mandal sink fork)      |
| Geometry         | 3D Cartesian, MPI                        |
| Resolution       | 256³, dx ≈ 0.39 pc                        |
| Box              | 100 pc (UNIT_LENGTH = 100 pc)            |
| Solver           | HLL + RK2, γ = 5/3                        |
| Sink mass        | 10⁴ M☉                                    |
| Population synth. | STARBURST99, Kroupa IMF, Geneva tracks   |

> ⚠️ Verify these against your own `pluto.ini` / `definitions.h` before relying on them —
> some may have changed since this README was written.

---

## Repository contents

Source files (the sink-feedback additions on top of the PLUTO fork):

| File                    | Role                                                           |
|-------------------------|----------------------------------------------------------------|
| `sink_deposit.c/.h`     | Main deposition driver: gather sink → build rates → weights → ψ → deposit onto stencil → conservation diagnostics |
| `sink_vector_weight.c`  | `SinkWeight`: solid-angle scalar + vector weights on the stencil |
| `psi_deposit.c`         | `Psi`: solves the energy-conserving governor ψ                  |
| `init.c`                | `Init` / `InitDomain`: initial conditions (uniform or fractal cloud) |
| `particles_init.c`      | Seeds the cluster sink particle                                |
| `particles_sink_*.c`    | Sink update / tools / subcycle (from the base fork; `sink_depo` is called from the update) |
| `radiat.c`              | Cooling function (used when cooling is enabled)                |
| `definitions.h`         | Compile-time PLUTO configuration                               |
| `pluto.ini`             | Runtime configuration                                          |
| `f_kin_fraction.dat`    | Tabulated SB99 kinetic fraction f_kin(t)                       |
| `local_make`            | Registers the added `.c` files (`OBJ += ...`)                  |

---

## Building and running

This directory is a PLUTO problem directory. From within it:

```bash
# configure via the PLUTO python setup, or edit definitions.h directly
python $PLUTO_DIR/setup.py

# build (local_make registers sink_vector_weight.o, psi_deposit.o, etc.)
make

# run
mpirun -np <N> ./pluto
```

Requirements: a working PLUTO 4.4-patch3 tree (`$PLUTO_DIR`), an MPI implementation,
and `f_kin_fraction.dat` present in the run directory. Output `.dbl` files and diagnostics
are written to the run directory (or a scratch directory on HPC — make sure
`f_kin_fraction.dat` is staged there too).

---

## Diagnostics

The scheme writes a number of ASCII diagnostics per step (not tracked in git). Key ones:

- `conservation_diag.txt` — domain-wide mass / momentum / energy before and after injection
  vs. injected totals. The core test of the injection operator (residuals ~1e-17).
- `injection_rates.txt` — Ṁ, Ė, ṗ and per-step increments vs. cluster age.
- `psi_evolution.txt` — ψ, B, ℰ, |Δp_ej| per step (ψ ≡ 1 ⇒ governor asleep).
- `sink_gas_budget.txt` — sink mass lost vs. gas mass gained.
- `host_rank*.txt` — host-cell ρ, P, and injected quantities (watch for cavity drain).
- `dtlimit_rank*.txt` — the cell setting the global timestep each step.

Cell indices in the `dtlimit_*` and per-rank logs are **local** subdomain indices; convert
with `global = local − IBEG + grid->beg[dir]` before comparing to the sink.

---

## Known limitations / in progress

- **Cavity temperature ceiling.** In fractal runs, far-field cells can rarefy to the density
  floor and set a pathologically small dt. A temperature ceiling (T ≲ 10⁹ K, above any
  physical wind temperature) is being added to bound this.
- **Dual-energy.** At high Mach the pressure from E − ½ρv² loses precision; `ENTROPY_SWITCH
  SELECTIVE` is required once cooling is enabled.
- **Cooling** and the **momentum-driven transition** are under active testing.
- The tanh³ rate fits give ∝ t² onset while SB99 wind power is ~flat from t = 0, so the
  first ~0.5–1 Myr is slightly under-injected.
- The inner ~6 dx of the bubble is a grid-pinned free-wind region; profile interpretation
  is restricted to ξ = r/R₂ ≳ 0.2.

---

## Key references

- Weaver et al. (1977) — wind-blown bubble self-similar solution
- Castor, McCray & Weaver (1975) — energy-driven bubble
- Chevalier & Clegg (1985) — free-wind / cluster wind
- Hopkins et al. (2018) — mechanical feedback coupling (Appendix E)
- Smith et al. (2018) — supernova/wind feedback, host carve-out
- Koo & McKee (1992) — time-varying wind bubbles, phase structure
- Agertz et al. (2013) — feedback-in-a-cell tests
- Mellema et al. (2006) — C²-Ray (future photoionization work)
