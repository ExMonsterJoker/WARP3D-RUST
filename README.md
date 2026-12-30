# WARP3D-RUST

> [!IMPORTANT]
> **Repository Status (Frozen Oracle)**
>
> - This standalone repository is **frozen at verified oracle baseline [`fracture-engine-oracle-v1`](https://github.com/ExMonsterJoker/WARP3D-RUST/tree/fracture-engine-oracle-v1)** (37 meshes, 43 WARP3D 18.5.0 golden fixtures, fail-loud boundary hardening, and solver-free `SE(3)` / `NaN`-`Inf` invariant verification).
> - Active development of `crates/fracture_engine` and API 579-1 / ASME FFS-1 Part 9 integration has been consolidated into **[ExMonsterJoker/fieldcraft-WARP3D](https://github.com/ExMonsterJoker/fieldcraft-WARP3D)** (`warp3d/develop`, consolidated in [fieldcraft-WARP3D#60](https://github.com/ExMonsterJoker/fieldcraft-WARP3D/pull/60) / [`60dcaaad`](https://github.com/ExMonsterJoker/fieldcraft-WARP3D/commit/60dcaaad4105468df0e381aba2e39e1f4c4f84e8)) to maintain a single canonical source of truth with zero cross-repo drift.
> - All verification benchmarks, golden fixtures, documentation, and technical explainer video references remain preserved here as a reproducible reference snapshot.

This is a Rust port of [WARP3D](http://www.warp3d.net) for [FieldCraft](https://github.com/tangency-labs/fieldcraft) — bringing WARP3D's 3D nonlinear fracture mechanics engine (`crates/fracture_engine`, domain $J$-integral and mixed-mode interaction integral `di*` capabilities) to memory-safe, zero-FFI Rust, with an upcoming API 579-1 / ASME FFS-1 Part 9 Level 3 Fitness-For-Service (FFS) toolkit (`crates/ffs_part9`).

[![Tier 1](https://github.com/ExMonsterJoker/WARP3D-RUST/actions/workflows/ci-tier1.yml/badge.svg)](.github/workflows/ci-tier1.yml)
[![Tier 2](https://github.com/ExMonsterJoker/WARP3D-RUST/actions/workflows/ci-tier2-pr.yml/badge.svg)](.github/workflows/ci-tier2-pr.yml)
[![Tier 3](https://github.com/ExMonsterJoker/WARP3D-RUST/actions/workflows/ci-tier3-nightly.yml/badge.svg)](.github/workflows/ci-tier3-nightly.yml)
![Rust 2024 | MSRV 1.95](https://img.shields.io/badge/rust-edition%202024%20%7C%20MSRV%201.95-orange)
![forbid(unsafe_code)](https://img.shields.io/badge/unsafe-forbidden-brightgreen)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue)](LICENSE)

> **Project Status**
> - **Phase 0 (Layer 1A Reuse Gate):** Complete (`BM-00a`–`BM-00i` passing)
> - **Phase 1B (`crates/fracture_engine`):** Complete (`BM-01a`–`BM-06b` passing, `0-ULP` deterministic)
> - **Phase 4 (`crates/ffs_part9`):** Planned next

---

## Background & Motivation

**[WARP3D](http://www.warp3d.net)** (developed at the University of Illinois at Urbana-Champaign) is the gold-standard open-source research code for 3D nonlinear fracture mechanics — providing pointwise crack-front domain $J$-integrals, mixed-mode interaction integrals ($K_I, K_{II}, K_{III}, T_{11}, T_{33}$), crack-face tractions, thermal/residual stress $J$-integrals, and small/finite-strain elastic-plastic fracture analysis.

This project **ports WARP3D's 3D fracture mechanics engine into pure Rust** — enabling auditable, cross-platform, zero-FFI fracture mechanics and **API 579-1 / ASME FFS-1 Part 9 Level 3** Fitness-For-Service (FFS) assessments without wrapping legacy Fortran:

- **Why not wrap WARP3D Fortran via FFI?** Calling WARP3D over C/Fortran FFI retains imperative mutable global solver state (`mod_jintegral.f`), complicates cross-platform builds, and still requires external scripts for Part 9 FAD construction.
- **Why not rewrite all of WARP3D's 3D FEA from scratch?** Re-implementing solid elements, volumetric anti-locking, $J_2$ plasticity, and sparse direct solvers duplicates roughly 70–80% of existing pure-Rust FEA infrastructure.

**Porting architecture:** Reuse [fieldcraft-WARP3D](https://github.com/ExMonsterJoker/fieldcraft-WARP3D) as **Layer 1A** with strictly **3 surgical patches**, directly port WARP3D's **11 `di*` domain & interaction integral Fortran modules** (`didriv.f`–`dicmj.f`) into a stateless, memory-safe, `0-ULP` deterministic Rust post-processor (`crates/fracture_engine`), and build API 579-1 Part 9 Level 3 (`crates/ffs_part9`) natively on top.

---

## Architecture

The system is organized into three decoupled layers communicating through immutable, versioned data contracts:

```mermaid
flowchart LR
    L1A["Layer 1A: fieldcraft-WARP3D (fem, solver, model + 3 patches)"]
    L1B["Layer 1B: crates/fracture_engine (Stateless 3D Domain J & M-Integrals)"]
    L2["Layer 2: crates/ffs_part9 (Planned: API 579-1 Part 9 Level 3 FAD & Audit)"]

    L1A -->|"GaussPointSnapshot (read-only)"| L1B
    L1B -->|"FractureStepResult (schema_version = 1)"| L2
```

- **Layer 1A — Reused 3D Nonlinear FEA Kernel (`fieldcraft-WARP3D`, pinned rev `326ec9a6`):**
  Provides `Hex8`/`Hex20` solid elements, mixed pressure-displacement volumetric anti-locking (`hybrid.rs`), small- and finite-strain $J_2$ Mises plasticity with isothermal piecewise-linear hardening (`Flow::Table`), thermal strain loading, follower surface pressure, and sparse Cholesky/LDLT Newton-Raphson with line search. Edits are strictly limited to **3 surgical patches**:
  1. Reference-volume mechanical stress-work density $W_{\text{mech},0} = W_{e,0} + W_{p,0}$ per unit reference volume $dV_0$.
  2. Nonlinear Step-0 self-equilibrating `initial_stress` ($\sigma^0$) and incompatible eigenstrain ($\varepsilon^0$).
  3. Lazy, read-only `GaussPointSnapshot` trait and `StepObserver` post-processing boundary.
- **Layer 1B — Stateless 3D Fracture Engine (`crates/fracture_engine`, WARP3D `di*` Rust Port):**
  Consumes immutable `GaussPointSnapshot` data per converged load step without mutating solver state. Enforces `#![forbid(unsafe_code)]`, panic-free Clippy denials (`unwrap_used`, `expect_used`, `panic`, `unimplemented`, `todo`, `unreachable`), and zero `HashMap`/`HashSet` usage (using `BTreeMap`/`BTreeSet` and fixed-order `f64` accumulation for `0-ULP` bit-identical determinism).
- **Layer 2 — API 579-1 Part 9 Level 3 Engine (`crates/ffs_part9`, Planned — Phases 4–5):**
  Will consume `FractureStepResult` (`schema_version = 1`) and load-step histories to evaluate Method A/B/C FADs, Annex 9G §9G.5 Direct Driving Force, Annex 9H $T$-stress constraint adjustments ($\Delta T_0$), structured `serde_json` audit logs, and staged Phase 5 extensions (Method D $J$-$R$ ductile tearing and non-Annex-9H $J$-$Q$).

<details>
<summary>WARP3D 11-module <code>di*.f</code> to <code>crates/fracture_engine</code> mapping</summary>

| WARP3D Fortran Source | Responsibility | Rust Module(s) in `crates/fracture_engine/src/` |
| :--- | :--- | :--- |
| `mod_jintegral.f`, `didriv.f` | Master domain driver, step/context state, result DTOs | `driver.rs`, `snapshot/context.rs`, `result.rs` |
| `distup.f` | Crack-front node ordering, tip clustering, symmetry flags | `frame/front.rs` |
| `diexp4.f` | Topological BFS ring expansion & virtual $q$-field | `domain/rings.rs`, `domain/q_field.rs` |
| `difrar.f` | Integrated front-advance area $A_q = \int q(s)\,ds$ | `frame/front_area.rs` |
| `dimrot.f` | Local orthonormal crack-front triad $(X_1, X_2, X_3)$ | `frame/triad.rs` |
| `di1dsf.f` | Front curvature fit, $\varepsilon_{33}$, nodal extrapolation of $W, \varepsilon^{\text{th}}, \varepsilon^0$ | `frame/curvature.rs`, `domain/extrap.rs` |
| `dielem_a.f` | Domain $J_{\text{mech}}$, finite-strain PK1 $V_0$, $J_{\text{therm/init}}$ ($J_6$, $J_7+J_8$) | `domain/j_integral.rs` |
| `dielem_b.f` | Polar $(r, \theta)$ projection, Williams SIFs & point-force $T$-stress | `interaction/polar.rs`, `interaction/aux_fields.rs`, `interaction/m_integral.rs` |
| `dielem_c.f` | Crack-face traction surface integrals ($J_{\text{face}}$, $I_{\text{face}}$) | `domain/face_j.rs`, `interaction/face_i.rs` |
| `dicmj.f` | Ring summation, symmetry scaling, $A_q$ normalization | `assemble.rs` |

</details>

### How SIF Extraction & Path Independence Are Checked

`crates/fracture_engine` is the stateless, deterministic 3D domain and interaction-integral kernel ported from WARP3D 18.5.0's `di*` modules, paired with `fieldcraft-WARP3D` for full nonlinear Hex20 FEA solves (see [Current Scope & Limitations](#current-scope--limitations) for its explicit validity guards).

```mermaid
flowchart TD
    S["Shared setup: GaussPointSnapshot + crack-front triad X1 X2 X3<br/>frame/triad.rs, frame/front_area.rs, domain/rings.rs, domain/q_field.rs<br/>topological rings 1..N, smooth q-field, A_q = integral of q ds"]
    JA["Branch A - 3D domain J-integral<br/>domain/j_integral.rs, domain/face_j.rs<br/>J_mech + J_therm/init J6 J7+J8 + J_face incl. DeformedFollower<br/>normalized J per ring = Jbar / A_q"]
    MB["Branch B - Two-state interaction integral, M-integral<br/>interaction/m_integral.rs, interaction/aux_fields.rs, interaction/face_i.rs<br/>MechanicalOnlyReason gate, then Williams Mode I/II/III + point-force T-stress<br/>decoupled K_I K_II K_III T_11 T_33, or K_J from J_ep"]
    V["Verification and runtime diagnostics, assemble.rs and result.rs<br/>ring_spread_pct over summary_ring_range default rings 2..=5<br/>energy_consistency_rel_err: j_from_k vs j_mean<br/>DomainDiagnostics via StationResult::diagnostics, 0-ULP f64"]
    S --> JA
    S --> MB
    JA --> V
    MB --> V
```

**Stress intensity factors & T-stress.** The 3D two-state interaction integral ($M$-integral; Walters, Paulino & Dodds) superposes FEA fields with analytical Williams asymptotic auxiliary fields along the local crack-front triad $(X_1, X_2, X_3)$ to decouple $K_I, K_{II}, K_{III}$, plus a point-force auxiliary state for $T_{11}, T_{33}$. Non-mechanical terms enter both branches: crack-face tractions (including deformed follower tractions in finite strain), thermal strain gradients ($\partial\varepsilon^{\text{th}}/\partial X_1$), and initial/weld residual strain gradients ($\partial\varepsilon^0/\partial X_1$, including elastic `InitialStateJ7J8`). When a `MechanicalOnlyReason` blocks the LEFM interaction integral (plastic or finite-strain baseline), the outcome is `InteractionOutcome::Inapplicable` and callers defer to $K_J = \sqrt{J_{ep}E'}$ — see the guards in [Current Scope & Limitations](#current-scope--limitations).

**Runtime, not just test-only, diagnostics.** Every solve already populates, per station:

- `StationResult.ring_spread_pct` — `100 * (max - min) / |j_mean|` over the configurable `summary_ring_range` (default rings `2..=5`; Ring 1 at the crack-tip singularity excluded, rings past the summary window may touch free boundaries). `None` with fewer than 2 summary rings or `|j_mean| <= EPSILON`.
- `InteractionStationResult.energy_consistency_rel_err` — `|j_from_k - j_mean| / |j_mean|`, where $j_{from\_k} = (K_I^2 + K_{II}^2)/E' + K_{III}^2/(2\mu)$. `None` unless the interaction integral was computed (absent for `NotRequested`/`Inapplicable`).

The derived, non-serialized `StationResult::diagnostics(summary_ring_range, DiagnosticThresholds)` (also `FractureStepResult::diagnostics(thresholds)`) repackages these as percent values with pass/fail booleans (`DomainDiagnostics`, defaults `< 1.0%` ring spread / `< 0.5%` energy mismatch) without changing `FractureStepResult` (`schema_version = 1`) or 0-ULP determinism.

| Verification check | Acceptance criterion (scoped, not universal) | Scope |
| :--- | :--- | :--- |
| Domain path independence | Typically `< 1.0%` spread over `summary_ring_range` (default rings `2..=5`) | LEFM: `BM-01`, `BM-02`, `BM-03` (rings 2–6), `BM-04`; up to `< 1.5%` (`BM-05`, `BM-06`) and `< 2.0%` $J$ spread (`BM-05b`, combined residual/EPFM) |
| LEFM energy consistency | $\lvert J_{\text{domain}} - [(K_I^2 + K_{II}^2)/E' + K_{III}^2/(2\mu)] \rvert / \lvert J_{\text{domain}} \rvert < 0.5\%$ | Linear-elastic benchmarks (`BM-02`) |
| Thermal zero-identity | $J \approx 0$ under uniform free thermal expansion | Nakamura & Parks identity (`BM-04`) |
| WARP3D 18.5.0 parity | `< 0.5%` (LEFM `BM-01`–`BM-03`), `< 1.0%` (`BM-04` thermal), `< 1.5%` (EPFM/residual `BM-05`, `BM-06`) | `43` golden fixtures (see [Verification & Benchmark Results](#verification--benchmark-results)) |
| Determinism | 0-ULP bit-identical reruns (no `HashMap`/`HashSet` iteration order) | All domain & interaction modules |

Full derivations and per-benchmark criteria: [Docs/benchmark_verification_plan_doc06.md](Docs/benchmark_verification_plan_doc06.md), [crates/fracture_engine/EGM.md](crates/fracture_engine/EGM.md), and the suites in [crates/fracture_engine/tests/](crates/fracture_engine/tests/).

---

## Current Scope & Limitations

- **Library-only today:** There is no standalone CLI or GUI application. `crates/fracture_engine` consumes pre-meshed `Hex8`/`Hex20` models via `fieldcraft-model` and converged `GaussPointSnapshot` fields.
- **Layer 2 upcoming:** `crates/ffs_part9` (API 579-1 Part 9 Level 3 FADs, §9G.5 Direct Driving Force, Annex 9H) is scheduled for Phase 4.
- **Explicit physical guards in `crates/fracture_engine`:**
  - `KinematicsMode::FiniteStrain` supports `ReferenceDead` and scalar-pressure `DeformedFollower` crack-face tractions, while rejecting `EigenstrainGradient` (`J6`), `InitialStateJ7J8`, active thermal/initial eigenstrain, and interaction integrals (`FractureError::UnsupportedFiniteStrainCombination(FiniteStrainConflict::*)`).
  - Two-state interaction integrals enforce small-strain linear elasticity with no plasticity or `InitialStateBaseline` (`FractureError::MechanicalOnlyViolation`), while supporting thermoelastic (`I_therm`), explicit eigenstrain (`I_init`), and linear-elastic Step-0 `InitialFields::stress` under `ResidualFormulation::InitialStateJ7J8 { baseline: None, .. }`.
  - Combined small-strain crack-face tractions and active thermal/initial eigenstrain are supported in both `evaluate_j` and `evaluate_interaction`.
- **Constitutive scope:** Layer 1A uses isothermal incremental $J_2$ plasticity (`Flow::Table`); Ramberg-Osgood deformation plasticity (`mm02.f`) is deferred to Phase 5.
- **Performance & small-strain envelope:** On ~51k-DOF 3D EPFM benchmarks (`BM-06b`), the pure-Rust sparse Cholesky solve is ~5× slower than WARP3D 18.5.0 (~14 min vs. ~2 min 54 s), and adaptive step cutbacks can continue past global plastic collapse ($L_{r,\max} = 1.18$); engineering applicability remains bounded by the API 579-1 FAD $L_{r,\max}$ cutoff.

---

## Dependencies & Toolchain

- **Rust:** Edition `2024`, MSRV `1.95`, Cargo workspace resolver `3`
- **Runtime:** Zero Fortran or C FFI at runtime (WARP3D 18.5.0 is used strictly offline to generate golden parity fixtures)

| Crate | Source / Version | Role |
| :--- | :--- | :--- |
| `fieldcraft-fem`, `fieldcraft-solver`, `fieldcraft-model` | `ExMonsterJoker/fieldcraft-WARP3D` (rev `326ec9a6`) | Layer 1A pure-Rust 3D FEA kernel & model types |
| `serde`, `serde_json` | `1` | Versioned `FractureStepResult` (`schema_version = 1`) & fixture/report serialization |
| `flate2` *(dev)*, `sha2` *(dev)* | `1` (`rust_backend`), `0.10` | `.json.gz` mesh fixture loading & SHA-256 provenance checks |

---

## Verification & Benchmark Results

Following **ASME V&V 10-2019**, every benchmark is anchored to closed-form analytical solutions or independent peer-reviewed literature/standards to avoid circular validation, with **43 WARP3D 18.5.0 golden fixtures** serving as secondary cross-code translation parity checks.

### Headline V&V Metrics

- **Phase 0 — Layer 1A Reuse Gate (`BM-00a`–`BM-00i`):** `9 / 9` **PASS**
- **Phase 1B — 3D Fracture Engine (`BM-01a`–`BM-06b`):** `12 / 12` **PASS**
- **Determinism Audit:** `0-ULP` bit-identity (`f64::to_bits`), zero `HashMap`/`HashSet` in `crates/fracture_engine/src`
- **`BM-01` 3-grid $\text{GCI}_{\text{fine}}$** (surface crack, $a/t=0.5, a/c=0.5$): **`0.0377%`** ($\phi = 15^\circ, p = 1.938$) and **`0.0470%`** ($\phi = 90^\circ, p = 3.155$) *(limit $\le 0.30\%$)*
- **`BM-06` 3-grid $\text{GCI}_{\text{fine}}$** (1T C(T) EPFM, $a/W=0.50, n=10, L_r=1.0$): **`0.0196%`** ($p = 2.480$) *(limit $\le 0.30\%$)*
- **`BM-06b` pressurized pipe component benchmark** (`KCSCLE1`, $R_i/t=10, a/t=0.50, a/c=0.40, n=10$): 3-grid elastic $\text{GCI}_{\text{fine}}$ **`0.1416%`** on $J$ / **`0.0706%`** on $K_J$ ($p_{\text{obs}} = 2.48\text{–}2.72$), elastic $K_J(90^\circ)$ within **`+0.73%`** of API 579-1 Table 9B.12 and **`+0.022%`** of WARP3D 18.5.0, EPFM $J$ within **`+0.04%–+0.37%`** ($\le 0.18\%$ on $K_J$) of WARP3D through $L_r = 1.155$, and identical API 579-1 Option 2 FAD transition (`SAFE` at $L_r = 1.045$ → `UNSAFE` at $L_r = 1.100$)
- **`BM-01b` penny-crack convergence order $p_{\text{obs}}$:** **`4.325`** (`k1→k2`), **`2.674`** (`k2→k3`) *(limit $\ge 1.70$)*
- **Fixture Provenance:** `37` SHA-256-verified compressed meshes (`14.0 MB` / `26.2 MB` cap) and `43` WARP3D 18.5.0 golden fixtures (`179.8 KB`)

Full provenance and SHA-256 manifests are generated by `cargo run -p fracture_engine --release --locked --example vv_report` and uploaded as the `vv-report` workflow artifact in [Tier 3 CI](.github/workflows/ci-tier3-nightly.yml).

<details>
<summary>Phase 0: Layer 1A Reuse Gate (<code>BM-00a</code>–<code>BM-00i</code>) — 9 / 9 PASS</summary>

| ID | Module / Patch Verified | Primary Literature / Standard Anchor | Acceptance Criteria | Status |
| :--- | :--- | :--- | :--- | :--- |
| `BM-00a` | `shape.rs`, `quadrature.rs` (`Hex8`/`Hex20`, 8-pt & 27-pt) | MacNeal & Harder (1985); Henshell & Shaw (1975); Barsoum (1976) | Patch stress error $< 10^{-12}$; $\det J > 0$ at all 27 GPs | **PASS** |
| `BM-00b` | `hybrid.rs`, `finite.rs` (volumetric anti-locking) | MacNeal & Harder Lamé ($\nu \to 0.4999$); Cook's membrane; Abaqus 3.2.14 | $< 0.5\%$ vs Lamé & analytical cylinder; $< 1.0\%$ Cook's | **PASS** |
| `BM-00c` | `plasticity.rs`, `elastoplastic.rs` ($J_2$ small & finite strain) | Simo (1992); Miehe et al. (2002); Dodds & Healy (1991) | Yield $< 10^{-10}$; tangent $< 10^{-6}$; finite-strain parity $< 1.0\%$ | **PASS** |
| `BM-00d` | `element.rs`, `system.rs` (3D thermoelasticity) | NAFEMS LE11 (1990); Timoshenko & Goodier (1970) | Free bar $< 10^{-12}$; LE11 $< 2.0\%$; hollow cylinder $< 0.5\%$ | **PASS** |
| `BM-00e` | `face.rs`, `finite.rs` (follower vs dead pressure) | Schweizerhof & Ramm (1984); Shvartsman (2007); Elastica ODE | Buckling $p_{\text{cr}} < 1.0\%$; cantilever tip $< 0.5\%$ | **PASS** |
| `BM-00f` | `cholesky.rs`, `ldlt.rs`, `nonlinear.rs` (`CriticalPoint`) | NAFEMS Perforated Strip; Sze, Liu & Lo (2004) | Residual $< 10^{-12}$; collapse $< 1.5\%$; peak RAM $< 7.8\text{ GB}$ | **PASS** |
| `BM-00g` | **Patch 1:** `PointState` stress-work $W$, `Flow::Table` | Simo (1992); Kumar, German & Shih (1981) | $W_e, W_p, W_{\text{tot}}$ exact $< 10^{-9}$; RO table ($N \ge 50$) $< 0.05\%$ | **PASS** |
| `BM-00h` | **Patch 2:** Step-0 `initial_stress` ($\sigma^0$) & $\varepsilon^0$ | Analytical Mises autofrettage; Lei, O'Dowd & Webster (2000) | Step-0 $\|R\|/\|F_{\text{int}}\| < 10^{-10}$; relaxed stress $< 0.5\%$ | **PASS** |
| `BM-00i` | **Patch 3:** `GaussPointSnapshot`, PK1 $P$, Voigt order | Moran & Shih (1987); MacNeal & Harder Twisted Beam | Objectivity $< 10^{-10}$; non-symmetric $P_{12} \ne P_{21}$ | **PASS** |

</details>

<details>
<summary>Phase 1B: 3D Fracture Engine (<code>BM-01a</code>–<code>BM-06b</code>) — 12 / 12 PASS</summary>

| ID | Title | Tier | Acceptance Criteria | Status |
| :--- | :--- | :--- | :--- | :--- |
| `BM-01a` | Analytical Williams & Point-Force Snapshot Injection + 0-ULP Determinism | Tier 1 | $< 0.05\%$ Rings 2–5, $< 0.01\%$ rotation sensitivity, $< 10^{-11}$ extrap, 0-ULP bit-identity | **PASS** |
| `BM-01b` | Embedded Closed-Loop Penny & Elliptical Cracks | Tier 2 / Tier 3 | $< 0.5\%$ Sneddon/Irwin $K_I$ & Wang $T_{11}$, $< 1.0\%$ Kassir-Sih/He-Hutchinson, $p_{\text{obs}} \ge 1.70$ | **PASS** |
| `BM-01c` | $q$-Function Type 4 vs Types 1–3, Symmetry & Benthem Vertex Layer | Tier 1 / Tier 2 | Symmetry $< 10^{-10}$, Type 4 vs 1–3 $< 0.2\%$, linear vs quad $q < 0.5\%$, $\nu=0$ spread $< 0.2\%$ | **PASS** |
| `BM-01` | Semi-Elliptical Surface Crack in Plate (Tension & Bending) | Tier 2 / Tier 3 | 3-grid $\text{GCI}_{\text{fine}} \le 0.3\%$, $< 1.5\%$ Raju-Newman (1979), $< 0.5\%$ WARP3D, Rings 2–5 $< 1.0\%$ | **PASS** |
| `BM-02` | 3D Mixed-Mode (I+II+III) & Non-Planar Curved Cracks | Tier 2 | Energy consistency $< 0.5\%$, $< 1.0\%$ Walters/Gosz-Moran, $< 0.5\%$ WARP3D, Rings 2–5 $< 1.0\%$ | **PASS** |
| `BM-03` | 3D Solid $T$-Stress ($T_{11}, T_{33}$) & Pressurized Crack-Face Benchmark | Tier 2 | Superposition $< 0.5\%$, $< 1.5\%$ Wang/Wang-Bell/Lewis-Wang, $< 0.5\%$ WARP3D, Rings 2–6 $< 1.0\%$ | **PASS** |
| `BM-04` | Thermally Stressed 3D Crack Domain Path-Independence ($J_{\text{therm}}$) | Tier 2 | $J_{\text{therm}}$ OFF $> 15\%$ divergence, ON Rings 2–5 $< 1.0\%$, $< 1.5\%$ Wu & Carlsson, $< 1.0\%$ WARP3D | **PASS** |
| `BM-05` | Self-Equilibrated Residual Stress (Step-0 Equilibrium & $J_{\text{init}}/J_{\text{face}}$) | Tier 2 | Step-0 $\|R\|/\|F_{\text{int}}\| < 10^{-8}$, $< 1.5\%$ Wu & Carlsson / Gadallah / WARP3D, Rings $< 1.5\%$ | **PASS** |
| `BM-05b` | Non-Proportional Elastic-Plastic Residual History (Annex 9G §9G.5) | Tier 3 | Omitting $J_{\text{init}} > 30\%$ error, Rings 2–6 $J_{\text{mod}}$ spread $< 2.0\%$, mechanical-only $I$-integral guard | **PASS** |
| `BM-06` | Small-Strain SGC EPFM (1T C(T) & 1T SE(B), `Flow::Table`) | Tier 2 / Tier 3 | 3-grid $\text{GCI}_{\text{fine}} \le 0.3\%$, $< 1.5\%$ WARP3D, $< 2.0\%$ NUREG/CR-6317 SGC, Rings $< 1.5\%$ | **PASS** |
| `BM-06a` | Finite-Strain Crack-Tip Blunting SSY (`Hex8` Hybrid & `Hex20` 27-pt) | Tier 3 | Far-field spread $< 1.0\%$, $K_I^2/E'$ & WARP3D $< 1.5\%$, `Hex8` vs `Hex20` $< 1.5\%$ | **PASS** |
| `BM-06b` | Pressurized Cylindrical Shell EPFM ($R_i/t=10, a/t=0.5, a/c=0.4$) | Tier 3 | Elastic $K_I < 2.5\%$ API 579-1 Table 9B.12, EPFM $< 1.5\%$ WARP3D, Rings $< 1.5\%$ | **PASS** |

</details>

---

## Getting Started & Usage

### Quick Rust API Example

```rust
use fracture_engine::{
    AdvanceHint, DomainConfig, FieldCraftContext, InteractionOutcome,
    PreparedDomain, StepMetadata, SymmetryPlane,
};

let ctx = FieldCraftContext::from_model(&model, "step1", &[], false)?;
let domain = PreparedDomain::new(&ctx, DomainConfig {
    front_nodes: crack_front_nodes,
    crack_plane_normal: [0.0, 1.0, 0.0],
    advance_hint: AdvanceHint::Direction([1.0, 0.0, 0.0]),
    symmetry: SymmetryPlane::QuarterX2X3,
    ..DomainConfig::default()
})?;

let result = domain.evaluate_all(&snapshot, StepMetadata { step_index: 0 })?;
for st in &result.stations {
    if let InteractionOutcome::Computed(int) = &st.interaction {
        println!("node={} J={:.4} K_I={:.3} T_11={:.3}", st.front_node, st.j_mean, int.k_i, int.t_11);
    }
}
```

### Running the Three-Tier Verification Suites

```bash
# Tier 1: Fast commit gate (clippy, Layer 1A reuse gate, unit tests, BM-01a, BM-01c)
cargo clippy --workspace --all-targets --locked -- -D warnings
cargo test --locked --test layer1a_reuse_gate --release --message-format=short
cargo test -p fracture_engine --lib --locked --message-format=short
cargo test -p fracture_engine --test stage0_scaffolding --test bm01a_code_verif --test bm01c_q_symmetry --release --locked --message-format=short

# Tier 2: Reference & WARP3D golden parity suite
cargo test -p fracture_engine --release --locked \
  --test bm01b_closed_loop --test bm01c_q_symmetry --test bm01_surface_crack \
  --test bm02_mixed_mode --test bm03_tstress_face --test bm04_thermal \
  --test bm05_residual --test bm06_epfm --message-format=short

# Tier 3: Full EPFM, GCI, memory profile & V&V provenance report
cargo test --locked --test layer1a_reuse_gate bm00f --release --message-format=short -- --ignored --nocapture
cargo test -p fracture_engine --release --locked --test bm01_surface_crack --test bm01b_closed_loop --test bm05_residual --test bm06_epfm --message-format=short -- --ignored --nocapture
cargo run -p fracture_engine --release --locked --example vv_report
```

---

## Repository Layout & Documentation

```text
WARP3D-RUST/
├── Cargo.toml                         # Workspace manifest & Layer 1A pinned rev
├── crates/fracture_engine/            # Layer 1B: stateless 3D domain J & interaction integrals
│   ├── EGM.md                         # Crate contracts & architecture blueprint
│   ├── examples/                      # Fixture generators & vv_report binary
│   └── tests/                         # BM-01a..BM-06b verification suites
├── test/
│   ├── layer1a_reuse_gate/            # Phase 0 BM-00a..BM-00i gate
│   └── fixtures/                      # 37 compressed meshes + 43 WARP3D goldens
├── artifacts/                         # Local gitignored output of `--example vv_report` (uploaded in Tier 3 CI)
├── Docs/                              # Specifications, gap analysis & benchmark plans
└── .github/workflows/                 # Tier 1, Tier 2, Tier 3 CI workflows
```

**Key Documents:**
- Master Specification (`DOC-01`): [Docs/Doc01_ffs_level3_warp3d_to_rust_spec.md](Docs/Doc01_ffs_level3_warp3d_to_rust_spec.md)
- Gap Analysis (`DOC-02`): [Docs/gap_analysis_doc02.md](Docs/gap_analysis_doc02.md)
- Benchmark Verification Plan (`DOC-06`): [Docs/benchmark_verification_plan_doc06.md](Docs/benchmark_verification_plan_doc06.md)
- Journal Benchmark Specification: [Docs/Phase%201A_1B%20Verification%20Benchmarks.md](Docs/Phase%201A_1B%20Verification%20Benchmarks.md)
- `fracture_engine` Blueprint: [crates/fracture_engine/EGM.md](crates/fracture_engine/EGM.md)
- V&V Provenance Report generator: [crates/fracture_engine/examples/vv_report.rs](crates/fracture_engine/examples/vv_report.rs) (see [Tier 3 CI](.github/workflows/ci-tier3-nightly.yml) `vv-report` artifact)

---

## Roadmap

- [x] **Phase 0:** Layer 1A Reuse Gate (`BM-00a`–`BM-00i`) & 3 surgical patches in `fieldcraft-WARP3D` (`326ec9a6`)
- [x] **Phases 1–3 (`Phase 1B`):** Stateless `crates/fracture_engine` — linear-elastic domain $J$, mixed-mode interaction integrals ($K_I, K_{II}, K_{III}, T_{11}, T_{33}$), crack-face tractions, thermal & residual $J$, small/finite-strain EPFM, 3-tier CI & `vv_report`
- [ ] **Phase 4:** Core `crates/ffs_part9` — API 579-1 Part 9 Level 3 Method A/B/C FADs, Annex 9G §9G.5 Direct Driving Force, Annex 9H $T$-stress constraint ($\Delta T_0$), structured JSON audit trail
- [ ] **Phase 5:** Staged Layer 2 extensions — Method D ($J$-$R$ ductile tearing stability), non-Annex-9H $J$-$Q$ triaxiality, optional Ramberg-Osgood (`mm02.f`) feature flag

---

## Special Thanks & Acknowledgments

- **WARP3D & University of Illinois at Urbana-Champaign:** Special thanks to **Professor Robert H. Dodds, Jr.** and the **WARP3D Research Group at the University of Illinois at Urbana-Champaign** ([www.warp3d.net](http://www.warp3d.net), [rhdodds/warp3d](https://github.com/rhdodds/warp3d)), distributed under the **University of Illinois/NCSA Open Source License**, for decades of open-source 3D fracture mechanics research, the `di*` domain & interaction integral formulations, and the WARP3D 18.5.0 distribution used for cross-code parity verification. *This is an independent Rust project and is not affiliated with or endorsed by the WARP3D Team or the University of Illinois at Urbana-Champaign.*
- **FieldCraft:** Thanks to [tangency-labs/fieldcraft](https://github.com/tangency-labs/fieldcraft) (dual-licensed **MIT OR Apache-2.0**, forked with 3 surgical patches at [ExMonsterJoker/fieldcraft-WARP3D](https://github.com/ExMonsterJoker/fieldcraft-WARP3D)) for the clean-room pure-Rust 3D FEA crates powering Layer 1A.
- **Standards & Literature:** Grateful acknowledgment to the authors and committees behind ASME V&V 10-2019, API 579-1 / ASME FFS-1, EPRI NP-1931, NUREG/CR-6317, NAFEMS, and the foundational fracture mechanics literature (Shih, Moran, Nakamura, Parks, Raju, Newman, Walters, Paulino, Gosz, Wang, Lei, O'Dowd, Webster, Kumar, German, Wu, Carlsson, Dodds, Healy).

<details>
<summary>WARP3D Citation (BibTeX)</summary>

```bibtex
@software{warp3d_uiuc,
  author       = {Dodds, Jr., Robert H. and {WARP3D Research Group}},
  title        = {WARP3D: 3-D Dynamic Nonlinear Fracture Analysis of Solids},
  institution  = {University of Illinois at Urbana-Champaign},
  url          = {http://www.warp3d.net},
  license      = {University of Illinois/NCSA Open Source License}
}
```

</details>

---

## License & Engineering Disclaimer

This project is licensed under the **MIT License** — see [LICENSE](LICENSE) for details. Upstream dependencies retain their respective licenses: FieldCraft (`MIT OR Apache-2.0`) and WARP3D (`University of Illinois/NCSA Open Source License`).

**Engineering Disclaimer:** Fitness-For-Service assessments under API 579-1 / ASME FFS-1 must be reviewed and qualified by a competent engineer. This software is provided "as is", without warranty of any kind, as set forth in the MIT License.
