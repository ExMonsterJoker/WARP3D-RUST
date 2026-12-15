# Physics & Formula-to-Code Map — `crates/fracture_engine`

> Formula-to-code traceability for the Rust domain / interaction integral engine.
> Every Rust symbol below was checked against the source at commit
> `027566e45dc30abade147734886583069530f5e0` (`crates/fracture_engine/src/`).
> WARP3D file names are the origin cited in each Rust module header.

**How to use:** find the physical quantity → open the Rust file → change only the
“Editable Parameters / Where to Modify” entry. `DomainConfig` is defined in
[`driver.rs:65`](../crates/fracture_engine/src/driver.rs) (fields: `front_nodes`,
`closed_loop`, `front_order`, `crack_plane_normal`, `advance_hint`,
`tangent_override`, `curvature_mode`, `q_profile`, `min_ring`, `max_ring`,
`summary_ring_range`, `symmetry`, `kinematics`, `plane_constraint`, `residual`,
`include_j_therm`, `box_tol_relat`).

## Reference table

| Stage / Equation | WARP3D | Rust Implementation | Editable Parameters / Where to Modify |
| --- | --- | --- | --- |
| **Front Topology & Orthonormal Triad** $(\mathbf{X}_1, \mathbf{X}_2, \mathbf{X}_3)$ | `distup.f`, `dimrot.f` | `frame/front.rs::CrackFront::build`, `frame/triad.rs::LocalTriad::from_normal_and_tangent` | `DomainConfig`: `front_nodes`, `closed_loop`, `front_order`, `crack_plane_normal`, `advance_hint`, `tangent_override`, `box_tol_relat` (default `DEFAULT_BOX_TOL_RELAT = 3.0e-4`, `frame/front.rs:11`). |
| **Front Curvature & Tangential Strain** $\kappa$, $\varepsilon_{33}$ | `di1dsf.f` | `frame/curvature.rs::fit_station_curvature`, `compute_e33`, `rotate_mat3_to_moving_triad` | `DomainConfig::curvature_mode` (`CurvatureMode::Auto` = quadratic/quartic poly + straightness guard, `Circular` = exact 3-point circumcircle; the *fit results* are `CurvatureFit::{Straight, Circle, QuadraticPoly, QuarticPoly}`). Edit `fit_station_curvature` to swap the local fit rule. |
| **Virtual Advance Area** $A_q = \int_{\Gamma} q(s)\,ds$ | `difrar.f` (area), `diexp4.f` (rings / $q$) | `frame/front_area.rs::compute_front_q_area`, `domain/rings.rs` (`expand_uniform_rings`, `expand_pointwise_rings`), `domain/q_field.rs::element_q_values` | `DomainConfig`: `q_profile` (`QProfile::UniformFrontAdvance` Type 4 vs `PointwiseStation` Types 1–3), `min_ring`, `max_ring`, `summary_ring_range`. Edit `domain/q_field.rs` to change $q$-ramp weights or the `dieliq` mid-side linearization. |
| **Halo GP-to-Node Extrapolation** ($\varepsilon^{\text{th}}, \varepsilon^0, \varepsilon^{\text{init,eff}}, W_{\text{eff}}$) | `di1dsf.f` | `domain/extrap.rs::hex8_extrap_matrix`, `hex20_ls_extrap_matrix`, `extrapolate_small_strain_halo`, `extrapolate_effective_initial_eigenstrain_halo` (plus `extrapolate_scalar_halo`, `extrapolate_voigt6_halo` used by `driver.rs`) | Edit the $8\times 8$ trilinear or $20\times 27$ least-squares matrices in `domain/extrap.rs` (`build_hex8_extrap_matrix`, `build_hex20_ls_extrap_matrix`) to change smoothing / gradient recovery. |
| **Small-Strain Volume $J$** $\bar{J}_{\text{mech}} = \int_V \left(\sigma_{ij} u_{i,1} - W \delta_{1j}\right) q_{,j}\,dV$ | `dielem_a.f` (`J1+J2`) | `domain/j_integral.rs::evaluate_small_strain_j_mech_bar` → `evaluate_j_volume_bar_inner` | `DomainConfig::kinematics = SmallStrain`. Edit the integrand inside `evaluate_j_volume_bar_inner` (`j_integral.rs:136`). |
| **Finite-Strain Volume $J$** $\bar{J}_{\text{mech}} = \int_{V_0} \left(P_{ij} u_{i,1} - W_{\text{mech},0} \delta_{1j}\right) q_{,j}\,dV_0$ | `dielem_a.f` (`geonl`) | `domain/j_integral.rs::evaluate_finite_strain_j_mech_bar` | `DomainConfig::kinematics = FiniteStrain`. Consumes Layer 1A Patch 1 ($W_{\text{mech},0} = W_{e,0} + W_{p,0}$) via `GaussPointSnapshot` (`fem::snapshot`). |
| **Thermal & Residual $J$** ($\bar{J}_{\text{therm}}$, Lei `J6`, Appendix K `J7+J8`) | `dielem_a.f` (`J6`, `J7+J8`) | `domain/j_integral.rs::evaluate_small_strain_j_volume_bar`, `snapshot/baseline.rs::InitialStateBaseline` | `DomainConfig::include_j_therm`, `residual` (`ResidualFormulation::None`, `EigenstrainGradient { include_j_init }`, `InitialStateJ7J8 { baseline, omit_j7_j8_front_elems }`), `ACTIVE_FIELD_TOL = 1e-12` (`driver.rs:38`). `InitialStateJ7J8` disables explicit `J6` to avoid double-counting. |
| **Crack-Face Traction $J$** $\bar{J}_{\text{face}} = -\int_{S_c} t_i u_{i,1} q\,dS$ | `dielem_c.f` | `domain/face_j.rs::evaluate_j_face_bar`, `evaluate_small_strain_j_face_bar` | `CrackFaceLoad` in `snapshot/context.rs` (`FaceTractionField`, `TractionSpec`, `LoadSchedule`, `FaceLoadKinematics`). |
| **Auxiliary Fields & Interaction $I$-Integral** (Modes I/II/III, $T$) | `dielem_b.f`, `dielem_c.f` | `interaction/polar.rs::polar_coords`, `aux_fields.rs::eval_aux_field`, `m_integral.rs::evaluate_interaction_bar`, `face_i.rs::evaluate_interaction_face_bar` | `AuxMode` in `aux_fields.rs` (`ModeI`, `ModeII`, `ModeIII`, `TStress` — Williams asymptotic fields + point-force $T$-stress), `reorder_face_nodes_l603` + Duffy mapping in `face_i.rs`. |
| **Symmetry, Normalization & $K$/$T$ Extraction** | `dicmj.f` | `assemble.rs::symmetry_factor`, `effective_modulus`, `assemble_station_j`, `assemble_station_interaction` | `DomainConfig`: `symmetry` (`SymmetryPlane::CrackPlaneX2` / `QuarterX2X3` → factor $2.0$; `None` / `FrontNormalX3` → $1.0$), `plane_constraint` ($E' = E/(1-\nu^2)$ for plane strain vs $E$ for plane stress). Formulas below. |

## Assembly equations (`assemble.rs`)

Sign / scaling conventions, so contributors don't have to hunt for them:

**Normalized ring $J$ & equivalent $K_J$** (`assemble_station_j`, `assemble.rs:37`):

$$
J = \frac{f_{\text{sym}}}{A_q}\left(\bar{J}_{\text{mech}} + \bar{J}_{\text{therm}} + \bar{J}_{\text{init}} + \bar{J}_{\text{face}}\right),
\qquad
K_J = \operatorname{sgn}(\bar{J})\sqrt{|\bar{J}|\,E'}
$$

where in code $J$ is averaged over `summary_ring_range` to give `j_mean`, and
`k_j = sign(j_mean) * sqrt(|j_mean| * e_eff)` (`assemble.rs:88`).

**Mode decomposition & $T$-stress** (`assemble_station_interaction`, `assemble.rs:210`):

$$
K_I = \frac{E'}{2} I^{(1)}, \quad
K_{II} = \frac{E'}{2} I^{(2)}, \quad
K_{III} = \mu I^{(3)}, \quad
J_K = \frac{K_I^2 + K_{II}^2}{E'} + \frac{K_{III}^2}{2\mu}
$$

With crack-plane symmetry (`CrackPlaneX2` / `QuarterX2X3`), $K_{II}$ and $K_{III}$
are zeroed (`assemble.rs:249`). For plane strain:

$$
T_{11} = E'\left(\varepsilon_{11}^{\text{el}} + \nu \varepsilon_{33}^{\text{el}}\right),
\qquad
T_{33} = E\,\varepsilon_{33}^{\text{el}} + \nu T_{11}
$$

where $\varepsilon_{11}^{\text{el}} = I^{(T)} - \varepsilon_{11}^{\text{eig}}$ and
$\varepsilon_{33}^{\text{el}} = \varepsilon_{33} - \varepsilon_{33}^{\text{eig}}$
(`compute_front_eigenstrain`, `assemble.rs:120`). Plane stress instead returns
$T_{11} = E\,\varepsilon_{11}^{\text{el}}$, $T_{33} = 0$.

**Effective modulus** (`effective_modulus`, `assemble.rs:28`):
$E' = E/(1-\nu^2)$ (plane strain) or $E' = E$ (plane stress); $\mu = E/(2(1+\nu))$.

## Guards that change behaviour (don't loosen silently)

- `ACTIVE_FIELD_TOL = 1.0e-12` (`driver.rs:38`) gates “active” thermal / initial
  eigenstrain detection.
- `KinematicsMode::FiniteStrain` rejects `EigenstrainGradient` and
  `InitialStateJ7J8` residuals, active thermal/initial strain, and the
  interaction integral (`driver.rs`, `PreparedDomain::new` / `evaluate_interaction`).
- Interaction integrals require small-strain linear elasticity: plasticity,
  finite strain, or a present `InitialStateBaseline` make them
  `InteractionOutcome::Inapplicable` in `evaluate_all` (error in `evaluate_interaction`).
  Linear-elastic Step-0 `InitialFields::stress` (`initial_stress_active`) is supported
  when paired with `ResidualFormulation::InitialStateJ7J8 { baseline: None, .. }`.
- Output boundary: `result.rs::FractureStepResult` with
  `schema_version = RESULT_SCHEMA_VERSION = 1` — the DTO consumed by the planned
  `crates/ffs_part9` (not yet present in this workspace; only
  `crates/fracture_engine` is a member).

## Module map (for the Archify diagram)

`snapshot/` (boundary) → `driver.rs::PreparedDomain` (orchestrator) →
`frame/` (Stage 1 geometry) → `domain/` (Stage 1/3 J branch) +
`interaction/` (Stage 2 I branch) → `assemble.rs` → `result.rs`.
See `crates/fracture_engine/src/EGM.md` and the per-submodule `EGM.md` files.
