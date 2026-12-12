# Layer 1B Combined Loading, Thermoelastic Interaction Integrals, and Finite-Strain Crack-Face Tractions

* **Author:** ExMonsterJoker
* **Status:** Implemented
* **Date:** 2026-12-12
* **Target Crate:** `crates/fracture_engine` (`ExMonsterJoker/WARP3D-RUST`, synced 1:1 with `crates/fracture_engine` in `ExMonsterJoker/fieldcraft-WARP3D`)
* **Related Specs:** [DOC-01](../Doc01_ffs_level3_warp3d_to_rust_spec.md), [DOC-02](../gap_analysis_doc02.md), [DOC-06](../benchmark_verification_plan_doc06.md), [Phase 1B Design](./phase1b_fracture_engine.md)

---

## 1. Overview & Motivation

`crates/fracture_engine` is the stateless, `wasm32`-clean, deterministic Layer 1B 3D domain and interaction integral engine. All API 579-1 / ASME FFS-1 Part 9 Level 3 post-processing lives in Layer 2 (`crates/ffs_part9` in `fieldcraft-WARP3D`), decoupled via `FractureStepResult` (`RESULT_SCHEMA_VERSION = 1`).

Three hard guards in `crates/fracture_engine/src/driver.rs` currently block standard pressurized-equipment Part 9 Level 3 evaluations (internal surface flaws in hot pressurized piping and vessels):

1. **Combined small-strain crack-face tractions + thermal strain:** `check_combined_face_traction_and_thermal()` rejects any step where crack-face tractions and thermal strains coexist (`FractureError::CombinedFaceTractionAndThermal`).
2. **Thermal & eigenstrain LEFM interaction integrals (`K_I`, `K_II`, `K_III`, `T_11`, `T_33`):** `check_mechanical_only()` blocks `evaluate_interaction()` and sets `InteractionOutcome::Inapplicable` in `evaluate_all()` whenever `eps_thermal` or `eps_initial` is nonzero.
3. **Finite-strain crack-face tractions:** `PreparedDomain::new` rejects `KinematicsMode::FiniteStrain` whenever `ctx.crack_faces` is non-empty (`FiniteStrainConflict::CrackFaceTractions`).

This specification resolves all three blockers while preserving:
- Zero edits to Layer 1A (`fieldcraft-fem`, `fieldcraft-solver`, `fieldcraft-model`).
- Full `RESULT_SCHEMA_VERSION = 1` wire compatibility and non-breaking enum evolution for `fieldcraft-WARP3D` (PR 9 `contract.rs`, `front_order.rs`, `ffs_part9::RingSample`).
- Strictly deterministic (`BTreeMap`/`BTreeSet`, fixed sequential `f64` accumulation), halo-only (`Ring 1..=N+1`) evaluation ready for future GPU snapshots.

---

## 2. Locked Design Decisions

1. **Eigenstrain-inclusion consistency guard (`driver.rs`):**
   - `PreparedDomain::evaluate_j()` continues to honor `include_j_therm` and `ResidualFormulation::EigenstrainGradient { include_j_init }` ablation flags as today (preserving existing `J6` ablation tests in `driver.rs`, `bm01a_code_verif.rs`, and `bm04_thermal.rs`).
   - `PreparedDomain::evaluate_interaction()` and `PreparedDomain::evaluate_all()` (whenever `check_mechanical_only()` permits interaction evaluation) **fail fast** with `FractureError::InvalidInput` if active halo `eps_thermal > 1e-12` coexists with `include_j_therm == false`, or if active halo `eps_initial > 1e-12` coexists without `ResidualFormulation::EigenstrainGradient { include_j_init: true }`.
   - Note: `DomainConfig::default()` sets `include_j_therm: true` and `residual: ResidualFormulation::None`, so thermal interaction integrals work out of the box, whereas active `eps_initial > 1e-12` requires `ResidualFormulation::EigenstrainGradient { include_j_init: true }` for `evaluate_interaction()` / `evaluate_all()`.

2. **Finite-strain crack-face kinematics (`snapshot/context.rs`, `snapshot/fieldcraft.rs`, `domain/face_j.rs`):**
   - Add `pub kinematics: FaceLoadKinematics` (`#[derive(Default)]` with `ReferenceDead` default) directly to `CrackFaceLoad`, updating test struct literals in the same PR.
   - `FieldCraftContext::from_model_with_tractions` maps native `Load::Pressure` under `Procedure::NonlinearStatic(nl)` with `nl.nonlinear_geometry == true` to `FaceLoadKinematics::DeformedFollower`, and maps `Load::Pressure` (`nlgeom == false`), `Load::Traction`, and `CrackFaceTractionSet` (`apply_consistent_face_tractions`) to `FaceLoadKinematics::ReferenceDead`.
   - Under `KinematicsMode::SmallStrain`, `DeformedFollower` is treated identically to `ReferenceDead` (no error), allowing paired linear-elastic + finite-strain EPFM Option 3 FAD runs on the same `FractureContext`.
   - `DeformedFollower` accepts scalar pressure only (`TractionSpec::UniformPressure` and `TractionSpec::Field(FaceTractionField::Pressure(_))`) and rejects vector tractions (`UniformTraction`, `FaceTractionField::Traction`) unconditionally in `FractureContext::validate()` with `FractureError::InvalidInput` (a deformed follower vector traction is undefined regardless of `KinematicsMode`). Under `KinematicsMode::FiniteStrain`, `FaceTractionField::Pressure(p_fn)` is evaluated at reference coordinates $\mathbf{X}$ (`xyz_ref`) and pulled back via Nanson's deformed area vector $\mathbf{t}_\xi \times \mathbf{t}_\eta$.

3. **Interaction-integral diagnostics payload (`result.rs`, `assemble.rs`):**
   - `InteractionRingTerms` adds strictly optional (`#[serde(default, skip_serializing_if = "Option::is_none")]`) normalized `[f64; 4]` per-source fields (`i_mech`, `i_therm`, `i_init`, `i_face`) scaled by `sym_factor / a_q` for `[ModeI, ModeII, ModeIII, TStress]` before `e33`/eigenstrain subtraction in `T_11`. Populate these only when at least one non-mechanical/surface source (`i_therm`, `i_init`, `i_face`) is nonzero, keeping pure-mechanical serialized outputs compact (`None`).
   - `InteractionStationResult` adds optional `k_eff_ring_spread_pct`, `t_11_ring_spread_pct`, and `energy_consistency_scaled_err` (`|j_from_k - j_mean|` normalized by the summary-ring mean of `|j_mech| + |j_therm| + |j_init_or_j7_j8| + |j_face|`), where `K_eff = (K_I^2 + K_II^2 + (E' / (2.0 * mu)) * K_III^2).sqrt()`. (`|j_from_k - j_mean|` is already directly computable from `j_from_k` and `j_mean`.)

4. **Typed `MechanicalOnlyDiagnostic` reasons (`lib.rs`, `driver.rs`):**
   - Add `MechanicalOnlyReason { Plasticity, InitialStateJ7J8, FiniteStrain }`, `#[serde(default)] pub plasticity_active: bool` (set using the exact `max_domain_w_elastic` check in `check_mechanical_only()`), `MechanicalOnlyDiagnostic::blocking_reasons() -> Vec<MechanicalOnlyReason>`, and `fmt::Display` on both `MechanicalOnlyReason` and `MechanicalOnlyDiagnostic`.
   - Keep `FractureError::CombinedFaceTractionAndThermal` and `FiniteStrainConflict::CrackFaceTractions` intact (marked `#[deprecated]`) for 1:1 drop-in sync with `fieldcraft-WARP3D`.

5. **`evaluate_all()` finite-strain degradation (`driver.rs`):**
   - `evaluate_interaction()` continues returning `Err(FractureError::UnsupportedFiniteStrainCombination(FiniteStrainConflict::InteractionIntegral))` under `KinematicsMode::FiniteStrain`.
   - `evaluate_all()` degrades gracefully to `Ok(FractureStepResult)` with `InteractionOutcome::Inapplicable(diag)` (`finite_strain_active: true`), matching small-strain plasticity behavior.

---

## 3. Non-Goals (Out of Scope)

- Finite-strain thermal or residual stress (`ActiveThermalStrain`, `ActiveInitialEigenstrain`, `EigenstrainGradient`, `InitialStateJ7J8`, `InteractionIntegral`).
- Step-0 `InitialField::Stress` (`InitialStateJ7J8`) in LEFM interaction integrals (elastic Annex 9D profiles already use Bueckner crack-face superposition).
- Inhomogeneous / temperature-dependent elastic domain (`E(T)`, clad vessels, DMW / Annex 9E).
- EPFM $Q$-stress / triaxiality and CTOD ($\delta$) extraction (deferred to next Layer 1B milestone).
- Non-hex elements (`Tet10` / `Wedge15`) inside the integral halo, or propagating-crack / GTN tearing.
- Lifting `fieldcraft-engine`'s pre-solve native thermal ban (`native_fracture_eligible` in `native_fracture.rs`) or wiring `StaticSnapshot` thermal strains (follow-up PR in `fieldcraft-WARP3D` after PR 9 merges).

---

## 4. Technical Architecture & Mathematical Formulations

### 4.1 Finite-Strain Crack-Face Traction Pullback (`domain/face_j.rs`)

In the reference configuration $\Omega_0$, the finite-strain mechanical domain integral uses the first Piola-Kirchhoff stress $P = \det(F)\,\sigma\,F^{-T}$ and reference displacement gradient $\partial \mathbf{u}/\partial \mathbf{X}$:

$$
\bar{J}_{\text{mech},0} = \int_{V_0} \left( -W_{\text{mech},0}\,\delta_{1j} + P_{ij}\,\frac{\partial u_i}{\partial X_1} \right) \frac{\partial q}{\partial X_j}\,dV_0 + \bar{J}_{\text{curv},0}
$$

Equilibrium on the crack face $\Gamma_{c,0}$ requires the surface contribution in terms of the **first Piola-Kirchhoff nominal traction** $\mathbf{t}_0\,dA_0 = P\mathbf{N}_0\,dA_0$:

$$
\bar{J}_{\text{face},0} = -\int_{\Gamma_{c,0}} \mathbf{t}_0 \cdot \frac{\partial \mathbf{u}}{\partial \tilde{X}_1}\,q\,dA_0
$$

where $\partial \mathbf{u}/\partial \tilde{X}_1 = \cos\phi\,\partial\mathbf{u}/\partial X_1 + \sin\phi\,\partial\mathbf{u}/\partial X_3$ on curved fronts (`CurvatureFit != Straight`).

On each 4×4 Gauss point $(\xi_f, \eta_f)$ of face `cf` (`elem_label`, `face_idx`):
1. Compute reference coordinates $\mathbf{X}(\xi_f, \eta_f)$ and reference tangents $\mathbf{T}_\xi = \partial\mathbf{X}/\partial\xi_f$, $\mathbf{T}_\eta = \partial\mathbf{X}/\partial\eta_f$.
2. Compute reference area Jacobian $J_{A,0} = \|\mathbf{T}_\xi \times \mathbf{T}_\eta\|$; guard `!J_{A,0}.is_finite() || J_{A,0} <= 0.0` (returning `InvalidInput`), and enforce the crack-plane orientation check on the **reference** unit normal $\mathbf{N}_0 = (\mathbf{T}_\xi \times \mathbf{T}_\eta)/J_{A,0}$ (`n_hat_l[1].abs() >= 1e-6` and opposite sign to `ave_x2`). Checking $\mathbf{N}_0$ prevents large crack-tip blunting from triggering false orientation errors.
3. Evaluate the nominal traction element $\mathbf{t}_0\,dA_0$ (`scale = cf.schedule.evaluate(load_factor)`):
   - **`KinematicsMode::SmallStrain` or `FaceLoadKinematics::ReferenceDead`:**
     $$\mathbf{t}_0\,dA_0 = \text{scale} \cdot \mathbf{t}_{\text{ref}}(\mathbf{X}, \mathbf{N}_0)\,J_{A,0}\,d\xi_f\,d\eta_f$$
   - **`KinematicsMode::FiniteStrain` and `FaceLoadKinematics::DeformedFollower`:**
     Evaluate deformed nodal coordinates $\mathbf{x}_a = \mathbf{X}_a + \mathbf{u}_a$ from `cache.displacement(n)`, form deformed tangents $\mathbf{t}_\xi = \partial\mathbf{x}/\partial\xi_f$, $\mathbf{t}_\eta = \partial\mathbf{x}/\partial\eta_f$, and cross product $\mathbf{c}_{\text{def}} = \mathbf{t}_\xi \times \mathbf{t}_\eta$. Check `area_def = norm(c_def)`: if `!area_def.is_finite() || area_def <= 0.0`, return `Err(FractureError::SnapshotError(fem::Error::Degenerate(..)))`. By Nanson's relation ($\mathbf{n}\,da = \mathbf{c}_{\text{def}}\,d\xi_f\,d\eta_f$, matching `fieldcraft_fem::face::follower_pressure`), pull back the scalar pressure $p(\mathbf{X})$ evaluated at reference $\mathbf{X}$:
     $$\mathbf{t}_0\,dA_0 = -(\text{scale} \cdot p(\mathbf{X}))\,(\mathbf{t}_\xi \times \mathbf{t}_\eta)\,d\xi_f\,d\eta_f$$
4. Transform $\mathbf{t}_0\,dA_0$ into `triad` local coordinates and accumulate $-\mathbf{t}_{0,\text{local}} \cdot (\partial\mathbf{u}_{\text{local}}/\partial\tilde{X}_1)\,q\,w_\xi w_\eta$.

### 4.2 Thermoelastic & Eigenstrain Interaction Integrals (`interaction/m_integral.rs`)

For small-strain linear thermoelasticity with additive eigenstrain $\varepsilon^*_{ij} = \varepsilon^{\text{th}}_{ij} + \varepsilon^0_{ij}$ and Hooke's law $\sigma = \mathbb{C} : (\varepsilon - \varepsilon^*)$:
- State $(1)$ is the actual thermoelastic/eigenstrain field $(\sigma, \mathbf{u}, \varepsilon^*)$.
- State $(2)$ is the purely elastic auxiliary field $(\sigma^{\text{aux}}, \varepsilon^{\text{aux}}, \mathbf{u}^{\text{aux}}, \varepsilon^{*(2)} \equiv 0)$ for each `AuxMode` (`ModeI`, `ModeII`, `ModeIII`, `TStress`).

Polarizing $J = J_{\text{mech}} + J_6$ via $\mathbf{u} + \lambda\mathbf{u}^{\text{aux}}$, $\sigma + \lambda\sigma^{\text{aux}}$, $\varepsilon^* + 0$ and taking $\frac{d}{d\lambda}\big|_{\lambda=0}$ yields the exact two-state interaction integral:

$$
\bar{I}_{\text{vol}} = \int_V \left[ \left(\sigma_{ij} u^{\text{aux}}_{i,1} + \sigma^{\text{aux}}_{ij} u_{i,1} - \sigma_{jk}\varepsilon^{\text{aux}}_{jk}\delta_{1i}\right)\frac{\partial q}{\partial \tilde{X}_i} + \frac{\kappa_{\text{local}}}{h_3}\,q\,\mathcal{C}_{\text{curv}} + \sigma^{\text{aux}}_{ij}\frac{\partial \varepsilon^*_{ij}}{\partial \tilde{X}_1}\,q \right] dV
$$

splitting cleanly into:
- $\bar{I}_{\text{mech}}$: existing mechanical + curvature integrand (`term1 + term2 + term3 + term_extra`).
- $\bar{I}_{\text{therm}}$: $+\int_V \sigma^{\text{aux}}_{ij} \frac{\partial \varepsilon^{\text{th}}_{ij}}{\partial \tilde{X}_1}\,q\,dV$ (in moving triad $\tilde{X}$).
- $\bar{I}_{\text{init}}$: $+\int_V \sigma^{\text{aux}}_{ij} \frac{\partial \varepsilon^0_{ij}}{\partial \tilde{X}_1}\,q\,dV$ (in moving triad $\tilde{X}$).
- $\bar{I}_{\text{face}}$: surface contribution from `evaluate_interaction_face_bar()`.

**Critical fixes in `m_integral.rs`:**
1. **Constant-$q$ plateau skip:** Gate `(q_max - q_min).abs() <= 1e-15 && matches!(curvature, CurvatureFit::Straight)` on `!has_vol_q_terms` (where `has_vol_q_terms = nodal_eps_thermal.is_some() || nodal_eps_initial.is_some()`), matching `j_integral.rs:192`. Without this fix, straight-front interior plateau elements (`q == 1`) drop $\sigma^{\text{aux}}_{ij}\varepsilon^*_{ij,1}\,q$, destroying path independence.
2. **Moving-triad eigenstrain derivative:** On curved fronts (`phi != 0`), compute the global spatial gradient along the moving advance direction $\partial\varepsilon^*_{\text{glob}}/\partial \tilde{X}_1 = \cos\phi\,\partial\varepsilon^*_{\text{glob}}/\partial X_1 + \sin\phi\,\partial\varepsilon^*_{\text{glob}}/\partial X_3$ directly inside `m_integral.rs`'s Gauss-point loop (reusing `shape.derivatives()` and `jac_inv`, matching `j_integral.rs`). Because `eps_thermal` and `eps_initial` store engineering shears (`[3..6] = 2 * e_ij`), halve indices `[3..6]` before converting via `triad.mat3_to_local(&fem::rotation::tensor(&...))` and rotating into the moving triad via `rotate_mat3_to_moving_triad(..., c_phi, s_phi)` before contracting with `aux.stress`.
3. **Ring-1 $O(1/r)$ behavior for `TStress`:** Because $\sigma^{\text{aux}} \sim O(1/r)$ for `AuxMode::TStress`, standard Gauss quadrature in Ring 1 (`q ≈ 1`) under steep thermal shock is quantized against `summary_ring_range = (2, N)` with a `< 1%` ring-spread verification gate on Rings `2..=N`.

### 4.3 Front Eigenstrain Subtraction for $T_{11}$ and $T_{33}$ (`assemble.rs`, `driver.rs`)

In `m_integral.rs`, `AuxMode::TStress` uses the Michell/Williams unit-point-force field which extracts total geometric front strain:

$$
I_{\text{norm}}^{(T)} = \varepsilon_{11}^{\text{tot}}(s) = \varepsilon_{11}^{\text{el}}(s) + \varepsilon_{11}^*(s), \qquad \varepsilon_{33}(s) = \varepsilon_{33}^{\text{tot}}(s) = \varepsilon_{33}^{\text{el}}(s) + \varepsilon_{33}^*(s)
$$

In `assemble_station_interaction()`, $T_{11}$ and $T_{33}$ require **mechanical (elastic)** front strains:

$$
\varepsilon_{11}^{\text{el}}(s) = I_{\text{norm}}^{(T)} - \varepsilon_{11}^*(s), \qquad \varepsilon_{33}^{\text{el}}(s) = \varepsilon_{33}(s) - \varepsilon_{33}^*(s)
$$

$$
T_{11} = \begin{cases}
\dfrac{E}{1-\nu^2}\bigl(\varepsilon_{11}^{\text{el}}(s) + \nu\,\varepsilon_{33}^{\text{el}}(s)\bigr), & \text{PlaneStrain} \\[6pt]
E\,\varepsilon_{11}^{\text{el}}(s), & \text{PlaneStress}
\end{cases}
\qquad
T_{33} = \begin{cases}
E\,\varepsilon_{33}^{\text{el}}(s) + \nu\,T_{11}, & \text{PlaneStrain} \\
0, & \text{PlaneStress}
\end{cases}
$$

- **Front eigenstrain projection (`FrontEigenstrain`):** For each station `st`, project the extrapolated nodal eigenstrains $\varepsilon^*_{\text{node}} = \varepsilon^{\text{th}}_{\text{node}} + \varepsilon^0_{\text{node}}$ over `st.active_segments` (using segment-length weighting for `FrontOrder::Linear` and 4-point Gauss-Legendre `gauss_legendre(4)` quadrature for `FrontOrder::Quadratic`, matching `compute_e33` in `frame/curvature.rs`) into `st.triad` to obtain `(eps_star_11, eps_star_33)`.
- **Wire compatibility:** `StationResult::e33` remains the total geometric front strain `e33`, preserving existing Layer 2 expectations while yielding exact $T_{11} = T_{33} = 0$ on unconstrained uniform thermal expansion ($\sigma \equiv 0$, $\varepsilon^* = \alpha\Delta T\,\mathbf{I}$).

### 4.4 `HaloEigenstrainCache` (`driver.rs`)

- **Step-scoped `HaloEigenstrainCache`:** Built once per `DomainSubsetCache` in `driver.rs`:
  - Scans `halo_elements` once to compute `(max_thermal_strain, max_initial_eigenstrain)` using `ACTIVE_FIELD_TOL = 1e-12`.
  - Lazily computes `nodal_eps_thermal: Option<BTreeMap<u32, [f64; 6]>>` and `nodal_eps_initial: Option<BTreeMap<u32, [f64; 6]>>` via `extrapolate_voigt6_halo` once when needed.
  - Borrowed by both `evaluate_j_with_cache()` and `evaluate_interaction_with_cache()` inside `evaluate_all()` so halo extrapolation never executes twice per step (`GaussPointSnapshot` itself remains single-query per halo element via `DomainSubsetCache`).
- **No `extrap.rs` churn:** `m_integral.rs` computes `∂ε*/∂X̃_1` inline inside its Gauss-point loop where `shape` and `jac_inv` are already computed (matching `j_integral.rs`), avoiding extra `hex8`/`hex20` or `inverse3(&jac)` calls and leaving `eval_element_voigt6_dx1()` untouched.

### 4.5 Centralized Capability Policy Matrix (`driver.rs`, `lib.rs`)

All static and runtime capability checks consolidate into one declarative policy layer in `driver.rs` using `ACTIVE_FIELD_TOL = 1.0e-12`:

| Entry Point | Condition | Outcome |
| :--- | :--- | :--- |
| `PreparedDomain::new` / `with_residual` | `FiniteStrain` + `EigenstrainGradient` or `InitialStateJ7J8` | `Err(UnsupportedFiniteStrainCombination(..))` |
| `PreparedDomain::new` / `with_residual` | `FiniteStrain` + `CrackFaceLoad` (`ReferenceDead` or scalar-pressure `DeformedFollower`) | `Ok` (allowed) |
| `FractureContext::validate` | `DeformedFollower` + vector traction (`UniformTraction` / `Traction`) (any `KinematicsMode`) | `Err(InvalidInput(..))` |
| `evaluate_j_with_cache` | `FiniteStrain` + active `eps_thermal > 1e-12` or `eps_initial > 1e-12` | `Err(UnsupportedFiniteStrainCombination(ActiveThermalStrain / ActiveInitialEigenstrain))` |
| `evaluate_j_with_cache` | `SmallStrain` + `crack_faces` + active `eps_thermal > 1e-12` | `Ok` (if `include_j_therm == true`, adds `j_therm + j_face`; ablation `include_j_therm == false` still honored) |
| `evaluate_interaction` | `FiniteStrain` | `Err(UnsupportedFiniteStrainCombination(InteractionIntegral))` |
| `evaluate_interaction` | `SmallStrain` + plasticity / `initial_stress_active` / `InitialStateJ7J8` (with or without `baseline`) | `Err(MechanicalOnlyViolation(diag))` |
| `evaluate_interaction` | Active `eps_thermal > 1e-12` with `include_j_therm == false`, OR active `eps_initial > 1e-12` without `EigenstrainGradient { include_j_init: true }` | `Err(InvalidInput(..))` |
| `evaluate_all` | `evaluate_j_with_cache` fails | Propagate `Err(..)` |
| `evaluate_all` | `check_mechanical_only` fails (`Plasticity`, `InitialStateJ7J8`, `FiniteStrain`) | `Ok(FractureStepResult)` with `InteractionOutcome::Inapplicable(diag)` |
| `evaluate_all` | `check_mechanical_only` passes, but active `eps_thermal`/`eps_initial` violates inclusion toggle | `Err(InvalidInput(..))` |
| `evaluate_all` | `check_mechanical_only` passes & inclusion toggles match | `Ok(FractureStepResult)` with `InteractionOutcome::Computed(int_res)` |

Note the ordering in `evaluate_all()`: checking `include_j_therm` / `include_j_init` inside the `check_mechanical_only() == Ok(())` branch guarantees that `ResidualFormulation::InitialStateJ7J8` (which sets `want_j_therm = false` in `j_integral.rs`) cleanly yields `InteractionOutcome::Inapplicable` rather than failing fast on `eps_thermal`.

---

## 5. Public API & Schema Delta

### 5.1 `crates/fracture_engine/src/lib.rs`
```rust
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum MechanicalOnlyReason {
    Plasticity,
    InitialStateJ7J8,
    FiniteStrain,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct MechanicalOnlyDiagnostic {
    pub max_plastic_strain: f64,
    pub max_w_plastic_0: f64,
    pub max_thermal_strain: f64,
    pub max_initial_eigenstrain: f64,
    pub initial_stress_active: bool,
    pub baseline_present: bool,
    #[serde(default)]
    pub plasticity_active: bool,
    #[serde(default)]
    pub finite_strain_active: bool,
    #[serde(default)]
    pub initial_state_j7_j8_active: bool,
}
```
- Implement `MechanicalOnlyDiagnostic::blocking_reasons(&self) -> Vec<MechanicalOnlyReason>`, `fmt::Display` for `MechanicalOnlyReason` and `MechanicalOnlyDiagnostic`, and update `FractureError::MechanicalOnlyViolation` Display to cite `blocking_reasons()` alongside telemetry.
- Mark `FractureError::CombinedFaceTractionAndThermal` and `FiniteStrainConflict::CrackFaceTractions` `#[deprecated]` without removing them.
- Re-export `FaceLoadKinematics` and `MechanicalOnlyReason` from `lib.rs`.

### 5.2 `crates/fracture_engine/src/snapshot/context.rs` & `fieldcraft.rs`
- Add `FaceLoadKinematics { #[default] ReferenceDead, DeformedFollower }` (`Copy, PartialEq, Eq, Default, Serialize, Deserialize`).
- Add `pub kinematics: FaceLoadKinematics` to `CrackFaceLoad`.
- Document on `FaceTractionField::Pressure` that `p(xyz)` is evaluated at reference coordinates $\mathbf{X}$.
- Update `FieldCraftContext::from_model_with_tractions` to set `DeformedFollower` exclusively for native `Load::Pressure` when `Procedure::NonlinearStatic(nl)` has `nl.nonlinear_geometry == true`, and `ReferenceDead` for all other supported crack-face loads (`Load::Pressure` with `nlgeom=false`, `Load::Traction`, `CrackFaceTractionSet`).

### 5.3 `crates/fracture_engine/src/result.rs` & `assemble.rs`
Keep `RESULT_SCHEMA_VERSION = 1`. Add strictly additive optional fields (`#[serde(default, skip_serializing_if = "Option::is_none")]`):
- On `InteractionRingTerms` (populated as `Some(...)` only when at least one non-mechanical/surface term `i_therm`, `i_init`, `i_face` is nonzero, else `None`):
  - `pub i_mech: Option<[f64; 4]>`
  - `pub i_therm: Option<[f64; 4]>`
  - `pub i_init: Option<[f64; 4]>`
  - `pub i_face: Option<[f64; 4]>`
- On `InteractionStationResult` *(implementation note: `k_eff_ring_spread_pct`, `t_11_ring_spread_pct`, and `energy_consistency_scaled_err` were intentionally omitted from the DTO as derivable from `.rings` / `StationResult::rings`)*:
  - `pub k_eff_ring_spread_pct: Option<f64>` *(omitted)*
  - `pub t_11_ring_spread_pct: Option<f64>` *(omitted)*
  - `pub energy_consistency_scaled_err: Option<f64>` *(omitted)*

Where:
- `K_eff = (k_i * k_i + k_ii * k_ii + (e_eff / (2.0 * mu)) * k_iii * k_iii).sqrt()` per ring and at station summary.
- `k_eff_ring_spread_pct` / `t_11_ring_spread_pct` = `Some(100.0 * (max - min) / mean.abs())` when `summary_count >= 2` and `mean.abs() > f64::EPSILON`, else `None`.
- `energy_consistency_scaled_err` = `|j_from_k - j_mean| / mean_abs_j_sum`, where `mean_abs_j_sum` is the summary-ring mean of `|j_mech| + |j_therm| + |j_init_or_j7_j8| + |j_face|` passed into `assemble_station_interaction` (`Option<f64>`, `None` if `j_mean_opt` is `None` or `mean_abs_j_sum <= f64::EPSILON`). Pass `i_bars: &[InteractionBarTerms]` (or `InteractionBarTerms` + `mean_abs_j_sum: Option<f64>`) into `assemble_station_interaction()`.

---

## 6. Staged Implementation Plan

### Stage 1 — Contracts, Capability Policy & `HaloEigenstrainCache`
- **Files:** `src/lib.rs`, `src/result.rs`, `src/snapshot/context.rs`, `src/snapshot/fieldcraft.rs`, `src/snapshot/mod.rs`, `src/driver.rs` (policy + cache scaffolding).
- **Tasks:**
  1. Add `FaceLoadKinematics`, `CrackFaceLoad::kinematics`, `MechanicalOnlyReason`, `MechanicalOnlyDiagnostic::plasticity_active`, additive `InteractionRingTerms` / `InteractionStationResult` fields, and deprecate retired error variants.
  2. Update `FieldCraftContext::from_model_with_tractions` (`nl.nonlinear_geometry` mapping) and `FractureContext::validate()` (unconditional `DeformedFollower` scalar-pressure guard).
  3. Add step-scoped `HaloEigenstrainCache` in `driver.rs`.
  4. Consolidate guard matrix in `driver.rs`, update existing `CrackFaceLoad` struct literals (`face_j.rs`, `face_i.rs`, `driver.rs`, `bm01a_code_verif.rs`), and update existing guard tests in `driver.rs` (`mechanical_only_and_combined_face_thermal_guards` cases 2–3 and `CombinedFaceTractionAndThermal`), `bm01a_code_verif.rs` (`CombinedFaceTractionAndThermal`), and `bm04_thermal.rs` (`check_guard`).
- **Verification:** `cargo test -p fracture_engine --lib --locked --message-format=short`.

### Stage 2 — Finite-Strain Crack-Face Tractions (`domain/face_j.rs` + `driver.rs`)
- **Files:** `src/domain/face_j.rs`, `src/domain/mod.rs`, `src/driver.rs`, `tests/bm06_epfm.rs`.
- **Tasks:**
  1. Unify `face_j.rs` around `evaluate_j_face_bar(..., kinematics: KinematicsMode)` supporting both `ReferenceDead` and Nanson-pullback `DeformedFollower`, preserving reference-normal orientation checks and returning `SnapshotError(fem::Error::Degenerate(..))` on degenerate deformed surface Jacobians.
  2. Wire `evaluate_j_face_bar` into `KinematicsMode::FiniteStrain` inside `driver.rs::evaluate_j_with_cache()`, wire `evaluate_all()` graceful `FiniteStrain` degradation (`InteractionOutcome::Inapplicable`), and flip `driver.rs`'s `dom_fs.evaluate_all()` assertion to expect `InteractionOutcome::Inapplicable`.
- **Verification:**
  - Analytical finite-strain `ReferenceDead` and `DeformedFollower` unit tests in `face_j.rs` (including large-displacement rotated face where `J_face` differs from `ReferenceDead` and degenerate deformed Jacobian error).
  - Coupled `fieldcraft-solver` (`nlgeom = true`) finite-strain pressurized-crack / API TR 579-A pipe test in `bm06_epfm.rs` verifying outer-ring path independence (`< 1.5%` spread).

### Stage 3 — Thermoelastic & Eigenstrain Interaction Integrals (`interaction/m_integral.rs`, `assemble.rs`, `driver.rs`)
- **Files:** `src/interaction/m_integral.rs`, `src/interaction/mod.rs`, `src/assemble.rs`, `src/driver.rs`.
- **Tasks:**
  1. Update `evaluate_interaction_bar()` to return `InteractionBarTerms { i_mech_bar, i_therm_bar, i_init_bar, i_face_bar }`, gate the straight-front constant-$q$ plateau skip on `!has_vol_q_terms`, and integrate $+\sigma^{\text{aux}}_{ij}\frac{\partial\varepsilon^*_{ij}}{\partial\tilde{X}_1}q\,dV$ inline in the moving triad (halving engineering shears `[3..6]`).
  2. Compute per-station `FrontEigenstrain` `(eps_star_11, eps_star_33)` from `HaloEigenstrainCache` along `st.active_segments` (matching `compute_e33`'s `gauss_legendre(4)` rule on quadratic segments) and subtract them from `i_norm[3]` and `e33` inside `assemble_station_interaction()` while keeping `StationResult::e33` as total geometric strain.
  3. Populate optional `i_mech`/`i_therm`/`i_init`/`i_face` on `InteractionRingTerms` (when thermal/init/face terms are active); `k_eff_ring_spread_pct`, `t_11_ring_spread_pct`, and `energy_consistency_scaled_err` were intentionally omitted from `InteractionStationResult` as derivable from `.rings` / `StationResult::rings`.
- **Verification:**
  - Unconstrained uniform thermal expansion ($\sigma \equiv 0$, $\varepsilon^* = \alpha\Delta T\,\mathbf{I}$) asserting $K_I = K_{II} = K_{III} = T_{11} = T_{33} = 0$ (`< 1e-12`) in both `PlaneStrain` and `PlaneStress`.
  - Curved-front analytical eigenstrain `BM-01a` extension verifying `energy_consistency_scaled_err` & `i_therm`/`i_init` attribution.
  - Combined small-strain crack-face pressure + thermal shock (`bm04_thermal.rs` / new test) verifying `< 1%` ring spread on Rings `2..=N` and `J` vs `J_from_K` consistency.
  - Walters & Gosz (2005) / Nakamura & Parks thermoelastic interaction benchmark and steep thermal-shock Ring-1 error quantification (`< 1%` spread on Rings `2..=N`).

### Stage 4 — Determinism, Halo Discipline, V&V & PR 9 Sync
- **Files:** `tests/bm01a_code_verif.rs`, `tests/stage0_scaffolding.rs`, `examples/vv_report.rs`, `crates/fracture_engine/**/EGM.md`.
- **Tasks:**
  1. Update `assert_step_result_bit_identical()` in `bm01a_code_verif.rs` to assert 0-ULP equality on all new `InteractionRingTerms`, `InteractionStationResult`, and `MechanicalOnlyDiagnostic` fields.
  2. Add `CountingSnapshot` tests confirming every halo element is queried strictly once per step in `evaluate_all()` under combined thermal + traction loading.
  3. Add additive entries to `vv_report.rs` without mutating existing Phase 1B fixtures, run full `cargo clippy --workspace --all-targets --locked -- -D warnings` and Tier 1/2/3 suites.
  4. Sync `crates/fracture_engine` 1:1 into `ExMonsterJoker/fieldcraft-WARP3D` in a single atomic PR after PR 9 merges (preserving `fieldcraft-WARP3D`-only `contract.rs`, `front_order.rs`, and their `lib.rs` re-exports), then follow up with `native_fracture_eligible` / `StaticSnapshot` thermal wiring in `fieldcraft-WARP3D`.
