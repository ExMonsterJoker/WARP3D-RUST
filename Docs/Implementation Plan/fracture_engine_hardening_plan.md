# Implementation Plan — `crates/fracture_engine` Silent-Bug Hardening & Baseline Lock

## Document Control & Metadata

| Field | Detail / Reference |
| :--- | :--- |
| **Target Repository** | `ExMonsterJoker/Fracture-Mechanics-in-Rust` (`Docs/Implementation Plan/fracture_engine_hardening_plan.md`) |
| **Audited Snapshot** | `WARP3D-RUST` commit `3a67ed6a5d650c9711defbf19067fe2eb3348fa3` (`crates/fracture_engine`, 8,695 LOC production `src/`) |
| **Layer 1A Pin** | `ExMonsterJoker/fieldcraft-WARP3D` (`feat/layer1a-fracture-patches`, commit `326ec9a6`) |
| **Purpose** | Eliminate silent-bug vectors at the `fieldcraft-WARP3D` boundary and inside `fracture_engine`, verify geometric/algebraic invariants without solver coupling, and lock a verified post-processor baseline before resuming `fieldcraft-WARP3D` bug hunting |
| **Build Hygiene (Slot 5)** | Keep `.cargo/config.toml` untouched (`target-dir = ~/.cache/cargo-targets/slot-5`, `rustc-wrapper = "sccache"`, `incremental = false`, `jobs = 8`); use crate-scoped `--message-format=short` commands |

## 1. Scope & Non-Goals

### In Scope

1. **Fail-loud boundary & output hardening (4 core fixes + defense-in-depth guards):** Reject non-finite upstream `GaussPointSnapshot` fields, `NaN` Jacobians, missing front-node eigenstrains, overlapping section assignments, and non-finite outputs instead of silently masking or defaulting them.
2. **Direct negative unit tests + solver-free invariant suite (`AnalyticalSnapshot`):** Verify every Stage 1 guard directly (exact error variants/fields), plus 3D `SE(3)` invariance, rigid-displacement/scaling homogeneity, and calibrated pure-mode orthogonality.
3. **CI-matched Tier 1–3 gate sweep, `vv_report`, `EGM.md` sync & annotated baseline tag:** Match `.github/workflows/ci-tier3-nightly.yml` (`--release --locked`), record provenance, and freeze the verified `WARP3D-RUST` oracle commit.

### Explicit Non-Goals

* No edits to `fieldcraft-WARP3D` (`326ec9a6`).
* No relaxation of `DOC-06 Rev 4` tolerances.
* No Lean 4 / Aeneas translation of `f64` kernels (defer formal proofs to standalone mathematical specs if needed later for publication/V&V).

---

## 2. Stage 1 — Fail-Loud Boundary & Guard Fixes (~100–130 LOC)

Complete all Stage 1 fixes and their targeted unit tests in a single commit. Each fix converts a silent corruption path into an explicit `FractureError`.

### Pre-Edit Checks (2 minutes)

Before editing, inspect:
1. `fem::snapshot::GaussPointData` fields (confirm no additional fields beyond `sigma`, `f`, `w_elastic_0`, `w_plastic_0`, `plastic_strain`, `eps_thermal`, `eps_initial`).
2. `crates/fracture_engine/src/snapshot/baseline.rs::validate_against_cache` (verify whether deserialized `InitialStateBaseline` values are checked for finiteness).
3. `domain/face_j.rs`, `interaction/face_i.rs`, and `frame/front_area.rs` for any `<= 0.0` Jacobian/normal checks or unguarded runtime `FaceTractionField` evaluations.
4. Confirm no existing test fixture intentionally uses overlapping section overrides in `FieldCraftContext`.

### Stage 1 Fixes

* **1.1 Snapshot finiteness gate + defense-in-depth `NaN` guards**
  * **Files:** `crates/fracture_engine/src/error.rs`, `crates/fracture_engine/src/snapshot/context.rs:349-395` (`DomainSubsetCache::populate`), `crates/fracture_engine/src/driver.rs`, `crates/fracture_engine/src/snapshot/baseline.rs`.
  * **Change:**
    1. Add a dedicated `FractureError::NonFiniteSnapshotField` variant (e.g., `{ elem_label: Option<u32>, gp_idx: Option<usize>, node_label: Option<u32>, field: &'static str }`) rather than overloading `fem::Error::Degenerate`, and update any exhaustive match arms in `src/`, `tests/`, and `examples/`.
    2. Inside `DomainSubsetCache::populate()`, validate `snap.load_factor().is_finite()`, every `u[0..3].is_finite()`, and every field of every `GaussPointData` (`sigma`, `f`, `w_elastic_0`, `w_plastic_0`, `plastic_strain`, `eps_thermal`, `eps_initial`, plus any other numeric fields found in pre-edit check #1). (`InitialStateBaseline::capture` inherits this guard automatically; also check `w_plastic_0` finiteness inside `InitialStateBaseline::validate_against_cache` to protect deserialized baselines.)
    3. In `driver.rs`, replace raw `f64::max` in `max_norm_inf`, `prepare_halo_eigenstrains`, and `check_mechanical_only` with a `nan_propagating_max(a: f64, b: f64) -> f64` helper (`if a.is_nan() || b.is_nan() { f64::NAN } else { a.max(b) }`).
    4. Add a final `verify_step_result_finite(&FractureStepResult) -> Result<()>` check before returning from `evaluate_j`, `evaluate_interaction`, and `evaluate_all` so internal `NaN`s (which `assemble_station_j`'s `f64::min`/`f64::max` or `energy_consistency_rel_err`'s `filter` would otherwise mask) always fail loud.

* **1.2 `NaN`-safe Jacobian guards (volume + surface/front audit)**
  * **Files:** `domain/j_integral.rs:400`, `interaction/m_integral.rs:299`, `domain/extrap.rs:279, 418` (plus any unguarded `<= 0.0` surface/front Jacobian checks found in `domain/face_j.rs`, `interaction/face_i.rs`, and `frame/front_area.rs`).
  * **Change:** Replace `if det_j <= 0.0` with:
    ```rust
    if !det_j.is_finite() || det_j <= 0.0
    ```
    In `domain/face_j.rs` and `interaction/face_i.rs`, also verify runtime `FaceTractionField` outputs are finite (matching `snapshot/fieldcraft.rs::apply_consistent_face_tractions`).

* **1.3 Remove front eigenstrain fallback**
  * **File:** `crates/fracture_engine/src/assemble.rs:133-143, 187` (`compute_front_eigenstrain`).
  * **Change:**
    1. Confirmed safe: `driver.rs` populates `nodal_eps_thermal` and `nodal_eps_initial` densely over `&self.halo_elements` (`Ring 1..=N+1`), covering all nodes of every station's `active_segments`.
    2. Change `node_eps_star` to return `Result<[f64; 6]>`: when `nodal_eps_thermal` (or `nodal_eps_initial`) is `Some(map)` and `map.get(&n)` is `None`, return `Err(FractureError::InvalidInput(format!("missing nodal ... for front node {n}")))`, matching `j_integral.rs:373` and `m_integral.rs:40`.
    3. Harden `if total_len <= 1e-30` to return `Err` if `!total_len.is_finite()`.

* **1.4 Reject overlapping section assignments**
  * **File:** `crates/fracture_engine/src/snapshot/fieldcraft.rs:271-278` (`FieldCraftContext::from_model_with_tractions`; `from_model` delegates here).
  * **Change:** Iterate `for (sec_name, section) in model.sections()` and store `elem_to_section: BTreeMap<u32, (&str, &model::Section)>`. On insert:
    ```rust
    if let Some((prev_name, prev_sec)) = elem_to_section.insert(elem_label, (sec_name.as_str(), section)) {
        if prev_name != sec_name.as_str() {
            return Err(FractureError::InvalidInput(format!(
                "element {elem_label} assigned to overlapping sections `{prev_name}` (material `{}`) and `{sec_name}` (material `{}`)",
                prev_sec.material, section.material
            )));
        }
    }
    ```

### Stage 1 Targeted Unit Tests

Add direct unit tests (since Stage 1.1 blocks snapshot `NaN`s before Stage 1.2 is reachable via `evaluate_all`):
* `domain/j_integral.rs`, `interaction/m_integral.rs`, `domain/extrap.rs`: verify a `NaN` Jacobian returns `Err(...)`.
* `assemble.rs`: verify `compute_front_eigenstrain` with `Some(map)` missing a front node returns `Err(FractureError::InvalidInput(_))`.
* `snapshot/fieldcraft.rs`: verify two distinct sections covering the same element return `Err(FractureError::InvalidInput(_))` naming both sections and materials, while duplicate element IDs within a single section set remain accepted.

### Stage 1 Verification Gate

```bash
cargo check -p fracture_engine --message-format=short
cargo clippy -p fracture_engine --all-targets --message-format=short -- -D warnings
cargo test -p fracture_engine --lib --message-format=short
cargo test -p fracture_engine --release --test bm04_thermal --test bm05_residual --test initial_stress_interaction --message-format=short
```

---

## 3. Stage 2 — Solver-Free Invariant Verification Suite

Add `crates/fracture_engine/tests/invariants_audit.rs` using `AnalyticalSnapshot` (`snapshot/analytical.rs`) so **zero `fieldcraft-solver` code executes**. Inspect `tests/bm01a_code_verif.rs` and `tests/common/mod.rs` first to reuse existing mesh/Williams helpers without duplicating existing assertions.

### 3.1 `NaN` / `Inf` Boundary Rejection Matrix (Exact Variant Assertions)

Construct a valid `AnalyticalSnapshot` on a small Hex8/Hex20 crack mesh, then mutate **one field at a time** to `f64::NAN`, `f64::INFINITY`, and `f64::NEG_INFINITY` and assert `PreparedDomain::evaluate_all` returns `Err(FractureError::NonFiniteSnapshotField { field, .. })` matching the **exact offending field name**:

* `load_factor`
* Single nodal displacement component `u[k]` (`k = 0..3`)
* Single `GaussPointData` entry across `xyz_ref[0..3]` (mutated via `insert_element`, since `AnalyticalSnapshot::from_fields` overwrites `xyz_ref`), `f[0..3][0..3]`, `sigma[0..6]`, `w_elastic_0`, `w_plastic_0`, `plastic_strain`, `eps_thermal[0..6]`, `eps_initial[0..6]` — covering all 10 boundary fields (`load_factor`, `displacement`, and all 8 `GaussPointData` fields) end-to-end through `PreparedDomain::evaluate_all`
* Explicitly assert `gp.plastic_strain = f64::NAN` and `gp.eps_thermal = [f64::NAN; 6]` fail with `NonFiniteSnapshotField` rather than bypassing `check_mechanical_only` or `ACTIVE_FIELD_TOL`.

### 3.2 3D `SE(3)` Rigid-Body Rotation & Translation Invariance + Homogeneity

Implement the test tensor/Voigt rotation helpers **independently** of `fracture_engine` (mind the factor of 2 on engineering shear strains $\gamma_{ij} = 2\varepsilon_{ij}$ when unpacking/repacking $\boldsymbol{\varepsilon}' = \mathbf{R}\boldsymbol{\varepsilon}\mathbf{R}^T$):

1. Take a baseline mixed-mode analytical Williams field (`K_I`, `K_II`, `K_III`, `T_11` all nonzero) plus crack-face traction and thermal eigenstrain on both a straight front and a curved penny/elliptical front. Assert every baseline scalar (`j_mean`, `k_j`, `k_i`, `k_ii`, `k_iii`, `t_11`, `t_33`) is substantially nonzero before computing relative errors.
2. Apply at least 8 deterministic non-axis-aligned `SO(3)` rotations $\mathbf{R}$ (spanning all octants) combined with a large translation offset $\mathbf{d}$ (e.g., `[1.25e4, -2.5e4, 7.5e3]`) to:
   * Mesh node coordinates $\mathbf{X}' = \mathbf{R}\mathbf{X} + \mathbf{d}$
   * Crack-plane normal and advance hint $\mathbf{n}' = \mathbf{R}\mathbf{n}$, $\mathbf{a}' = \mathbf{R}\mathbf{a}$
   * Displacements $\mathbf{u}' = \mathbf{R}\mathbf{u}$
   * Cauchy stress $\boldsymbol{\sigma}' = \mathbf{R}\boldsymbol{\sigma}\mathbf{R}^T$ (re-packed into canonical Voigt6 `(xx, yy, zz, xy, xz, yz)`)
   * Deformation gradient $\mathbf{F}' = \mathbf{R}\mathbf{F}\mathbf{R}^T$ (if finite-strain or non-identity $\mathbf{F}$ is populated)
   * Thermal/initial eigenstrain tensors $\boldsymbol{\varepsilon}' = \mathbf{R}\boldsymbol{\varepsilon}\mathbf{R}^T$ (accounting for engineering shear factor 2)
   * Crack-face traction vectors $\mathbf{t}' = \mathbf{R}\mathbf{t}$
3. Match rotated vs. baseline stations **by `front_node` ID** (not vector index, in case global coordinate tie-breakers shift closed-loop ordering) and assert per-station `j_mean`, `k_j`, `k_i`, `k_ii`, `k_iii`, `t_11`, and `t_33` match within `rel_tol = 1e-11` (straight front) and `1e-10` (curved front curvature differentiation).
4. **Rigid-body displacement invariance:** Add constant $\mathbf{u}_0 = [100.0, -50.0, 25.0]$ to all nodal displacements; assert all outputs match baseline within `1e-11`.
5. **Scaling & sign homogeneity:** Scale $(\mathbf{u}, \boldsymbol{\sigma}, \boldsymbol{\varepsilon}, \mathbf{t})$ by $\lambda = 3.7$ and $\lambda = -1.0$; assert $K_I, K_{II}, K_{III}, T_{11}, T_{33}$ scale by $\lambda$ and $J$ scales by $\lambda^2$ within `1e-11`.

### 3.3 Mode Orthogonality & Energy Consistency (Discretization-Calibrated)

Use a **strictly crack-plane-symmetric** Hex20 mesh (matching `bm01a_code_verif.rs` ring range and density) and calibrate non-symmetry-protected tolerances to discretization/quadrature accuracy:

* Pure Mode I (`K_I = 1.0`, others `0.0`): assert `|k_ii| < 1e-10` (odd/even symmetry), `|k_iii| < 1e-10`, and `energy_consistency_rel_err` within `bm01a_code_verif.rs`'s calibrated tolerance (e.g., `< 1e-3` on coarse Hex20 or tighter on refined mesh).
* Pure Mode II (`K_II = 1.0`, others `0.0`): assert `|k_i| < 1e-10` (odd/even symmetry), `|k_iii| < 1e-10`, and `energy_consistency_rel_err` within calibrated tolerance.
* Pure Mode III (`K_III = 1.0`, others `0.0`): assert `|k_i| < 1e-10`, `|k_ii| < 1e-10`, and `energy_consistency_rel_err` within calibrated tolerance.
* Pure $T$-stress (`T_11 = 100.0`, `K = 0`): assert `|k_ii| < 1e-10`, `|k_iii| < 1e-10`, `t_11` recovers `100.0` within calibrated tolerance, and `|k_i|` satisfies a **discretization-realistic bound** (or shrinks monotonically under 2-mesh refinement, since $I(T_{11}, K_I^{\text{aux}})$ is even-in-$y$ and limited by Gauss quadrature of $r^{-1/2}$, not machine epsilon).

### 3.4 Optional Bounded Panic-Freedom Check (Kani)

Defer `#[cfg(kani)]` harnesses for index-heavy modules (`domain/rings.rs`, `domain/q_field.rs`, `interaction/face_i.rs::reorder_face_nodes_l603`) to a separate follow-up commit—do not block Stage 3.

### Stage 2 Verification Gate

```bash
cargo test -p fracture_engine --test invariants_audit --message-format=short
```

---

## 4. Stage 3 — CI-Matched Benchmark Sweep, `EGM.md` Sync & Baseline Freeze

### 4.1 Run Active + Ignored Suites (Matching `.github/workflows/ci-tier3-nightly.yml`)

```bash
# Tier 1–2 active suites + doctests (heavy FEA integration suites default to --release)
cargo test --locked --release --test layer1a_reuse_gate --message-format=short
cargo test -p fracture_engine --lib --locked --message-format=short
cargo test -p fracture_engine --release --locked --tests --message-format=short
cargo test -p fracture_engine --locked --doc --message-format=short

# Tier 3 ignored suites in --release (matching ci-tier3-nightly.yml, no duplicate runs)
cargo test --locked --test layer1a_reuse_gate bm00f --release --message-format=short -- --ignored --nocapture
cargo test -p fracture_engine --release --locked --test bm01_surface_crack --test bm01b_closed_loop --test bm05_residual --test bm06_epfm --message-format=short -- --ignored --nocapture

# Verify no other #[ignore]d tests were missed outside CI's explicit list
cargo nextest list -p fracture_engine --run-ignored only

# Generate V&V provenance report for the frozen baseline
cargo run -p fracture_engine --release --locked --example vv_report
```

If any test fails, classify per `DOC-06` §4.4:
1. **Analytical-snapshot failure (`bm01a`, `invariants_audit`)** $\rightarrow$ Bug is inside `WARP3D-RUST` (`fracture_engine`). Fix here before moving on.
2. **Coupled FEA failure (`bm01`–`bm06` while `invariants_audit` and `bm01a` pass)** $\rightarrow$ Inspect the cached `GaussPointSnapshot` from `fieldcraft-WARP3D`; if fields fail equilibrium or constitutive checks, log it as a `fieldcraft-WARP3D` issue.

### 4.2 Sync Local `EGM.md` Guards & Freeze Annotated Baseline Tag

1. Add concise invariant bullets across all five modified module `EGM.md` files:
   * `crates/fracture_engine/src/EGM.md`: final `FractureStepResult` finiteness check, `nan_propagating_max` in `driver.rs`, strict front eigenstrain lookup and centered quadratic tangents in `assemble.rs`.
   * `crates/fracture_engine/src/snapshot/EGM.md`: `DomainSubsetCache::populate` finiteness gate (`NonFiniteSnapshotField`), baseline `w_plastic_0` finiteness check, and overlapping section rejection in `FieldCraftContext::from_model_with_tractions`.
   * `crates/fracture_engine/src/domain/EGM.md`: `!det_j.is_finite() || det_j <= 0.0` Jacobian guards (volume/extrap/face), centered `(xyz[a] - xyz[0])` and `(u[a] - u[0])` in `extrap.rs`, and finite runtime `FaceTractionField` + centered tangents in `face_j.rs`.
   * `crates/fracture_engine/src/interaction/EGM.md`: `det_j.is_finite() && det_j > 0.0` (`m_integral.rs`), `area_jac.is_finite() && area_jac > 0.0` + finite runtime `FaceTractionField` + centered `(pg - p0)` tangents (`face_i.rs`).
   * `crates/fracture_engine/src/frame/EGM.md`: centered relative quadratic front tangents `(p1 - p0)`, `(p2 - p0)` across `front.rs`/`triad.rs`/`front_area.rs`/`curvature.rs`, and rationalized `compute_e33` with non-finite length rejection.
2. Verify clean workspace hygiene before tagging:
   * `git status --porcelain` is clean.
   * `Cargo.lock` and `.cargo/config.toml` are untouched.
3. Create an annotated baseline tag recording pass counts and Layer 1A pin:
   ```bash
   git tag -a fracture-engine-oracle-v1 -m "Verified fracture_engine baseline (fieldcraft-WARP3D pin 326ec9a6; Tier 1-3 + invariants_audit + vv_report green)"
   ```

---

## 5. Execution Checklist

* [x] **Pre-Edit Checks:** Inspect `GaussPointData` fields, `baseline.rs::validate_against_cache`, `face_j.rs`/`face_i.rs`/`front_area.rs` Jacobian checks, and `bm01a_code_verif.rs` tolerances
* [x] **Stage 1.1:** Add `NonFiniteSnapshotField`, `DomainSubsetCache::populate` finiteness gate, `driver.rs` `nan_propagating_max`, and final `FractureStepResult` finiteness assertion
* [x] **Stage 1.2:** Update `det_j <= 0.0` to `!det_j.is_finite() || det_j <= 0.0` in `j_integral.rs`, `m_integral.rs`, `extrap.rs` (plus surface/front audit)
* [x] **Stage 1.3:** Replace `.unwrap_or([0.0; 6])` with explicit error and harden `total_len` in `assemble.rs::compute_front_eigenstrain`
* [x] **Stage 1.4:** Reject distinct overlapping sections (keeping same-section duplicate element IDs safe) in `snapshot/fieldcraft.rs::from_model_with_tractions`
* [x] **Stage 1 Tests & Gate:** Add direct unit tests for 1.2–1.4; pass `cargo check`, `cargo clippy -D warnings`, `--lib`, and `bm04`/`bm05`/`initial_stress_interaction` (committed in `0e80712`)
* [x] **Stage 2:** Add `tests/invariants_audit.rs` (exact-field `NaN`/`Inf` matrix, `SE(3)` invariance + rigid-displacement + scaling homogeneity, calibrated mode orthogonality + standalone `K_I`/`K_II`/`K_III` recovery within `5e-4`) and pass (also fixed large-offset cancellation in `compute_e33`, quadratic front derivatives, `extrap.rs` `(xyz[a]-xyz[0])` Jacobian and `(u[a]-u[0])` `grad_u` centering, and surface-face tangents in `face_j.rs`/`face_i.rs`; committed in `7c4a910`; updated `initial_stress_interaction.rs` to norm-scaled equivalence bounds in `8ac72fd`)
* [x] **Stage 3.1:** Run Tier 1–2 active suites, CI-matched `--release --locked` Tier 3 ignored suites (including `bm00f`), check `nextest list --run-ignored only` (11+1, zero missed), and run `--example vv_report` (37 meshes, 43 WARP3D goldens)
* [x] **Stage 3.2:** Sync all 5 `EGM.md` files, clean up 6 scratch files, verify clean tree / untouched `Cargo.lock`, and create annotated tag `fracture-engine-oracle-v1`