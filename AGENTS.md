# Fracture-Mechanics-in-Rust — Workspace Agent Rules

## 1. Architecture & Scope Invariants (DOC-02)
- **Reuse Layer 1A — NEVER rewrite core 3D FEA from WARP3D Fortran:** Depend on `fieldcraft-WARP3D` (`feat/layer1a-fracture-patches`, commit `326ec9a6`) crates (`crates/fem`, `crates/solver`, `crates/model`) for Hex8/Hex20, mixed pressure-displacement (`hybrid.rs`), small/finite-strain J2 plasticity (`plasticity.rs`, `elastoplastic.rs`), thermal loads, follower pressure, and sparse Cholesky/LDLT Newton-Raphson.
- **Limit Layer 1A edits to 3 surgical patches only:** (1) Reference-volume mechanical stress-work density `W_mech,0 = W_e,0 + W_p,0` per unit reference volume `dV_0` (persisted in `elastoplastic.rs` history + closed-form `W_e,0`), (2) nonlinear Step-0 self-equilibrating `initial_stress` and incompatible `eigenstrain`, and (3) a lazy, read-only `GaussPointSnapshot` post-processing trait (`F`, `sigma`, `W_mech,0`, `eps_th`, `eps_0`, `u`).
- **Focus net-new porting strictly on:**
  - `crates/fracture_engine`: 11 WARP3D `di*` domain & interaction integral Fortran files (`didriv.f`..`dicmj.f`).
  - `crates/ffs_part9`: Rust-native API 579-1 / ASME FFS-1 Part 9 Level 3 Option 1/2/3 FAD, Annex 9H constraint (`T_11`/`Q`), and ductile tearing stability.

## 2. Build, Cache & WSL 2 Hygiene (Slot 5)
- `.cargo/config.toml` enforces `target-dir = ~/.cache/cargo-targets/slot-5`, `rustc-wrapper = "sccache"`, `incremental = false`, and `jobs = 8`.
- NEVER unset `RUSTC_WRAPPER`, set `CARGO_INCREMENTAL=1`, pass ad-hoc `--target-dir`, or compile full FieldCraft GUI/WASM targets.
- Always run headless crate-scoped commands with concise diagnostics:
  - `cargo check -p <crate> --message-format=short`
  - `cargo test -p <crate> --lib --message-format=short`
  - `cargo test --test layer1a_reuse_gate --message-format=short`

## 3. Verification-First Workflow (DOC-06)
- Complete and pass the Layer 1A reuse gate (`BM-00a`..`BM-00i`) before porting `fracture_engine`.
- Start every non-trivial module port with `/plan`, then verify against Tier 1 tests (< 30s) before moving to the next file.
- Report discrepancies candidly; never loosen DOC-06 tolerances to make a test pass.

## 4. Reference Doc Pointers (Read On Demand Only)
- Master Spec (DOC-01): @Docs/Doc01_ffs_level3_warp3d_to_rust_spec.md
- Gap Analysis (DOC-02): @Docs/gap_analysis_doc02.md
- Benchmark Plan (DOC-06): @Docs/benchmark_verification_plan_doc06.md

## 5. Reference local repositories (Read On Demand Only, if checked out as siblings)
- FieldCraft (`fieldcraft-WARP3D`): `../fieldcraft-WARP3D`
- WARP3D 18.5.0 distribution: `../WARP3D/warp3d_distribution_18.5_5120`
