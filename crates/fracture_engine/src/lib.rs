//! Stateless 3D fracture mechanics post-processor (`crates/fracture_engine`).
//!
//! Consumes converged finite-element fields from Layer 1A (`fieldcraft-WARP3D`)
//! exclusively through the read-only [`fem::snapshot::GaussPointSnapshot`] trait
//! and produces deterministic, versioned fracture-mechanics results for Layer 2.

#![forbid(unsafe_code)]
#![deny(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::unimplemented,
    clippy::todo,
    clippy::unreachable
)]

pub mod snapshot;
pub mod frame;
pub mod domain;
pub mod interaction;
pub mod result;
pub mod driver;
pub mod error;
mod assemble;

pub use driver::{DomainConfig, PreparedDomain, ResidualFormulation};
pub use frame::{
    AdvanceHint, CrackFront, CurvatureFit, CurvatureMode, DEFAULT_BOX_TOL_RELAT, FrontOrder,
    LocalTriad, SymmetryPlane,
};
pub use domain::{FrontQOrder, PointwiseStyle, QProfile};
pub use result::{
    DiagnosticThresholds, DomainDiagnostics, FractureStepResult, InteractionOutcome,
    InteractionRingTerms, InteractionStationResult, KinematicsMode, PlaneConstraint,
    RESULT_SCHEMA_VERSION, RingJTerms, StationResult, StepMetadata,
};
pub use snapshot::{
    AnalyticalSnapshot, CrackFaceLoad, CrackFaceTractionSet, DomainSubsetCache, ElementEntry,
    FaceLoadKinematics, FaceTractionField, FieldCraftContext, FractureContext,
    InitialStateBaseline, LoadSchedule, TractionSpec, apply_consistent_face_tractions,
};
pub use error::{FiniteStrainConflict, FractureError, MechanicalOnlyDiagnostic, MechanicalOnlyReason, Result};
