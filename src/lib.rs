//! Time-domain back-projection for NISAR L-band SAR data.
//!
//! This crate currently holds the *reference* implementation: a point-target
//! simulator ([`sim`]) and a CPU back-projector ([`bp_cpu`]), both computing
//! geometry and phase in `f64`. Later (GPU, `f32`) stages are checked against it.
//!
//! # Conventions
//!
//! - Units are SI; positions are Cartesian metres in one common,
//!   Earth-fixed frame.
//! - Ranges are one-way distances. An echo from range `R` carries the phase
//!   `exp(-j 4π R / λ)`; focusing multiplies by `exp(+j 4π R / λ)`.
//! - Images are row-major, `[along-track][cross-track]`.

pub mod analysis;
pub mod bp_cpu;
pub mod data;
pub mod geometry;
pub mod grid;
pub mod image;
pub mod interp;
#[cfg(feature = "hdf5")]
pub mod l0b;
pub mod math;
pub mod orbit;
pub mod params;
pub mod rangecomp;
pub mod raw_sim;
pub mod scene;
pub mod sim;
pub mod utc;
