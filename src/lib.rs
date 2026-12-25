//! Time-domain back-projection for NISAR L-band SAR data.
//!
//! The *reference* implementation is a point-target simulator ([`sim`]) and a CPU
//! back-projector ([`bp_cpu`]), both computing geometry and phase in `f64`. The
//! Vulkan back-projector ([`bp_vulkan`]) computes in `f32` and is checked against it.
//!
//! The back-projectors take range-compressed pulses
//! ([`data::RangeCompressedData`]). [`sim`] simulates these directly. They can also
//! be made from raw chirp echoes: [`raw_sim`] simulates those and [`rangecomp`]
//! compresses them. [`analysis`] measures the focused point target.
//!
//! By default simulators and back-projectors are stop-and-go, every pulse
//! contributes to every pixel, and the images are not normalised.
//! [`geometry::Timing`] and [`aperture::BackprojectionConfig`] change that.
//!
//! Real data go through `focus`, with the feature
//! `hdf5`. What they need besides is in [`ancillary`] (orbit, attitude and calibration
//! files), `pointing` (where the beam looks), `antenna` (its elevation pattern) and
//! [`rfi`] (interference); [`ionosphere`] has the delay by free electrons. [`reflectors`]
//! checks positions against surveys.
//!
//! Simplifications in the simulators: the antenna looks where the velocity says; the
//! range band is centred on zero frequency. Range compression discards the lags at which
//! the pulse only partly overlaps the receive window.
//!
//! # Conventions
//!
//! - Units are SI; positions are Cartesian metres in one common,
//!   Earth-fixed frame.
//! - Ranges are one-way distances. An echo from range `R` carries the phase
//!   `exp(-j 4π R / λ)`; focusing multiplies by `exp(+j 4π R / λ)`.
//! - Images are row-major, `[along-track][cross-track]`.

pub mod analysis;
pub mod ancillary;
#[cfg(feature = "hdf5")]
pub mod antenna;
pub mod aperture;
pub mod bp_cpu;
pub mod bp_vulkan;
pub mod compare;
pub mod data;
pub mod dem;
#[cfg(feature = "hdf5")]
pub mod focus;
pub mod geolocation;
pub mod geometry;
pub mod grid;
pub mod image;
pub mod insar;
pub mod interp;
pub mod ionosphere;
#[cfg(feature = "hdf5")]
pub mod l0b;
pub mod maps;
pub mod math;
pub mod orbit;
pub mod params;
#[cfg(feature = "hdf5")]
pub mod pointing;
pub mod product;
pub mod profile;
pub mod rangecomp;
pub mod raw_sim;
pub mod reflectors;
pub mod regrid;
pub mod repeat;
pub mod rfi;
#[cfg(feature = "hdf5")]
pub mod rslc;
pub mod sbas;
pub mod scene;
pub mod sim;
#[cfg(feature = "hdf5")]
pub mod survey;
pub mod tides;
pub mod tiling;
pub mod unwrap;
pub mod utc;
pub mod vulkan;
