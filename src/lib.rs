//! # spectral-deadband
//!
//! A deadband built from the largest gap between consecutive eigenvalues,
//! coupled-oscillator spins with a real (falsifiable) energy invariant,
//! a cross-scale ratio measure, and settling dials.
//! Pure Rust, zero dependencies.
//!
//! Honest scope, up front: the largest-consecutive-gap used here is not
//! the standard spectral gap (λ₂ − λ₁); a settled dial bank is not an
//! eigenvector solver; and the cross-scale ratio does not converge to
//! the golden ratio. The README's audit section gives the measurements
//! behind each of those statements.

#![warn(missing_docs)]
// Matrix kernels index two-dimensional Vec<Vec<f64>> structures by row and
// column throughout; iterator rewrites would obscure the indexing maths.
#![allow(clippy::needless_range_loop)]

/// Deadband: a region of inaction from an eigenvalue gap.
pub mod deadband;
/// AnalogDial: dials that settle toward a setpoint.
pub mod dial;
/// FractalScale: a ratio measured across graph scales.
pub mod fractal;
/// Spin: rotation, and coupled oscillators with a Hamiltonian.
pub mod spin;

pub use deadband::{spectral_deadband, Action, Deadband};
pub use dial::{AnalogDial, DialBank};
pub use fractal::{complete_graph, fibonacci_graph, FractalScale};
pub use spin::{Spin, SpinSystem};
