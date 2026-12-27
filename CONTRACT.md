# CONTRACT — spectral-deadband

A deadband built from the largest gap between consecutive eigenvalues, plus
coupled-oscillator spins, a cross-scale ratio measure, and settling dials.
Zero dependencies. It is a small modelling library, not an eigensolver.

## Example (identical code in `examples/contract_example.rs`, compile-verified)

```rust
use spectral_deadband::{spectral_deadband, Action};

let db = spectral_deadband(&[1.0, 2.0, 3.0, 7.0, 8.0]);
assert!((db.center() - 5.0).abs() < 1e-10 && (db.width() - 4.0).abs() < 1e-10);
assert_eq!(db.evaluate(5.0), None);
assert_eq!(db.evaluate(8.0), Some(Action::Cool));
```

## Public signatures (extracted from `src/`, verbatim names and types)

- `Deadband { pub lower: f64, pub upper: f64, pub gravity: f64 }`
  - `Deadband::new(center: f64, width: f64) -> Deadband`
  - `with_gravity(self, gravity: f64) -> Deadband`
  - `contains(&self, value: f64) -> bool` · `width(&self) -> f64` · `center(&self) -> f64`
  - `deadband_ratio(&self, range: f64) -> f64` · `evaluate(&self, value: f64) -> Option<Action>`
- `enum Action { Heat, Cool, Off }` (`Off` is never returned by `evaluate`)
- `spectral_deadband(eigenvalues: &[f64]) -> Deadband`
- `Spin { pub angle: f64, pub angular_velocity: f64, pub radius: f64 }`
  - `Spin::from_eigenvalue(lambda: f64) -> Spin` · `Spin::new(angle: f64, angular_velocity: f64, radius: f64) -> Spin`
  - `advance(&self, dt: f64) -> Spin` · `period(&self) -> f64` · `conservation_error(&self, other: &Spin) -> f64`
  - `energy(&self) -> f64` · `x(&self) -> f64` · `y(&self) -> f64`
- `SpinSystem { pub spins: Vec<Spin>, pub coupling: Vec<Vec<f64>> }`
  - `SpinSystem::from_graph(adj: &[Vec<f64>]) -> SpinSystem` · `SpinSystem::new(spins: Vec<Spin>, coupling: Vec<Vec<f64>>) -> SpinSystem`
  - `kinetic_energy(&self) -> f64` · `potential_energy(&self) -> f64` · `total_energy(&self) -> f64`
  - `advance(&mut self, dt: f64)` · `energy_drift(&self, initial_energy: f64) -> f64`
- `FractalScale { pub cr: Vec<f64>, pub scales: Vec<usize> }`
  - `FractalScale::measure(adj: &[Vec<f64>], levels: usize) -> FractalScale`
  - `is_self_similar(&self, tolerance: f64) -> bool`
  - `FractalScale::inflate(adj: &[Vec<f64>]) -> Vec<Vec<f64>>`
  - `FractalScale::roughness(adj: &[Vec<f64>], subgraph_size: usize) -> f64`
  - `golden_deviation(&self) -> f64`
- `complete_graph(n: usize) -> Vec<Vec<f64>>` · `fibonacci_graph(n: usize) -> Vec<Vec<f64>>`
- `AnalogDial { pub position: f64, pub setpoint: f64, pub deadband: f64, pub gravity: f64, pub friction: f64 }`
  - `AnalogDial::new(setpoint: f64, deadband: f64, gravity: f64) -> AnalogDial`
  - `at_position(self, pos: f64) -> AnalogDial` · `with_friction(self, friction: f64) -> AnalogDial`
  - `settle(&mut self, dt: f64)` · `is_settled(&self) -> bool` · `error(&self) -> f64`
- `DialBank { pub dials: Vec<AnalogDial>, pub coupling: Vec<Vec<f64>> }`
  - `DialBank::new(setpoint: f64, deadband: f64, gravity: f64, coupling: Vec<Vec<f64>>) -> DialBank`
  - `settle_all(&mut self, dt: f64, iterations: usize) -> Vec<f64>`
  - `eigenvalue_estimate(&self) -> f64` · `eigen_residual(&self) -> f64` · `all_settled(&self) -> bool`

## Refusals / errors

There is no error or refusal enum. Behaviour on edge inputs, exactly:
`spectral_deadband` with fewer than 2 eigenvalues returns a zero-width
deadband at 0. `evaluate` returns `None` inside the band (inclusive edges).
`Spin::from_eigenvalue(λ ≤ 0)` gives ω = 0 and `period()` returns ∞.
`deadband_ratio(0)` returns 0. Matrix inputs are `Vec<Vec<f64>>`; ragged
rows are tolerated where the code indexes defensively (coupling lookups)
and can panic where it does not (QR internals on inconsistent shapes) —
pass square matrices.

## Invariants guaranteed (each pinned by a test that can fail)

- `spectral_deadband` returns the largest consecutive gap of the sorted
  input: width = that gap, center = its midpoint, band edges = the two
  eigenvalues flanking the gap.
- `SpinSystem::advance` (velocity Verlet) keeps total Hamiltonian energy
  drift < 1e-3 over 1000 steps of dt = 0.001 on the test system while
  velocities change by > 0.01 — and explicit Euler on the same system
  drifts > 10× more (falsifiability control test).
- For a complete graph K_n, `FractalScale` CR = 1 exactly (theorem:
  λ_max = n−1, Σdeg = n(n−1)).
- A settled `DialBank` has every dial within its deadband of the shared
  setpoint. No eigenvector invariant is claimed: check `eigen_residual()`.

## When NOT to use

Need real eigenvalues/eigenvectors? Use `nalgebra` or `faer` — this
crate's QR iteration is naive and its dial bank is not an eigensolver.
Need the standard spectral gap (λ₂ − λ₁ of a Laplacian)? Compute it with
those crates; this crate's largest-consecutive-gap is a different quantity.
