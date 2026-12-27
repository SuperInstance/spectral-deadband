# spectral-deadband

**Thesis:** the largest gap between consecutive eigenvalues of a system can be used, by definition, as a deadband — an interval inside which a controller takes no action — and the small dynamical systems built around that definition (coupled spins, settling dials, a cross-scale ratio) are worth having only with their claims stated at exactly the strength the code and measurements support.

Pure Rust, zero dependencies.

```toml
[dependencies]
spectral-deadband = "0.2"
```

## Why it exists

Question: *given a spectrum, where is the natural place to do nothing?*

A thermostat does not switch at exactly its setpoint; it switches below
one edge and above another, and between the edges it does nothing. Given
a sorted list of eigenvalues, the widest empty interval between
neighbours is a candidate for that band: modes below it and above it are
separated by the largest measured gap in the spectrum.

What this crate deliberately is **not**:

- It is **not an eigensolver.** It contains one naive QR iteration
  (100 fixed iterations, no shifts, no deflation) used to seed spins
  from a graph. For eigenvalues you can rely on, use `nalgebra` or `faer`.
- Its deadband is **not the standard spectral gap** (see Theory).
- A settled dial bank is **not an eigenvector computation** (see the
  audit section — that claim was made in 0.1.0 and is withdrawn).

Prior-art check, dated: on 2026-12-27 the crates.io registry returned
404 for the exact name `spectral-deadband`; neighbouring fleet crates
`deadband-filter` (signal deadbands) and `certified-spectral-gap`
(standard-gap certificates) cover the adjacent problems named in
*Not this? Look next* below.

## Theory

Definitions first. All quantities are `f64`; matrices are
`Vec<Vec<f64>>` adjacency matrices, assumed square.

**Definition 1 (this crate's deadband).** Let λ₁ ≤ … ≤ λₙ be sorted
eigenvalues, n ≥ 2. Let g = maxᵢ (λᵢ₊₁ − λᵢ), attained at index k.
The *spectral deadband* is the interval [λₖ, λₖ₊₁], with center
(λₖ + λₖ₊₁)/2, width g, and `gravity` (λₖ + λₖ₊₁ magnitudes averaged:
(|λₖ| + |λₖ₊₁|)/2). `spectral_deadband(&[f64]) -> Deadband` computes
exactly this; with fewer than 2 eigenvalues it returns a zero-width
band at 0. `Deadband::evaluate(v)` returns `None` inside the band
(edges inclusive), `Some(Action::Heat)` below it, `Some(Action::Cool)`
above it.

**Terminology warning.** The *standard* spectral gap of a graph
Laplacian is λ₂ − λ₁. Definition 1 coincides with it only when the
largest consecutive gap happens to be the first one. This crate keeps
its own definition because a controller cares about the widest empty
interval anywhere in the spectrum; it does not rename the standard
quantity, and no theorem about λ₂ − λ₁ is claimed or implied.

**Definition 2 (spin).** A `Spin` maps an eigenvalue λ to angular
frequency ω = √λ (ω = 0 for λ ≤ 0), period T = 2π/ω. A single spin's
`advance(dt)` rotates its angle by ω·dt and copies radius and ω
unchanged. Radius preservation for a single spin is therefore true
*by construction* — a definition, not a conservation law.

**Theorem 1 (coupled-spin energy, the real invariant).** Let
`SpinSystem` have spins (θᵢ, ωᵢ, rᵢ) and coupling C. Define

```text
H = Σᵢ ½ rᵢ² ωᵢ²  +  Σ_{i<j} Cᵢⱼ rᵢ rⱼ (1 − cos(θⱼ − θᵢ))
```

Then H is the Hamiltonian of the equations
dθᵢ/dt = ωᵢ, dωᵢ/dt = Σⱼ Cᵢⱼ (rⱼ/rᵢ) sin(θⱼ − θᵢ),
and `SpinSystem::advance` integrates them with velocity Verlet, a
symplectic integrator: H is *not* exactly conserved, but its error is
bounded and non-secular for stable dt (standard result; Verlet 1967).
Kinetic energy alone is not conserved — it exchanges with the coupling
potential. This theorem is pinned by tests that can fail, including a
control test showing explicit Euler on the same equations drifts
> 10× more (see Worked examples). In 0.1.0 the corresponding test was
vacuous: velocities and radii were never mutated, so drift was exactly
0 for any coupling. That is the defect 0.2.0 fixes.

**Definition 3 (cross-scale ratio).** For an adjacency matrix A with n
nodes, CR(A) = λ_max(A) · n / Σ(degrees), with λ_max estimated by 100
steps of power iteration. `FractalScale::measure` computes CR on
leading principal subgraphs of increasing size. (0.1.0's documentation
described CR as Σ(eigenvalues)/Σ(degrees); the code never computed
that. The formula above is the one the code implements.)

**Theorem 2 (complete graphs).** For the complete graph K_n,
CR = 1 exactly. *Proof:* λ_max(K_n) = n − 1 and Σ(degrees) = n(n−1),
so CR = (n−1)·n / (n(n−1)) = 1. ∎ Pinned by test for n ∈ {3, 5, 10}
and measured for n = 20 (Worked examples).

**No golden-ratio theorem.** 0.1.0 suggested repeated subdivision
("inflation") drives CR toward 1/φ ≈ 0.618. Measured in 0.2.0, the
opposite happens for K₃ (Worked examples). The claim is withdrawn;
`golden_deviation()` remains only as a measuring function, and a
regression test asserts the deviation does *not* shrink under
inflation of K₃.

**Definition 4 (dial).** An `AnalogDial` is a constant-force
integrator: outside its deadband it accelerates toward its setpoint
at rate `gravity`, with velocity damped by factor (1 − friction·dt)
per step; inside the deadband its velocity halves per step and it
creeps to a stop. A dial therefore settles inside its deadband and
no further — the deadband is its precision floor.

**Dial banks and eigenvectors — the checkable version.** A `DialBank`
gives every dial the *same* setpoint (0.1.0 secretly gave each dial a
different setpoint; fixed in 0.2.0), so a settled bank is a
near-constant vector x. `eigenvalue_estimate()` returns the Rayleigh
quotient (xᵀAx)/(xᵀx) of the coupling matrix. That quotient is an
eigenvalue of A with eigenvector x **if and only if** the residual
‖Ax − λx‖ is ~0, which `eigen_residual()` computes. A near-constant x
is an eigenvector exactly when the all-ones vector is one — true for
regular graphs (e.g. K₃, identity), false for the path graph P₃.
Settling is consensus, not eigensolving.

## Worked examples

All numbers below were measured on the ProArt WSL seat
(cargo 1.99.1, `cargo test` / `cargo run --release --example`,
2026-12-27) and are pinned by the test suite or by
`examples/basic.rs`, which asserts them.

**Deadband, by hand.** `spectral_deadband(&[1.0, 2.0, 3.0, 7.0, 8.0])`:
gaps are 1, 1, 4, 1, so the band is [3, 7], center 5.0, width 4.0,
gravity (|3| + |7|)/2 = 5.0. `evaluate(2.0) = Some(Heat)`,
`evaluate(5.0) = None`, `evaluate(8.0) = Some(Cool)`.

**Energy, measured.** Test system: spins (θ, ω) = (0, 2), (1, 3),
(2, 1), all r = 1, path coupling 0.5. H₀ = 7.459698. After 1000
velocity-Verlet steps of dt = 0.001:

- total-energy drift = **8.9 × 10⁻⁸**
- kinetic energy moved 7.000 → 6.750 (real exchange with potential)
- largest velocity change max Δω = **0.483** (coupling genuinely acts)
- over 100 000 steps, max sampled drift = **1.7 × 10⁻⁷** (bounded,
  non-secular, as Theorem 1 requires)

For contrast, the 0.1.0 code on the same protocol reported drift
exactly 0.0 with Δω = 0 — the signature of a test that cannot fail.

**CR, measured.** Complete graphs: CR = 1.000000 for n = 3, 5, 10, 20
(Theorem 2). Fibonacci graph (n = 8) at scales 2, 4, 6, 8:
CR = 1.000, 1.134, 1.458, 1.846 — *not* self-similar; CR is a
measurement that varies by graph and scale, not a constant of nature.
Inflation of K₃ (one midpoint node per edge, weights w·φ and w/φ):
CR = 1.000 → 1.086 → 1.530 → 2.214 at n = 3 → 6 → 12 → 24, so the
deviation from 1/φ *grows*: 0.382 → 0.468 → 0.912 → 1.596.

**Dials, measured.** A single dial (setpoint 5, deadband 0.1,
gravity 2, friction 0.3) starting at 10 settles to 5.050 after 5000
steps of dt = 0.01 — inside the band, not at the setpoint; the band
is the precision. Dial banks (setpoint 5, deadband 0.5, 10 000 steps):

| coupling | Rayleigh quotient | residual ‖Ax − λx‖ | verdict |
|---|---|---|---|
| path P₃ | 1.334 | 4.466 | not an eigenvalue of P₃ (true: −√2, 0, √2) |
| complete K₃ | 2.000 | 0.048 | λ = 2, all-ones eigenvector ✓ |
| identity I₂ | 1.000 | 0.000 | λ = 1 ✓ |

## API guide

Install as above. Full verbatim signatures, edge behaviour, and the
refusal list are in `CONTRACT.md`. Summary by module:

- `deadband` — `Deadband::new(center, width)`, `contains`,
  `evaluate -> Option<Action>`, `spectral_deadband(&[f64]) -> Deadband`.
  O(n log n) (the sort). No panics, no errors; < 2 eigenvalues → zero band.
- `spin` — `Spin::from_eigenvalue`, `SpinSystem::from_graph` (naive QR,
  O(100 · n³)), `SpinSystem::advance(dt)` (velocity Verlet, O(n²)),
  `kinetic_energy` / `potential_energy` / `total_energy` / `energy_drift`.
- `fractal` — `FractalScale::measure(adj, levels)`, `is_self_similar(tol)`,
  `inflate(adj) -> Vec<Vec<f64>>` (n + E nodes out), `roughness`,
  `golden_deviation`; graph builders `complete_graph`, `fibonacci_graph`.
- `dial` — `AnalogDial::settle(dt)`, `is_settled`, `error`;
  `DialBank::settle_all(dt, iterations) -> Vec<f64>`,
  `eigenvalue_estimate`, `eigen_residual`, `all_settled`.
  `settle_all` applies coupling as a setpoint shift scaled by 0.1 —
  a heuristic constant, named here because it is one.

## Claims audit (0.1.0 → 0.2.0)

The process record, because the corrections are part of the deliverable:

1. **"Symplectic structure keeps total energy drift below 1e-6" —
   vacuous.** In 0.1.0, `SpinSystem::advance` computed a coupling
   torque, used it for one step's angle update, and never wrote it
   back; radii were never touched. `total_energy()` was therefore
   identical at every step for any input (measured drift exactly 0.0,
   Δω = 0 over 1000 steps). *Fix:* the system is now the Hamiltonian
   system of Theorem 1, integrated with velocity Verlet;
   `total_energy()` includes the coupling potential, and the test
   suite asserts both the drift bound and that velocities and kinetic
   energy actually change, plus an Euler control that must drift
   > 10× more.
2. **"CR is self-similar; inflation drives CR toward 1/φ" — unproven,
   and false as stated.** Self-similarity held only trivially for
   complete graphs (CR ≡ 1, Theorem 2) and failed for the Fibonacci
   graph (1.000 → 1.846). Inflation moves CR away from 1/φ on K₃.
   *Fix:* both claims withdrawn in prose, in code docs, and pinned as
   withdrawn by regression tests. Two code bugs found along the way:
   the CR docstring named a formula the code never computed, and
   `inflate` reused one midpoint node for every edge of a node
   (now: one midpoint per edge, n + E nodes).
3. **"Settled dial positions approximate the eigenvector" — unproven,
   and false in general.** 0.1.0's only test asserted the estimate was
   finite; worse, each dial had a different hidden setpoint, so a
   "settled" bank held positions 6, 7, 8 for a bank nominally targeting
   5 (Rayleigh quotient 1.315, residual 6.01 on P₃). *Fix:* one shared
   setpoint, `eigen_residual()` added, claim replaced by the
   checkable if-and-only-if statement in Theory, with P₃ as the
   counterexample pinned by test.

Also corrected: the headline "deadband IS the spectral gap" is now
stated as Definition 1 with the standard-gap distinction explicit.

## Honest limitations

- **Not an eigensolver.** QR iteration is naive (100 fixed iterations,
  no shifting/deflation); eigenvalue *ordering* out of `from_graph`
  is not guaranteed sorted, and accuracy degrades for larger or
  ill-conditioned Laplacians. Use `nalgebra`/`faer` for production work.
- **CR's λ_max is a power-iteration estimate** (100 iterations);
  graphs whose top two eigenvalues are close converge slowly, so CR
  inherits that error. CR values are measurements, not certificates.
- **Dial precision is the deadband.** Settling stops inside the band;
  tightening the band or raising gravity trades against settling time
  and stability. The 0.1 coupling scale in `settle_all` and the 0.5
  velocity halving inside the band are heuristics, not derived constants.
- **Friction is a constant.** No stick-slip, temperature, or ageing
  model; this is a model of a dial, not a dial.
- **f64 throughout, dense `Vec<Vec<f64>>` matrices.** No sparse path,
  no `no_std`, no streaming. Ragged matrix rows can panic in the QR
  internals — pass square matrices (see CONTRACT.md).
- **Verlet stability is the caller's problem.** Too-large dt makes
  the energy drift grow; the drift is measurable via `energy_drift`,
  and measuring it is the intended workflow.

## Interconnections

Inputs are spectra (`&[f64]`) and adjacency matrices
(`&[Vec<f64>]`); outputs are a `Deadband`, spin states, CR vectors,
and dial positions — all plain data, composable with any controller
or integrator that consumes them.

## Not this? Look next

- **You need the standard spectral gap λ₂ − λ₁, or a certificate for
  it** — use `certified-spectral-gap`, not this crate: this crate's
  largest-consecutive-gap is a different quantity (Theory).
- **You need a deadband on a signal** (hysteresis filtering of a time
  series) — use `deadband-filter`: it filters samples; this crate
  builds a band from a spectrum and never sees your signal.
- **You need accurate eigenvalues/eigenvectors of a real matrix** —
  use `nalgebra` or `faer`: this crate's QR is a teaching-grade
  seed for spins, and its dial bank is a consensus system, not a solver.

## Goes with

- Upstream: any eigensolver (`nalgebra`, `faer`) producing a
  `Vec<f64>` spectrum → `spectral_deadband(&spectrum)` → `Deadband`.
- Recipe: graph adjacency `Vec<Vec<f64>>` → `SpinSystem::from_graph`
  → `advance(dt)` in a control loop, with `energy_drift(e0)` logged
  as the integration health signal → dials or actuators driven from
  spin phases.
- Recipe: adjacency → `FractalScale::measure(&adj, levels)` → the
  `cr: Vec<f64>` / `scales: Vec<usize>` pair is the handoff format
  for scale-analysis consumers.
- Downstream: a `Deadband` is the gate a thermostat/PID-style
  controller consults per sample via `evaluate(value) -> Option<Action>`.

## Help improve / expand

Each item is sized for one small agent in one sitting:

1. **Sorted-eigenvalue guarantee for `from_graph`.** File:
   `src/spin.rs`, `graph_eigenvalues`. Sort the returned diagonal
   before constructing spins. Done when: a test on the P₃ Laplacian
   asserts the known spectrum {0, 1, 3} to 1e-6 in sorted order.
2. **A `try_` constructor for square-matrix inputs.** Files:
   `src/spin.rs`, `src/fractal.rs`. Return a named error on ragged
   input instead of risking a QR panic. Done when: CONTRACT.md's
   refusal list names the variant and a test feeds a ragged matrix.
3. **CR error bound.** File: `src/fractal.rs`, `compute_cr`. Track
   the power-iteration residual and expose it next to CR. Done when:
   `examples/basic.rs` prints the residual for K₁₀ and the
   Fibonacci graph, and the README table gains the column.

## References

- Chung, F. R. K., *Spectral Graph Theory*, AMS, 1997 — the standard
  spectral gap λ₂ − λ₁ this crate distinguishes its definition from.
- Verlet, L., "Computer 'experiments' on classical fluids", *Physical
  Review* 159, 1967 — the symplectic integrator of Theorem 1.
- Golub, G. H. & Van Loan, C. F., *Matrix Computations*, 4th ed.,
  Johns Hopkins, 2013 — Rayleigh quotient and residual, QR iteration.
- Strogatz, S. H., "From Kuramoto to Crawford", *Physica D* 143,
  2000 — coupled phase oscillators, the family `SpinSystem` belongs to.

## License

MIT

Part of the [SuperInstance OpenConstruct](https://github.com/SuperInstance/OpenConstruct) ecosystem.
