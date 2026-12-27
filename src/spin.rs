//! Module 2: Spin — time abstracted as rotation, with an honest energy.
//!
//! A single [`Spin`] rotates at fixed angular velocity; its radius is
//! preserved *by construction* (the field is copied, never integrated),
//! which is a definition, not a conservation law.
//!
//! [`SpinSystem`] is different: it is a system of coupled oscillators with
//! Hamiltonian
//!
//! ```text
//! H = Σ_i ½ r_i² ω_i²  +  Σ_{i<j} C_ij r_i r_j (1 − cos(θ_j − θ_i))
//!     └─ kinetic ──┘      └────── coupling potential ──────┘
//! ```
//!
//! integrated with velocity Verlet (leapfrog), a symplectic integrator.
//! Kinetic and potential energy genuinely exchange — angular velocities
//! and phase differences both change — and the *total* H is the quantity
//! that stays approximately constant, with bounded, non-secular drift.
//! That statement can fail, and the test suite checks that a non-symplectic
//! explicit-Euler integration of the same equations drifts far more.

/// A single spin: eigenvalue λ maps to angular frequency ω = √λ.
#[derive(Debug, Clone, Copy)]
pub struct Spin {
    /// Current phase angle (radians). Time abstracted as distance.
    pub angle: f64,
    /// Angular frequency ω = √λ.
    pub angular_velocity: f64,
    /// Amplitude. Preserved under rotation by construction.
    pub radius: f64,
}

impl Spin {
    /// Create a Spin from an eigenvalue λ. Angular velocity ω = √λ, period T = 2π/ω.
    /// Non-positive λ maps to ω = 0.
    pub fn from_eigenvalue(lambda: f64) -> Self {
        let omega = if lambda > 0.0 { lambda.sqrt() } else { 0.0 };
        Spin {
            angle: 0.0,
            angular_velocity: omega,
            radius: 1.0,
        }
    }

    /// Create a spin with explicit parameters.
    pub fn new(angle: f64, angular_velocity: f64, radius: f64) -> Self {
        Spin {
            angle,
            angular_velocity,
            radius,
        }
    }

    /// Advance by dt: rotate the angle by ω·dt. Radius and ω are copied
    /// unchanged — preservation here is by construction, not a theorem.
    pub fn advance(&self, dt: f64) -> Spin {
        Spin {
            angle: self.angle + self.angular_velocity * dt,
            angular_velocity: self.angular_velocity,
            radius: self.radius,
        }
    }

    /// Period = 2π/ω; infinite when ω = 0.
    pub fn period(&self) -> f64 {
        if self.angular_velocity.abs() < 1e-15 {
            f64::INFINITY
        } else {
            2.0 * std::f64::consts::PI / self.angular_velocity
        }
    }

    /// Difference in radii between two spins.
    pub fn conservation_error(&self, other: &Spin) -> f64 {
        (self.radius - other.radius).abs()
    }

    /// Kinetic energy = ½r²ω².
    pub fn energy(&self) -> f64 {
        0.5 * self.radius * self.radius * self.angular_velocity * self.angular_velocity
    }

    /// Current x-position in phase space.
    pub fn x(&self) -> f64 {
        self.radius * self.angle.cos()
    }

    /// Current y-position in phase space.
    pub fn y(&self) -> f64 {
        self.radius * self.angle.sin()
    }
}

/// A system of coupled spins: coupled oscillators under the Hamiltonian
/// stated in the module docs, integrated with velocity Verlet.
#[derive(Debug, Clone)]
pub struct SpinSystem {
    /// The spins.
    pub spins: Vec<Spin>,
    /// Coupling matrix: coupling[i][j] = strength of interaction between spin i and j.
    /// Ragged rows are tolerated: missing entries count as 0.
    pub coupling: Vec<Vec<f64>>,
}

impl SpinSystem {
    /// Create a spin system from an adjacency/weight matrix.
    /// Each eigenvalue of the graph Laplacian → one Spin.
    /// Eigenvalues come from the naive QR iteration in this module
    /// (100 fixed iterations, no shifts); see the README limitations.
    pub fn from_graph(adj: &[Vec<f64>]) -> Self {
        let degree: Vec<f64> = adj.iter().map(|row| row.iter().sum()).collect();
        let eigenvalues = graph_eigenvalues(adj, &degree);
        let spins: Vec<Spin> = eigenvalues
            .iter()
            .map(|&ev| Spin::from_eigenvalue(ev))
            .collect();
        SpinSystem {
            spins,
            coupling: adj.to_vec(),
        }
    }

    /// Create from pre-computed spins and coupling.
    pub fn new(spins: Vec<Spin>, coupling: Vec<Vec<f64>>) -> Self {
        SpinSystem { spins, coupling }
    }

    /// Angular acceleration dω_i/dt from the coupling potential:
    /// Σ_j C_ij (r_j/r_i) sin(θ_j − θ_i). Zero when r_i = 0.
    fn angular_accelerations(&self) -> Vec<f64> {
        let n = self.spins.len();
        let mut acc = vec![0.0; n];
        for i in 0..n {
            if self.spins[i].radius.abs() < 1e-15 {
                continue;
            }
            for j in 0..n {
                if i != j && j < self.coupling[i].len() {
                    let phase_diff = self.spins[j].angle - self.spins[i].angle;
                    acc[i] += self.coupling[i][j]
                        * (self.spins[j].radius / self.spins[i].radius)
                        * phase_diff.sin();
                }
            }
        }
        acc
    }

    /// Kinetic energy: Σ ½ r_i² ω_i². This alone is *not* conserved.
    pub fn kinetic_energy(&self) -> f64 {
        self.spins.iter().map(|s| s.energy()).sum()
    }

    /// Coupling potential energy: Σ_{i<j} C_ij r_i r_j (1 − cos(θ_j − θ_i)).
    pub fn potential_energy(&self) -> f64 {
        let n = self.spins.len();
        let mut v = 0.0;
        for i in 0..n {
            for j in (i + 1)..n {
                if j < self.coupling[i].len() {
                    let phase_diff = self.spins[j].angle - self.spins[i].angle;
                    v += self.coupling[i][j]
                        * self.spins[i].radius
                        * self.spins[j].radius
                        * (1.0 - phase_diff.cos());
                }
            }
        }
        v
    }

    /// Total energy: the Hamiltonian H = kinetic + coupling potential.
    /// This — not the kinetic part alone — is the approximately conserved
    /// quantity under [`SpinSystem::advance`].
    pub fn total_energy(&self) -> f64 {
        self.kinetic_energy() + self.potential_energy()
    }

    /// Advance all spins by dt with velocity Verlet (leapfrog):
    /// half-step ω, full-step θ, recompute accelerations, half-step ω.
    /// Angular velocities genuinely change; total energy drift is bounded
    /// and non-secular for stable dt, and grows if dt is too large.
    pub fn advance(&mut self, dt: f64) {
        let acc = self.angular_accelerations();
        for (i, spin) in self.spins.iter_mut().enumerate() {
            spin.angular_velocity += 0.5 * acc[i] * dt;
            spin.angle += spin.angular_velocity * dt;
        }
        let acc = self.angular_accelerations();
        for (i, spin) in self.spins.iter_mut().enumerate() {
            spin.angular_velocity += 0.5 * acc[i] * dt;
        }
    }

    /// Absolute drift of total energy from an initial value.
    pub fn energy_drift(&self, initial_energy: f64) -> f64 {
        (self.total_energy() - initial_energy).abs()
    }
}

/// Compute eigenvalues of a graph Laplacian using QR iteration (no deps!).
fn graph_eigenvalues(adj: &[Vec<f64>], degree: &[f64]) -> Vec<f64> {
    let n = adj.len();
    if n == 0 {
        return vec![];
    }
    let mut lap = vec![vec![0.0; n]; n];
    for i in 0..n {
        for j in 0..n {
            if i == j {
                lap[i][j] = degree[i];
            } else {
                lap[i][j] = -adj
                    .get(i)
                    .and_then(|row| row.get(j))
                    .copied()
                    .unwrap_or(0.0);
            }
        }
    }
    let mut mat = lap;
    for _ in 0..100 {
        let (q, r) = qr_decompose(&mat);
        mat = mat_mul(&r, &q);
    }
    (0..n).map(|i| mat[i][i].max(0.0)).collect()
}

/// QR decomposition via Gram-Schmidt.
fn qr_decompose(a: &[Vec<f64>]) -> (Vec<Vec<f64>>, Vec<Vec<f64>>) {
    let n = a.len();
    let m = a[0].len();
    let mut q = vec![vec![0.0; m]; n];
    let mut r = vec![vec![0.0; n]; m];
    for j in 0..n {
        let mut v: Vec<f64> = (0..m).map(|i| a[i][j]).collect();
        for i in 0..j {
            let dot: f64 = (0..m).map(|k| q[k][i] * a[k][j]).sum();
            r[i][j] = dot;
            for k in 0..m {
                v[k] -= dot * q[k][i];
            }
        }
        let norm: f64 = v.iter().map(|x| x * x).sum::<f64>().sqrt();
        r[j][j] = norm;
        if norm > 1e-15 {
            for k in 0..m {
                q[k][j] = v[k] / norm;
            }
        }
    }
    (q, r)
}

/// Matrix multiplication.
fn mat_mul(a: &[Vec<f64>], b: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let n = a.len();
    let m = b[0].len();
    let k = b.len();
    let mut c = vec![vec![0.0; m]; n];
    for i in 0..n {
        for j in 0..m {
            for l in 0..k {
                c[i][j] += a[i][l] * b[l][j];
            }
        }
    }
    c
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::PI;

    fn coupled_system() -> SpinSystem {
        let spins = vec![
            Spin::new(0.0, 2.0, 1.0),
            Spin::new(1.0, 3.0, 1.0),
            Spin::new(2.0, 1.0, 1.0),
        ];
        let coupling = vec![
            vec![0.0, 0.5, 0.0],
            vec![0.5, 0.0, 0.5],
            vec![0.0, 0.5, 0.0],
        ];
        SpinSystem::new(spins, coupling)
    }

    #[test]
    fn test_spin_from_eigenvalue() {
        let s = Spin::from_eigenvalue(4.0);
        assert!((s.angular_velocity - 2.0).abs() < 1e-10);
        assert!((s.period() - PI).abs() < 1e-10);
    }

    #[test]
    fn test_spin_period() {
        let s = Spin::from_eigenvalue(1.0);
        assert!((s.period() - 2.0 * PI).abs() < 1e-10);
    }

    #[test]
    fn test_spin_advance_preserves_radius() {
        let s = Spin::from_eigenvalue(4.0);
        let s2 = s.advance(0.1);
        assert!((s.radius - s2.radius).abs() < 1e-10);
        assert!(s2.angle > s.angle);
    }

    #[test]
    fn test_spin_phase_space_circle() {
        let s = Spin::new(0.0, 1.0, 2.0);
        assert!((s.x() - 2.0).abs() < 1e-10);
        assert!((s.y() - 0.0).abs() < 1e-10);
        let s2 = s.advance(PI / 2.0);
        assert!((s2.x() - 0.0).abs() < 1e-10);
        assert!((s2.y() - 2.0).abs() < 1e-10);
    }

    #[test]
    fn test_spin_system_energy_conservation_is_real() {
        // The coupled system must actually exchange energy: velocities and
        // kinetic energy change, yet total H stays near its initial value.
        // Before 0.2.0 this test was vacuous — velocities and radii were
        // never mutated, so drift was exactly 0 for any coupling.
        let mut sys = coupled_system();
        let initial = sys.total_energy();
        let initial_kinetic = sys.kinetic_energy();
        let w0: Vec<f64> = sys.spins.iter().map(|s| s.angular_velocity).collect();
        for _ in 0..1000 {
            sys.advance(0.001);
        }
        let max_dw = sys
            .spins
            .iter()
            .zip(&w0)
            .map(|(s, w)| (s.angular_velocity - w).abs())
            .fold(0.0_f64, f64::max);
        assert!(
            max_dw > 0.01,
            "coupling must change velocities, max Δω = {max_dw}"
        );
        assert!(
            (sys.kinetic_energy() - initial_kinetic).abs() > 1e-4,
            "kinetic energy must exchange with potential"
        );
        let drift = sys.energy_drift(initial);
        assert!(drift < 1e-3, "total-energy drift {drift} too large");
    }

    #[test]
    fn test_energy_test_can_fail_euler_drifts_more() {
        // Falsifiability control: explicit Euler on the same equations is
        // not symplectic and must drift much more than velocity Verlet.
        // If this ever stops holding, the conservation test above has
        // stopped discriminating and must not be trusted.
        let mut euler = coupled_system();
        let e0 = euler.total_energy();
        for _ in 0..1000 {
            let acc = euler.angular_accelerations();
            for (i, spin) in euler.spins.iter_mut().enumerate() {
                spin.angle += spin.angular_velocity * 0.001;
                spin.angular_velocity += acc[i] * 0.001;
            }
        }
        let mut verlet = coupled_system();
        for _ in 0..1000 {
            verlet.advance(0.001);
        }
        let euler_drift = euler.energy_drift(e0);
        let verlet_drift = verlet.energy_drift(e0);
        assert!(
            euler_drift > 10.0 * verlet_drift.max(1e-12),
            "Euler drift {euler_drift} should exceed Verlet drift {verlet_drift} by >10x"
        );
    }

    #[test]
    fn test_uncoupled_system_keeps_velocities() {
        let spins = vec![Spin::new(0.0, 2.0, 1.0), Spin::new(1.0, 3.0, 1.0)];
        let coupling = vec![vec![0.0, 0.0], vec![0.0, 0.0]];
        let mut sys = SpinSystem::new(spins, coupling);
        for _ in 0..100 {
            sys.advance(0.01);
        }
        assert!((sys.spins[0].angular_velocity - 2.0).abs() < 1e-12);
        assert!((sys.spins[1].angular_velocity - 3.0).abs() < 1e-12);
        assert!(sys.potential_energy().abs() < 1e-15);
    }

    #[test]
    fn test_spin_system_from_graph() {
        let adj = vec![
            vec![0.0, 1.0, 0.0],
            vec![1.0, 0.0, 1.0],
            vec![0.0, 1.0, 0.0],
        ];
        let sys = SpinSystem::from_graph(&adj);
        assert_eq!(sys.spins.len(), 3);
        for s in &sys.spins {
            assert!(s.angular_velocity >= 0.0);
        }
    }
}
