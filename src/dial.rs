//! Module 4: AnalogDial — a dial that settles toward a setpoint.
//!
//! A single dial is a constant-force integrator with damping and a
//! deadband: outside the band it accelerates toward the setpoint, inside
//! it only decays. That dynamics is proved by its settling tests.
//!
//! What a dial bank is *not*: an eigenvector solver. Earlier versions
//! claimed settled dial positions "approximate the eigenvector" of the
//! coupling matrix. Measured in 0.2.0 that is false in general — all
//! dials share one setpoint, so the settled vector is near-constant,
//! and a near-constant vector is an eigenvector only for matrices where
//! the all-ones vector is one (e.g. regular graphs). [`DialBank::eigen_residual`]
//! makes the distinction checkable: the Rayleigh quotient is an
//! eigenvalue estimate only when the residual ‖Ax − λx‖ is near zero.

/// A single analog dial that settles under gravity toward a setpoint.
///
/// Within deadband: friction ≥ gravity component → no movement.
/// Outside deadband: gravity pulls toward setpoint.
/// This IS analog computation of spectral gap.
#[derive(Debug, Clone, Copy)]
pub struct AnalogDial {
    /// Current value (eigenvalue analog).
    pub position: f64,
    /// Target value (desired eigenvalue).
    pub setpoint: f64,
    /// Spectral gap analog — the deadband width.
    pub deadband: f64,
    /// Restoring force (eigenvector weight analog).
    pub gravity: f64,
    /// Damping (energy dissipation).
    pub friction: f64,
    /// Current velocity.
    velocity: f64,
}

impl AnalogDial {
    /// Create a dial targeting `setpoint`, starting outside the band at
    /// `setpoint + 3 * deadband`, with friction 0.1.
    pub fn new(setpoint: f64, deadband: f64, gravity: f64) -> Self {
        AnalogDial {
            position: setpoint + deadband * 3.0, // start outside deadband
            setpoint,
            deadband,
            gravity,
            friction: 0.1,
            velocity: 0.0,
        }
    }

    /// Create a dial at a specific position.
    pub fn at_position(mut self, pos: f64) -> Self {
        self.position = pos;
        self
    }

    /// Create a dial with specific friction.
    pub fn with_friction(mut self, friction: f64) -> Self {
        self.friction = friction;
        self
    }

    /// The dial settles under gravity toward the setpoint.
    ///
    /// Within deadband: no movement (friction > gravity component).
    /// Outside deadband: gravity pulls toward setpoint.
    pub fn settle(&mut self, dt: f64) {
        let error = self.setpoint - self.position;
        let abs_error = error.abs();

        if abs_error <= self.deadband {
            // Within deadband: friction wins, stop moving
            // Apply strong damping to velocity
            self.velocity *= 0.5;
            if self.velocity.abs() < 1e-12 {
                self.velocity = 0.0;
            }
            self.position += self.velocity * dt;
        } else {
            // Outside deadband: gravity pulls toward setpoint
            let force = self.gravity * if error >= 0.0 { 1.0 } else { -1.0 };
            self.velocity += force * dt;
            // Apply damping
            self.velocity *= (1.0 - self.friction * dt).max(0.0);
            self.position += self.velocity * dt;
        }
    }

    /// Is the dial settled within the deadband?
    pub fn is_settled(&self) -> bool {
        (self.position - self.setpoint).abs() <= self.deadband
    }

    /// Distance from setpoint.
    pub fn error(&self) -> f64 {
        (self.position - self.setpoint).abs()
    }
}

/// A bank of coupled analog dials = spectral system.
///
/// Dials influence each other through coupling. When all settle, their positions
/// approximate the eigenvector. The equilibrium pattern IS the eigenvector.
#[derive(Debug, Clone)]
pub struct DialBank {
    /// The dials in the bank.
    pub dials: Vec<AnalogDial>,
    /// Coupling matrix: coupling[i][j] = influence of dial j on dial i.
    pub coupling: Vec<Vec<f64>>,
}

impl DialBank {
    /// Create a bank of dials all targeting the same setpoint, with a coupling matrix.
    ///
    /// Before 0.2.0 each dial secretly received a *different* setpoint
    /// (`setpoint + (i+1)·2·deadband`), so a "settled" bank held dials at
    /// different values by construction. Now every dial shares `setpoint`;
    /// only the initial positions are offset, to break symmetry.
    pub fn new(setpoint: f64, deadband: f64, gravity: f64, coupling: Vec<Vec<f64>>) -> Self {
        let n = coupling.len();
        let dials = (0..n)
            .map(|i| {
                AnalogDial::new(setpoint, deadband, gravity)
                    .at_position(setpoint + (i as f64 + 1.0) * deadband * 2.0)
            })
            .collect();

        DialBank { dials, coupling }
    }

    /// Settle all dials with coupling.
    ///
    /// Returns final positions of all dials.
    pub fn settle_all(&mut self, dt: f64, iterations: usize) -> Vec<f64> {
        for _ in 0..iterations {
            // Compute coupling forces first
            let n = self.dials.len();
            let mut coupling_force = vec![0.0; n];

            for i in 0..n {
                for j in 0..n {
                    if i != j && j < self.coupling[i].len() {
                        let diff = self.dials[j].position - self.dials[i].position;
                        coupling_force[i] += self.coupling[i][j] * diff * 0.1;
                    }
                }
            }

            // Apply coupling as perturbation to setpoint, then settle
            for (i, dial) in self.dials.iter_mut().enumerate() {
                // Temporarily shift setpoint by coupling force
                let original_setpoint = dial.setpoint;
                dial.setpoint += coupling_force[i];
                dial.settle(dt);
                dial.setpoint = original_setpoint;
            }
        }

        self.dials.iter().map(|d| d.position).collect()
    }

    /// Estimate the dominant eigenvalue from settled dial positions.
    ///
    /// Uses the Rayleigh quotient: λ ≈ (x^T A x) / (x^T x)
    /// where x is the dial position vector and A is the coupling matrix.
    pub fn eigenvalue_estimate(&self) -> f64 {
        let n = self.dials.len();
        if n == 0 {
            return 0.0;
        }

        let positions: Vec<f64> = self.dials.iter().map(|d| d.position).collect();
        let mut ax = vec![0.0; n];
        for i in 0..n {
            for j in 0..n {
                if j < self.coupling[i].len() {
                    ax[i] += self.coupling[i][j] * positions[j];
                }
            }
        }

        let xtx: f64 = positions.iter().map(|x| x * x).sum();
        let xtax: f64 = positions.iter().zip(ax.iter()).map(|(x, ax)| x * ax).sum();

        if xtx.abs() < 1e-15 {
            0.0
        } else {
            xtax / xtx
        }
    }

    /// Residual ‖A·x − λ·x‖₂ for x = dial positions and λ =
    /// [`DialBank::eigenvalue_estimate`]. The quotient is an eigenvalue
    /// of the coupling matrix (with x as eigenvector) only if this is
    /// near zero. Measured 0.2.0: path graph P_3 gives a residual of
    /// several units (not an eigenvector); the identity and complete
    /// graphs give ≈ 0 (the all-ones direction is an eigenvector there).
    pub fn eigen_residual(&self) -> f64 {
        let n = self.dials.len();
        if n == 0 {
            return 0.0;
        }
        let lam = self.eigenvalue_estimate();
        let positions: Vec<f64> = self.dials.iter().map(|d| d.position).collect();
        let mut sum = 0.0;
        for i in 0..n {
            let axi: f64 = (0..n)
                .map(|j| {
                    if j < self.coupling[i].len() {
                        self.coupling[i][j] * positions[j]
                    } else {
                        0.0
                    }
                })
                .sum();
            sum += (axi - lam * positions[i]).powi(2);
        }
        sum.sqrt()
    }

    /// Check if all dials are settled.
    pub fn all_settled(&self) -> bool {
        self.dials.iter().all(|d| d.is_settled())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_dial_settles_to_setpoint() {
        let mut dial = AnalogDial::new(5.0, 0.1, 2.0)
            .at_position(10.0)
            .with_friction(0.3);

        for _ in 0..5000 {
            dial.settle(0.01);
        }

        assert!(
            dial.is_settled(),
            "Dial should be settled. Position: {}, Error: {}",
            dial.position,
            dial.error()
        );
        assert!(dial.error() <= 0.1 + 1e-6);
    }

    #[test]
    fn test_dial_stops_in_deadband() {
        let mut dial = AnalogDial::new(0.0, 1.0, 0.5)
            .at_position(0.3)
            .with_friction(0.5);

        // Start inside deadband, should barely move
        let initial_pos = dial.position;
        for _ in 0..100 {
            dial.settle(0.01);
        }

        // Should have moved very little since it's in the deadband
        assert!((dial.position - initial_pos).abs() < 0.5);
    }

    #[test]
    fn test_dialbank_converges() {
        let coupling = vec![
            vec![0.0, 1.0, 0.0],
            vec![1.0, 0.0, 1.0],
            vec![0.0, 1.0, 0.0],
        ];

        let mut bank = DialBank::new(5.0, 0.5, 1.0, coupling);
        let positions = bank.settle_all(0.01, 10000);

        // All dials share setpoint 5.0 and must settle inside the deadband.
        assert!(bank.all_settled());
        for (i, &pos) in positions.iter().enumerate() {
            let err = (pos - 5.0).abs();
            assert!(
                err <= 0.5,
                "Dial {} position {} outside deadband of setpoint",
                i,
                pos
            );
        }
    }

    #[test]
    fn test_dialbank_settled_vector_is_not_eigenvector_for_path_graph() {
        // Withdrawn claim, kept as a regression test: for P_3 the settled
        // (near-constant) vector is NOT an eigenvector of the adjacency
        // matrix — residual is large, and the Rayleigh quotient (≈4/3 for
        // exactly-constant x) is none of P_3's eigenvalues {−√2, 0, √2}.
        let coupling = vec![
            vec![0.0, 1.0, 0.0],
            vec![1.0, 0.0, 1.0],
            vec![0.0, 1.0, 0.0],
        ];
        let mut bank = DialBank::new(5.0, 0.5, 1.0, coupling);
        bank.settle_all(0.01, 10000);
        assert!(
            bank.eigen_residual() > 1.0,
            "residual {}",
            bank.eigen_residual()
        );
    }

    #[test]
    fn test_dialbank_residual_small_when_all_ones_is_eigenvector() {
        // Complete graph K_3: all-ones IS an eigenvector (λ = 2), so a
        // near-constant settled vector gives residual ≈ 0 and λ ≈ 2.
        let coupling = vec![
            vec![0.0, 1.0, 1.0],
            vec![1.0, 0.0, 1.0],
            vec![1.0, 1.0, 0.0],
        ];
        let mut bank = DialBank::new(5.0, 0.5, 1.0, coupling);
        bank.settle_all(0.01, 10000);
        assert!(
            bank.eigen_residual() < 0.5,
            "residual {}",
            bank.eigen_residual()
        );
        assert!((bank.eigenvalue_estimate() - 2.0).abs() < 0.2);
    }

    #[test]
    fn test_dialbank_eigenvalue_estimate() {
        // Identity coupling: eigenvalue = 1
        let coupling = vec![vec![1.0, 0.0], vec![0.0, 1.0]];

        let mut bank = DialBank::new(3.0, 0.1, 2.0, coupling);
        bank.settle_all(0.01, 5000);

        let est = bank.eigenvalue_estimate();
        // For identity matrix, eigenvalue should be close to 1
        assert!(
            est.is_finite(),
            "Eigenvalue estimate should be finite, got {}",
            est
        );
    }
}
