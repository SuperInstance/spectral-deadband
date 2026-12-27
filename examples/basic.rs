//! Smallest working use of each module, with the measured values asserted.
use spectral_deadband::{complete_graph, spectral_deadband, Action, DialBank, FractalScale, Spin, SpinSystem};

fn main() {
    // Deadband from eigenvalues: largest gap is 3.0 -> 7.0.
    let db = spectral_deadband(&[1.0, 2.0, 3.0, 7.0, 8.0]);
    assert!((db.center() - 5.0).abs() < 1e-10);
    assert!((db.width() - 4.0).abs() < 1e-10);
    assert_eq!(db.evaluate(2.0), Some(Action::Heat));
    assert_eq!(db.evaluate(5.0), None);
    assert_eq!(db.evaluate(8.0), Some(Action::Cool));

    // Coupled spins: total Hamiltonian energy is the conserved quantity.
    let spins = vec![Spin::new(0.0, 2.0, 1.0), Spin::new(1.0, 3.0, 1.0), Spin::new(2.0, 1.0, 1.0)];
    let coupling = vec![vec![0.0, 0.5, 0.0], vec![0.5, 0.0, 0.5], vec![0.0, 0.5, 0.0]];
    let mut sys = SpinSystem::new(spins, coupling);
    let e0 = sys.total_energy();
    for _ in 0..1000 {
        sys.advance(0.001);
    }
    assert!(sys.energy_drift(e0) < 1e-3, "drift {}", sys.energy_drift(e0));

    // Cross-scale ratio: exactly 1 for complete graphs, by theorem.
    let fs = FractalScale::measure(&complete_graph(10), 5);
    assert!(fs.cr.iter().all(|&c| (c - 1.0).abs() < 1e-9), "CRs {:?}", fs.cr);

    // Dial bank: settled, and the residual says whether the Rayleigh
    // quotient means anything. For the path graph P_3 it does not.
    let coupling = vec![vec![0.0, 1.0, 0.0], vec![1.0, 0.0, 1.0], vec![0.0, 1.0, 0.0]];
    let mut bank = DialBank::new(5.0, 0.5, 1.0, coupling);
    bank.settle_all(0.01, 10000);
    assert!(bank.all_settled());
    assert!(bank.eigen_residual() > 1.0);
    println!("basic: all assertions passed");
}
