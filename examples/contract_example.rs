//! The CONTRACT.md example, compile-verified by `cargo test`.
use spectral_deadband::{spectral_deadband, Action};

fn main() {
    let db = spectral_deadband(&[1.0, 2.0, 3.0, 7.0, 8.0]);
    assert!((db.center() - 5.0).abs() < 1e-10 && (db.width() - 4.0).abs() < 1e-10);
    assert_eq!(db.evaluate(5.0), None);
    assert_eq!(db.evaluate(8.0), Some(Action::Cool));
    println!(
        "contract example: deadband [{}, {}], gravity {}",
        db.lower, db.upper, db.gravity
    );
}
