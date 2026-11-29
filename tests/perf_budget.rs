//! The CI throughput floor: the identity pipeline must keep a
//! minimum per-operation speed over a representative sample. The
//! floor sits an order of magnitude under the measured rate, so it
//! catches the catastrophic regressions (a quadratic normalization
//! walk, an accidental full-corpus rescan per derive) without
//! flaking on runner variance; the precise numbers live in the
//! criterion bench (cargo bench), which stays a development-time
//! check.

use std::time::{Duration, Instant};

const SAMPLES: &[&str] = &[
    // water
    "water\n  t\n\n  1  0  0  0  0  0  0  0  0  0999 V2000\n   12.0000   12.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0  0\nM  END\n",
    // l-alanine
    "l-alanine\n  t\n\n  6  5  0  0  0  0  0  0  0  0999 V2000\n   12.0000   22.0000    0.0000 N   0  0  0  0  0  0  0  0  0  0  0  0  0\n   72.0000   22.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0  0\n  132.0000   67.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0  0\n  132.0000   17.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0  0\n  192.0000   12.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0  0\n  192.0000   62.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0  0\n  2  1  1  6  0  0  0  0  0  0  0\n  2  3  1  0  0  0  0  0  0  0  0\n  4  5  2  0  0  0  0  0  0  0  0\n  2  4  1  0  0  0  0  0  0  0  0\n  4  6  1  0  0  0  0  0  0  0  0\nM  END\n",
    // sodium hydrogen sulfate (identity/multi-sodium-hydrogen-sulfate)
    "merged\n  AsciiChem\n\n  6  4  0  0  0  0  0  0  0  0999 V2000\n   12.0000   12.0000    0.0000 Na  0  0  0  0  0  0  0  0  0  0  0  0  0\n   12.0000   19.5000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0  0\n   72.0000   19.5000    0.0000 S   0  0  0  0  0  0  0  0  0  0  0  0  0\n  142.0000   62.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0  0\n  142.0000  112.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0  0\n  142.0000   12.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0  0\n  2  3  1\n  3  4  2\n  3  5  2\n  3  6  1\nM  CHG  1   1   1\nM  CHG  1   6  -1\nM  END\n",
    // identity/breadth-19, the drug-sized tier
    "breadth-19\n  t\n\n 19 19  0  0  0  0  0  0  0  0999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 N   0  0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 N   0  0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 N   0  0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 N   0  0  0  0  0  0  0  0  0  0  0  0  0\n  1  2  1  0  0  0  0  0  0  0  0\n  2  3  1  0  0  0  0  0  0  0  0\n  3  4  1  0  0  0  0  0  0  0  0\n  4  5  1  0  0  0  0  0  0  0  0\n  5  6  1  0  0  0  0  0  0  0  0\n 10 11  1  0  0  0  0  0  0  0  0\n 11 12  2  0  0  0  0  0  0  0  0\n 12 13  1  0  0  0  0  0  0  0  0\n 13 14  2  0  0  0  0  0  0  0  0\n 15 16  1  0  0  0  0  0  0  0  0\n 16 17  2  0  0  0  0  0  0  0  0\n  4  7  1  0  0  0  0  0  0  0  0\n  3  8  1  0  0  0  0  0  0  0  0\n  2  9  1  0  0  0  0  0  0  0  0\n  1 10  1  0  0  0  0  0  0  0  0\n 13 15  1  0  0  0  0  0  0  0  0\n 11 18  1  0  0  0  0  0  0  0  0\n 16 18  1  0  0  0  0  0  0  0  0\n 12 19  1  0  0  0  0  0  0  0  0\nM  END\n",
];

/// The window the floor is measured over — long enough to amortize
/// scheduler noise, short enough to keep the suite fast.
const WINDOW: Duration = Duration::from_secs(3);
/// The floor: an order of magnitude under the measured single-core
/// rate (the identifier gate historically runs ~30 derives/second
/// over the corpus mix; a healthy machine sees far more).
const FLOOR_DERIVES_PER_SECOND: f64 = 3.0;

#[test]
fn the_identity_pipeline_holds_the_throughput_floor() {
    let start = Instant::now();
    let mut derives = 0u64;
    let mut index = 0usize;
    while start.elapsed() < WINDOW {
        let molfile = SAMPLES[index % SAMPLES.len()];
        let engine = chemomer::Engine::from_molfile(molfile).expect("derives");
        let _ = engine.inchi_string().expect("derives");
        let _ = engine.inchikey().expect("derives");
        derives += 1;
        index += 1;
    }
    let elapsed = start.elapsed().as_secs_f64();
    let rate = derives as f64 / elapsed;
    eprintln!(
        "perf budget: {derives} derives in {elapsed:.2}s = {rate:.1}/s (floor {FLOOR_DERIVES_PER_SECOND}/s)"
    );
    assert!(
        rate >= FLOOR_DERIVES_PER_SECOND,
        "the identity pipeline fell below the throughput floor: \
         {rate:.1} derives/s < {FLOOR_DERIVES_PER_SECOND}/s"
    );
}
