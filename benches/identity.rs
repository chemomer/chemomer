//! The identity pipeline benchmark: molfile parse → identifier →
//! key, over representative corpus shapes — the single atom, the
//! stereocentered drug-sized molecules, a metal counterion pair, and
//! a breadth-shaped polycyclic. Development-time regression check
//! (run: cargo bench), not a CI gate; the CI-side throughput floor
//! lives in tests/perf_budget.rs.

use criterion::{criterion_group, criterion_main, Criterion};

const WATER: &str = "water\n  t\n\n  1  0  0  0  0  0  0  0  0  0999 V2000\n   12.0000   12.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0  0\nM  END\n";
const ALANINE: &str = "l-alanine\n  t\n\n  6  5  0  0  0  0  0  0  0  0999 V2000\n   12.0000   22.0000    0.0000 N   0  0  0  0  0  0  0  0  0  0  0  0  0\n   72.0000   22.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0  0\n  132.0000   67.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0  0\n  132.0000   17.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0  0\n  192.0000   12.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0  0\n  192.0000   62.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0  0\n  2  1  1  6  0  0  0  0  0  0  0\n  2  3  1  0  0  0  0  0  0  0  0\n  4  5  2  0  0  0  0  0  0  0  0\n  2  4  1  0  0  0  0  0  0  0  0\n  4  6  1  0  0  0  0  0  0  0  0\nM  END\n";
// Sodium hydrogen sulfate (identity/multi-sodium-hydrogen-sulfate):
// a metal counterion over a protonated oxyanion — the
// multicomponent + mobile-H path.
const SODIUM_HYDROGEN_SULFATE: &str = "merged\n  AsciiChem\n\n  6  4  0  0  0  0  0  0  0  0999 V2000\n   12.0000   12.0000    0.0000 Na  0  0  0  0  0  0  0  0  0  0  0  0  0\n   12.0000   19.5000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0  0\n   72.0000   19.5000    0.0000 S   0  0  0  0  0  0  0  0  0  0  0  0  0\n  142.0000   62.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0  0\n  142.0000  112.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0  0\n  142.0000   12.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0  0\n  2  3  1\n  3  4  2\n  3  5  2\n  3  6  1\nM  CHG  1   1   1\nM  CHG  1   6  -1\nM  END\n";
// A 19-atom corpus breadth shape (identity/breadth-19): the
// drug-sized polycyclic-nitrogen tier the breadth tranches sit in.
const BREADTH_19: &str = "breadth-19\n  t\n\n 19 19  0  0  0  0  0  0  0  0999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 N   0  0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 N   0  0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 N   0  0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 N   0  0  0  0  0  0  0  0  0  0  0  0  0\n  1  2  1  0  0  0  0  0  0  0  0\n  2  3  1  0  0  0  0  0  0  0  0\n  3  4  1  0  0  0  0  0  0  0  0\n  4  5  1  0  0  0  0  0  0  0  0\n  5  6  1  0  0  0  0  0  0  0  0\n 10 11  1  0  0  0  0  0  0  0  0\n 11 12  2  0  0  0  0  0  0  0  0\n 12 13  1  0  0  0  0  0  0  0  0\n 13 14  2  0  0  0  0  0  0  0  0\n 15 16  1  0  0  0  0  0  0  0  0\n 16 17  2  0  0  0  0  0  0  0  0\n  4  7  1  0  0  0  0  0  0  0  0\n  3  8  1  0  0  0  0  0  0  0  0\n  2  9  1  0  0  0  0  0  0  0  0\n  1 10  1  0  0  0  0  0  0  0  0\n 13 15  1  0  0  0  0  0  0  0  0\n 11 18  1  0  0  0  0  0  0  0  0\n 16 18  1  0  0  0  0  0  0  0  0\n 12 19  1  0  0  0  0  0  0  0  0\nM  END\n";

fn bench_identity(c: &mut Criterion) {
    let mut group = c.benchmark_group("identity");
    group.throughput(criterion::Throughput::Elements(1));
    for (name, molfile) in [
        ("water", WATER),
        ("l-alanine", ALANINE),
        ("sodium-hydrogen-sulfate", SODIUM_HYDROGEN_SULFATE),
        ("breadth-19", BREADTH_19),
    ] {
        group.bench_function(format!("{name} inchi_string"), |b| {
            b.iter(|| {
                chemomer::Engine::from_molfile(molfile)
                    .and_then(|engine| engine.inchi_string())
                    .expect("derives")
            })
        });
        group.bench_function(format!("{name} inchikey"), |b| {
            b.iter(|| {
                chemomer::Engine::from_molfile(molfile)
                    .and_then(|engine| engine.inchikey())
                    .expect("derives")
            })
        });
    }
    group.finish();
}

criterion_group!(benches, bench_identity);
criterion_main!(benches);
