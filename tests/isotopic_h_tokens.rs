//! The isotopic hydrogen token witnesses (oracle-recorded): a
//! carrier's heavy delta and its isotopic hydrogens ride ONE `/i`
//! token (`1+1D4`; an explicit `[12C]` under two deuteriums
//! `1+0D2`), a carrier without a delta prints the bare count
//! (`1D`) — the engine used to split the count into a second
//! entry on the same rank (`1+0,1D2`; chemomer#181).

fn inchi(molfile: &str) -> String {
    chemomer::Engine::with_options(molfile, chemomer::options::Options::default())
        .and_then(|engine| engine.inchi_string())
        .map_err(|error| format!("{error:?}"))
        .expect("forwards")
}

#[test]
fn methane_13c_d4_merges_delta_and_count() {
    let molfile = "\n  iso-h-tokens\n\n  5  4  0  0  0  0  0  0  0  0999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  4  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 H   0  0  0  0  0  1  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 H   0  0  0  0  0  1  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 H   0  0  0  0  0  1  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 H   0  0  0  0  0  1  0  0  0  0  0  0  0\n  1  2  1  0  0  0  0  0  0  0  0\n  1  3  1  0  0  0  0  0  0  0  0\n  1  4  1  0  0  0  0  0  0  0  0\n  1  5  1  0  0  0  0  0  0  0  0\nM  ISO  5   1  13   2   2   3   2   4   2   5   2\nM  END\n";
    assert_eq!(inchi(molfile), "InChI=1S/CH4/h1H4/i1+1D4");
}

#[test]
fn explicit_common_mass_under_deuteriums_keeps_the_zero_delta() {
    let molfile = "\n  iso-h-tokens\n\n  5  4  0  0  0  0  0  0  0  0999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  4  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 H   0  0  0  0  0  1  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 H   0  0  0  0  0  1  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 Cl  0  0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 Cl  0  0  0  0  0  0  0  0  0  0  0  0  0\n  1  2  1  0  0  0  0  0  0  0  0\n  1  3  1  0  0  0  0  0  0  0  0\n  1  4  1  0  0  0  0  0  0  0  0\n  1  5  1  0  0  0  0  0  0  0  0\nM  ISO  3   1  12   2   2   3   2\nM  END\n";
    assert_eq!(inchi(molfile), "InChI=1S/CH2Cl2/c2-1-3/h1H2/i1+0D2");
}

#[test]
fn carrier_without_a_delta_prints_the_bare_count() {
    let molfile = "\n  iso-h-tokens\n\n  5  4  0  0  0  0  0  0  0  0999 V2000\n    0.0000    0.0000    0.0000 H   0  0  0  0  0  1  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 Cl  0  0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 Cl  0  0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 Cl  0  0  0  0  0  0  0  0  0  0  0  0  0\n  1  2  1  0  0  0  0  0  0  0  0\n  2  3  1  0  0  0  0  0  0  0  0\n  2  4  1  0  0  0  0  0  0  0  0\n  2  5  1  0  0  0  0  0  0  0  0\nM  ISO  1   1   2\nM  END\n";
    assert_eq!(inchi(molfile), "InChI=1S/CHCl3/c2-1(3)4/h1H/i1D");
}
