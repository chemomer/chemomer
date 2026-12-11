//! The breadth18 triage retirement witnesses (2026-12-11): the three
//! engine legs the four triaged rows needed — the identical-component
//! stereo ordering, the full element mass table, and the free-proton
//! lift — pinned on self-contained inputs, oracle-verified.

fn identity(molfile: &str) -> String {
    chemomer::Engine::from_molfile(molfile)
        .and_then(|engine| engine.inchi_string())
        .expect("derives")
}

fn stereo_of(smiles: &str) -> String {
    chemomer::Engine::from_smiles(smiles)
        .and_then(|engine| engine.inchi_string())
        .expect("derives")
        .split('/')
        .filter(|part| part.starts_with('t') || part.starts_with('m') || part.starts_with('s'))
        .collect::<Vec<_>>()
        .join(" ")
}

#[test]
fn a_lone_free_proton_prints_the_bare_proton_layer() {
    // An isolated positively charged hydrogen atom is the reference's
    // ATT_PROTON: it never reaches the formula (oracle: InChI=1S/p+1).
    let molfile = "\n  AsciiChem\n\n  1  0  0  0  0  0  0  0  0  0999 V2000\n   60.0000   60.0000    0.0000 H   0  3  0  0  0  0  0  0  0  0  0  0  0\nM  END\n";
    assert_eq!(identity(molfile), "InChI=1S/p+1");
}

#[test]
fn free_protons_ride_the_proton_balance() {
    // Methane plus a free proton: the proton leaves the formula and
    // surfaces as /p+1 (oracle-verified 2026-12-11).
    let molfile = "\n  AsciiChem\n\n  6  4  0  0  0  0  0  0  0  0999 V2000\n   60.0000   60.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0  0\n   60.0000    0.0000    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0  0\n    8.0385   90.0000    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0  0\n  111.9615   90.0000    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0  0\n  180.0000    0.0000    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0  0  0\n  240.0000    0.0000    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0  0  0\n  1  2  1  0  0  0  0  0\n  1  3  1  0  0  0  0  0\n  1  4  1  0  0  0  0  0\n  1  5  1  0  0  0  0  0\nM  CHG  1   6   1\nM  END\n";
    assert_eq!(identity(molfile), "InChI=1S/CH4/h1H4/p+1");
}

#[test]
fn a_deprotonated_acid_nets_the_free_proton_out() {
    // Acetate plus a free proton reads as neutral acetic acid: the
    // anion's conjugate-form pass adds the proton the reader lifted,
    // and the two shifts cancel (oracle-verified 2026-12-11).
    let molfile = "\n  AsciiChem\n\n  5  3  0  0  0  0  0  0  0  0999 V2000\n   60.0000   60.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0  0\n   60.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0  0  0\n    8.0385   90.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0  0  0\n  111.9615   90.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0  0  0  0\n  240.0000    0.0000    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0  0  0  0\n  1  2  1  0  0  0  0  0\n  2  3  1  0  0  0  0  0\n  2  4  2  0  0  0  0  0\nM  CHG  2   3  -1   5   1\nM  END\n";
    assert_eq!(identity(molfile), "InChI=1S/C2H4O2/c1-2(3)4/h1H3,(H,3,4)");
}

#[test]
fn the_element_mass_table_speaks_every_element() {
    // The reference's ElData average-mass table, not just the light
    // non-metals: 99Tc prints +1 against Tc's standard 98, an explicit
    // 56Fe prints +0 against Fe's 56 (oracle-verified 2026-12-11).
    let tc = "\n  AsciiChem\n\n  1  0  0  0  0  0  0  0  0  0999 V2000\n   60.0000   60.0000    0.0000 Tc  0  0  0  0  0  0  0  0  0  0  0  0  0\nM  ISO  1   1  99\nM  END\n";
    assert_eq!(identity(tc), "InChI=1S/Tc/i1+1");
    let fe = "\n  AsciiChem\n\n  1  0  0  0  0  0  0  0  0  0999 V2000\n   60.0000   60.0000    0.0000 Fe  0  0  0  0  0  0  0  0  0  0  0  0  0\nM  ISO  1   1  56\nM  END\n";
    assert_eq!(identity(fe), "InChI=1S/Fe/i1+0");
}

#[test]
fn identical_components_order_by_their_stereo_bits() {
    // Enantiomeric twins under one formula: the m1 twin precedes its
    // m0 twin whichever file order they arrive in (the oracle prints
    // /m10 on both spellings; the breadth18 recordings order their
    // four twins [1,4,2,3] over the file order the same way).
    assert_eq!(stereo_of("C[C@H](O)CC.C[C@@H](O)CC"), "t2*4- m10 s1");
    assert_eq!(stereo_of("C[C@@H](O)CC.C[C@H](O)CC"), "t2*4- m10 s1");
}
