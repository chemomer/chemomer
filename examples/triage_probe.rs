fn main() {
    let lone_h = "\n  AsciiChem\n\n  1  0  0  0  0  0  0  0  0  0999 V2000\n   60.0000   60.0000    0.0000 H   0  3  0  0  0  0  0  0  0  0  0  0  0\nM  END\n";
    for (name, molfile) in [
        ("lone H+", lone_h),
        ("Tc-99", "\n  AsciiChem\n\n  1  0  0  0  0  0  0  0  0  0999 V2000\n   60.0000   60.0000    0.0000 Tc  0  0  0  0  0  0  0  0  0  0  0  0  0\nM  ISO  1   1  99\nM  END\n"),
        ("Fe-56", "\n  AsciiChem\n\n  1  0  0  0  0  0  0  0  0  0999 V2000\n   60.0000   60.0000    0.0000 Fe  0  0  0  0  0  0  0  0  0  0  0  0  0\nM  ISO  1   1  56\nM  END\n"),
    ] {
        match chemomer::Engine::from_molfile(molfile).and_then(|e| e.inchi_string()) {
            Ok(id) => println!("{name}: {id}"),
            Err(error) => println!("{name}: ERROR {error}"),
        }
    }
    for smiles in ["C[C@H](O)CC.C[C@@H](O)CC", "C[C@@H](O)CC.C[C@H](O)CC"] {
        match chemomer::Engine::from_smiles(smiles).and_then(|e| e.inchi_string()) {
            Ok(id) => println!(
                "{smiles}: {}",
                id.split('/')
                    .filter(|p| p.starts_with('t') || p.starts_with('m'))
                    .collect::<Vec<_>>()
                    .join(" ")
            ),
            Err(error) => println!("{smiles}: ERROR {error}"),
        }
    }
}
