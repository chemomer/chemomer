//! The allene axial stereo witness (oracle-recorded): the reference
//! treats an odd cumulene chain as a stereo element at its middle atom
//! and prints it `?` in /t beside the component's defined centres (the
//! breadth11-322 harvest row; chemomer#178). A flat drawing cannot
//! define the axial parity, so the standard identifier lists the
//! middle atom undefined. Controls (a symmetric allene, an all-undefined
//! component, an allene in a cycle under MIN_SB_RING_SIZE) print no
//! stereo, matched by the same walk.

fn inchi(molfile: &str) -> String {
    chemomer::Engine::with_options(molfile, chemomer::options::Options::default())
        .and_then(|engine| engine.inchi_string())
        .map_err(|error| format!("{error:?}"))
        .expect("forwards")
}

#[test]
fn the_ring_allene_reads_undefined_beside_the_defined_centres() {
    let molfile = "\n  AsciiChem\n\n 23 25  0  0  0  0  0  0  0  0999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0  0\n  180.0000   60.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0  0\n  120.0000    0.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0  0\n  180.0000    0.0000    0.0000 C   0  0  1  2  0  0  0  0  0  0  0  0  0\n  128.0385  -30.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0  0\n  471.9615   30.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0  0\n  471.9615  -30.0000    0.0000 C   0  0  2  2  0  0  0  0  0  0  0  0  0\n  420.0000    0.0000    0.0000 C   0  0  2  0  0  0  0  0  0  0  0  0  0\n  420.0000   60.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0  0\n  600.0000   60.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0  0\n  600.0000    0.0000    0.0000 C   0  0  1  2  0  0  0  0  0  0  0  0  0\n  147.8680 -212.1320    0.0000 C   0  0  1  2  0  0  0  0  0  0  0  0  0\n   94.5197 -239.5905    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0  0\n  780.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0  0\n  840.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0  0\n  900.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0  0\n  960.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0  0\n 1020.0000    0.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0  0\n 1080.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0  0\n 1140.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0  0\n  651.9615  -30.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0  0\n 1260.0000    0.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0  0\n  368.0385  -30.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0  0\n  1  2  1  0  0  0  0  0  0  0  0\n  2  3  2  0  0  0  0  0  0  0  0\n  2  4  1  0  0  0  0  0  0  0  0\n  4  5  1  6  0  0  0  0  0  0  0\n  5  6  1  0  0  0  0  0  0  0  0\n  6  7  1  0  0  0  0  0  0  0  0\n  7  8  1  6  0  0  0  0  0  0  0\n  8  9  1  6  0  0  0  0  0  0  0\n  9 10  1  0  0  0  0  0  0  0  0\n 10 11  1  0  0  0  0  0  0  0  0\n 11 12  1  6  0  0  0  0  0  0  0\n 12 13  1  1  0  0  0  0  0  0  0\n 13 14  1  0  0  0  0  0  0  0  0\n 14 15  2  0  0  0  0  0  0  0  0\n 15 16  2  0  0  0  0  0  0  0  0\n 16 17  1  0  0  0  0  0  0  0  0\n 17 18  2  0  0  0  0  0  0  0  0\n 17 19  1  0  0  0  0  0  0  0  0\n 19 20  1  0  0  0  0  0  0  0  0\n 20 21  1  0  0  0  0  0  0  0  0\n 21 22  2  0  0  0  0  0  0  0  0\n  8 23  1  0  0  0  0  0  0  0  0\n  4  8  1  0  0  0  0  0  0  0  0\n  7 12  1  0  0  0  0  0  0  0  0\n 11 21  1  0  0  0  0  0  0  0  0\nM  END\n";
    assert_eq!(
        inchi(molfile),
        "InChI=1S/C20H26O3/c1-13(21)17-8-9-18-15-6-4-3-5-14(22)7-10-19(23)16(15)11-12-20(17,18)2/h4-5,15-18H,6-12H2,1-2H3/t3?,15-,16+,17-,18+,20-/m1/s1"
    );
}
