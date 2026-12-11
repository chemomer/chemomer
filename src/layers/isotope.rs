//! The `/i` isotopic layer: heavy-atom mass deltas and isotopic
//! hydrogens, decoded from the oracle battery (2026-10-25). Heavy
//! deltas read `{rank}{±delta}` against the element's standard mass
//! (`i1+2` for 18O, `i1-2` for 125I). Isotopic H rides its carrier's
//! rank — `{rank}{T<n>}{D<n>}` per carrier (`i1D3,2D`), T before D,
//! counts omitted when 1 — and a carrier that also carries a heavy
//! delta carries both on one token (`1+1D4`, an explicit `[12C]`
//! under deuteriums `1+0D2`) — except on an exchangeable site (the
//! reference's MakeIsotopicHGroup candidate scan: a tautomeric
//! endpoint, a heteroatom whose H may donate — an amine's, an aniline's,
//! a pyrrole's, a thiol's, water's — where the aggregate form
//! `i/hD2` replaces per-carrier entries; an alcohol's O-D stays fixed).

use crate::error::Result;
use crate::graph::Structure;
use crate::layers::standardization;
use crate::layers::{order, LayerEmitter};
use crate::options::Options;
use std::collections::BTreeMap;

pub struct IsotopeLayer {
    options: Options,
}

impl IsotopeLayer {
    #[must_use]
    pub fn with_options(options: Options) -> Self {
        Self { options }
    }
}

impl LayerEmitter for IsotopeLayer {
    fn name(&self) -> &'static str {
        "isotope"
    }

    fn order(&self) -> u8 {
        order::I
    }

    fn segment_kind(&self) -> Option<char> {
        Some('i')
    }

    fn emit(&self, structure: &Structure) -> Result<Option<String>> {
        standardization::ensure_typable_charges(structure)?;
        let exchangeable = exchangeable_sites(structure);
        // One token per atom: a carrier's heavy delta and its
        // isotopic hydrogens ride the same token (`1+1D4`; an explicit
        // `[12C]` under two deuteriums `1+0D2`), never two entries on
        // one rank — the reference's marker format (ichiprt1.c).
        let mut entries: BTreeMap<u32, String> = BTreeMap::new();
        let mut mobile_d = 0u32;
        let mut mobile_t = 0u32;
        for (index, atom) in structure.atoms.iter().enumerate() {
            if let Some(entry) = heavy_entry(atom.isotope, &atom.element) {
                entries.entry(index as u32).or_default().push_str(&entry);
            }
        }
        for (carrier, (d, t)) in &structure.isotopic_h {
            if exchangeable[*carrier] {
                mobile_d += d;
                mobile_t += t;
            } else {
                entries
                    .entry(*carrier as u32)
                    .or_default()
                    .push_str(&h_entry(*t, *d));
            }
        }
        let mut entries: Vec<(u32, String)> = entries.into_iter().collect();
        if entries.is_empty() && mobile_d == 0 && mobile_t == 0 {
            return Ok(None);
        }
        let ranks = isotope_informed_ranks(structure);
        entries.sort_by_key(|(index, _)| ranks[*index as usize]);
        let mut segment = String::from("i");
        for (index, entry) in &entries {
            if segment.len() > 1 {
                segment.push(',');
            }
            segment.push_str(&ranks[*index as usize].to_string());
            segment.push_str(entry);
        }
        if mobile_d > 0 || mobile_t > 0 {
            segment.push_str("/h");
            if mobile_t > 0 {
                segment.push('T');
                if mobile_t > 1 {
                    segment.push_str(&mobile_t.to_string());
                }
            }
            if mobile_d > 0 {
                segment.push('D');
                if mobile_d > 1 {
                    segment.push_str(&mobile_d.to_string());
                }
            }
        }
        segment.push_str(&isotopic_stereo_layer(structure, &self.options, &ranks));
        Ok(Some(segment))
    }
}

/// The isotopic stereo sub-layers (`/t`, `/m`, `/s` after the `/i`
/// entries), the reference's `StereoIsotopic` block (ichiprt1.c
/// 1450–1470): the tetrahedral centres the isotopic hydrogen creates
/// beside the main layer's centres, numbered by the isotopic
/// canonicalization. The layer prints only when the isotopic stereo
/// differs from the main layer's — it always does once an isotopic
/// centre exists — and drops entirely when every listed centre is
/// undefined unless the SUU knob keeps them (`/t2?` under `-SUU`). The
/// `/m` inversion flag prints only when it differs from the main
/// layer's, the `/s` only when the main layer printed none.
fn isotopic_stereo_layer(structure: &Structure, options: &Options, iso_ranks: &[u32]) -> String {
    use crate::canonical;
    if options.no_stereo {
        return String::new();
    }
    let counts = standardization::adjusted_hydrogens(structure);
    let (adjacency, invariants) = canonical::graph_of(structure);
    let mask = canonical::tautomer::endpoint_mask(structure, &counts);
    let no_taut = canonical::tautomer::without_mobile_h(&counts, &mask);
    let groups = canonical::main_canon_groups(structure, &counts);
    let base_ranks = canonical::canonical_ranks(&adjacency, &invariants, &no_taut, &groups);
    let ligand_symmetry =
        canonical::canonical_ranks_and_symmetry(&adjacency, &invariants, &no_taut, &groups).1;
    let emission = canonical::stereo::Emission {
        keep_undefined: options.include_unknown_stereo,
        label_unknown: options.distinct_unknown_undefined,
        allow_at_pseudo: options.stereo_at_zz,
    };
    let keys = isotopic_keys(structure);
    let pass = canonical::isotopic_stereo::centers(
        structure,
        &counts,
        &base_ranks,
        &ligand_symmetry,
        emission.allow_at_pseudo,
    );
    if pass.is_empty() {
        return String::new();
    }
    let tautomeric = canonical::tautomer::mobile_groups(structure, &counts, &base_ranks)
        .iter()
        .any(|group| group.count > group.charge);
    let verdict = canonical::stereo::informed_verdict(
        structure,
        &counts,
        &base_ranks,
        tautomeric,
        options.stereo_at_zz,
        options.do_not_add_h,
    );
    let (ranks, symmetry) = match &verdict {
        Some(verdict) => (verdict.ranks.clone(), verdict.symmetry.clone()),
        _ => (base_ranks.clone(), ligand_symmetry.clone()),
    };
    let main = canonical::stereo::center_states(
        structure,
        &counts,
        &ranks,
        &symmetry,
        &ligand_symmetry,
        emission,
    );
    // The isotopic pass differs from the main layer's stereo once a
    // CHD centre exists or the pass keeps a centre the main layer
    // dropped; then Eql_INChI_Stereo fails and the layer prints.
    let differs = pass
        .iter()
        .any(|center| center.isotopic_hydrogen || !main.iter().any(|m| m.atom == center.atom));
    if !differs {
        return String::new();
    }
    // The rows: every centre of the pass, a main-shaped one with the
    // main layer's parity.
    let mut rows: Vec<(usize, Option<u32>, bool)> = Vec::new();
    for center in &pass {
        let inherited = main.iter().find(|m| m.atom == center.atom);
        let (parity, unknown) = if center.isotopic_hydrogen {
            (center.parity, center.unknown)
        } else {
            (
                inherited.and_then(|m| m.parity),
                inherited.is_some_and(|m| m.unknown),
            )
        };
        rows.push((center.atom, parity, unknown));
    }
    for center in &main {
        if !pass.iter().any(|other| other.atom == center.atom) {
            rows.push((center.atom, center.parity, center.unknown));
        }
    }
    if rows.iter().all(|(_, parity, _)| parity.is_none()) && !emission.keep_undefined {
        return String::new();
    }
    // The isotopic stereo canonicalization numbers the layer and speaks
    // its inversion flag. The flag is the ABSOLUTE centres' alone, as
    // in the main layer — a centre whose equivalent ligands the
    // ISOTOPIC symmetry still equates is relative — and the symmetry
    // is the isotopic one: a deuterium that breaks a ring's flip turns
    // the main layer's relative parities absolute here.
    // The stereo rows carry the geometry value (the machinery composes
    // the ligand permutation): the main centres' from the main rows,
    // the CHD centres' from their read.
    let mut defined_rows: Vec<(usize, Vec<usize>, u32)> = canonical::stereo::center_inputs(
        structure,
        &counts,
        &base_ranks,
        &ligand_symmetry,
        emission.allow_at_pseudo,
        false,
    )
    .into_iter()
    .filter(|(_, ligands, _)| ligands.len() > 1)
    .collect();
    for center in &pass {
        if let Some(value) = center.geometry {
            defined_rows.push((center.atom, center.neighbors.clone(), 2 - value));
        }
    }
    let (numbering, sign) = if defined_rows.is_empty() {
        (iso_ranks.to_vec(), 0)
    } else {
        let (taut_hydrogens, taut_groups): (Vec<u32>, Vec<(u32, Vec<usize>)>) = if tautomeric {
            (
                crate::canonical::tautomer::without_mobile_h(&counts, &mask),
                Vec::new(),
            )
        } else {
            (counts.clone(), groups.clone())
        };
        let verdict = |rows: &[(usize, Vec<usize>, u32)]| {
            canonical::canonical_ranks_isotopic_stereo(
                &adjacency,
                &invariants,
                &taut_hydrogens,
                &taut_groups,
                &keys,
                rows,
            )
        };
        let (ranks, symmetry, (_, _, sign)) = verdict(&defined_rows);
        let absolute: Vec<(usize, Vec<usize>, u32)> = defined_rows
            .iter()
            .filter(|(_, ligands, _)| {
                let mut classes: Vec<u32> =
                    ligands.iter().map(|&ligand| symmetry[ligand]).collect();
                classes.sort_unstable();
                classes.dedup();
                classes.len() == ligands.len()
            })
            .cloned()
            .collect();
        let sign = if absolute.len() == defined_rows.len() {
            sign
        } else if absolute.is_empty() {
            0
        } else {
            verdict(&absolute).2 .2
        };
        (ranks, sign)
    };
    rows.sort_by_key(|(atom, _, _)| numbering[*atom]);
    let first = rows.iter().find_map(|(_, parity, _)| *parity);
    let mut text = String::from("/t");
    for (index, (atom, parity, unknown)) in rows.iter().enumerate() {
        if index > 0 {
            text.push(',');
        }
        let mark = match parity {
            Some(parity) => match first {
                Some(first) if index > 0 && *parity != first => '+',
                _ => '-',
            },
            None if *unknown && emission.label_unknown => 'u',
            None => '?',
        };
        text.push_str(&format!("{}{mark}", numbering[*atom]));
    }
    // The inversion flag prints only when it differs from the main
    // layer's; the stereo type only when the main layer printed none.
    let main_sign = verdict.as_ref().map_or(0, |verdict| verdict.sign);
    if sign != 0 && sign != main_sign {
        text.push_str(&format!("/m{}", u8::from(sign < 0)));
        if main_sign == 0 {
            text.push_str("/s1");
        }
    }
    text
}

/// The isotopically-informed canonical numbering: the reference's
/// second canonicalization (ichican2.c `CanonGraph06`), re-descending
/// from the same base partition as the plain pass, ordered by the
/// pass-1 classes plus the iso keys, and compared at the terminals by
/// the layer-4 iso rows. A marked atom carries a heavy isotope or a
/// fixed isotopic-H load; its key is `(iso_atw_diff, T, D)` with the
/// internal delta — a molfile's raw zero mass difference reads +1
/// (mol2atom.c 588) — the empty key LAST (`EMPTY_ISO_SORT_KEY`).
/// Exchangeable carriers keep their hydrogen in the mobile group and
/// key on the heavy delta alone (ichican2.c 5954-5966). When no
/// pass-1 class splits on a key the reference copies its pass-1
/// numbering, and so does this.
pub fn isotope_informed_ranks(structure: &Structure) -> Vec<u32> {
    let keys = isotopic_keys(structure);
    let (adjacency, invariants) = crate::canonical::graph_of(structure);
    let counts = standardization::adjusted_hydrogens(structure);
    let groups = crate::canonical::main_canon_groups(structure, &counts);
    crate::canonical::canonical_ranks_isotopic(&adjacency, &invariants, &counts, &groups, &keys)
}

/// The isotopic sort keys the second canonicalization ranks by.
fn isotopic_keys(structure: &Structure) -> Vec<Option<crate::canonical::IsoKey>> {
    let exchangeable = exchangeable_sites(structure);
    (0..structure.atoms.len())
        .map(|index| {
            mark_of(structure, index, &exchangeable).map(|(delta, t, d)| {
                let internal = if delta == 0 {
                    1
                } else if delta > 0 {
                    delta + 1
                } else {
                    delta
                };
                (internal, t, d)
            })
        })
        .collect()
}

/// The atom's isotopic mark: `Some((mass delta, T, D))` for a heavy
/// isotope or a fixed isotopic-H carrier, `None` for a plain atom —
/// and the H counts of an exchangeable carrier read zero (the
/// reference's `make_iso_sort_key(iso_atw_diff, 0, 0, 0)` on a
/// tautomeric or isotopic-H-point atom, ichican2.c 5954-5966: its
/// isotopic hydrogen is the mobile group's, not a fixed load). An
/// explicit standard-mass isotope stays marked at delta 0: the
/// reference encodes it as iso_atw_diff +1 (`atw += diff - 1`), a
/// nonzero key that ranks the atom first in its class.
fn mark_of(structure: &Structure, index: usize, exchangeable: &[bool]) -> Option<(i32, u32, u32)> {
    let atom = &structure.atoms[index];
    let explicit = atom.isotope != 0 && atom.element != "H";
    let delta = if explicit {
        atom.isotope as i32 - standard_mass(&atom.element)?
    } else {
        0
    };
    let (d, t) = if exchangeable[index] {
        (0, 0)
    } else {
        structure.isotopic_h.get(&index).copied().unwrap_or((0, 0))
    };
    if !explicit && d == 0 && t == 0 {
        return None;
    }
    Some((delta, t, d))
}

/// The atom's isotopic mark: `Some((mass delta, T, D))` for a heavy
/// isotope or a fixed isotopic-H carrier, `None` for a plain atom.
pub fn isotopic_marks(structure: &Structure) -> Vec<Option<(i32, u32, u32)>> {
    let exchangeable = exchangeable_sites(structure);
    (0..structure.atoms.len())
        .map(|index| mark_of(structure, index, &exchangeable))
        .collect()
}

/// Per atom, whether its isotopic hydrogen reads as exchangeable (the
/// `/i/h` sub-layer rather than a per-carrier entry). A structure
/// carrying no isotopic hydrogen has nothing to decide.
fn exchangeable_sites(structure: &Structure) -> Vec<bool> {
    if structure.isotopic_h.is_empty() {
        return vec![false; structure.atoms.len()];
    }
    let counts = standardization::adjusted_hydrogens(structure);
    crate::canonical::tautomer::exchangeable_h_sites(structure, &counts)
}

/// Whether the aux speaks the `/I:/E:m` isotopic echo: an isotopic
/// mark exists somewhere, the plain equivalence classes are spoken,
/// and NO class mixes distinct marks — the isotopic pass's own
/// equivalence (the reference's bIsotopicAtomEqu ←
/// nConstitEquIsotopicNumbers) then equals the plain one and prints as
/// the `m` repetition mark. A classmate pair split by an isotope
/// (13C vs 12C) collapses the isotopic classes to singletons and the
/// echo stays silent; a mark with no classmate to split (the CD3
/// methyl, the CRU isotope's post-frame-shift singleton) leaves it.
/// `marks_by_canonical` carries the marks in canonical order (the
/// classes' members are canonical numbers).
pub fn isotopic_aux_echo(
    marks_by_canonical: &[Option<(i32, u32, u32)>],
    classes: &[Vec<u32>],
) -> bool {
    if classes.is_empty() || !marks_by_canonical.iter().any(Option::is_some) {
        return false;
    }
    classes.iter().all(|members| {
        let mut marks: Vec<Option<(i32, u32, u32)>> = members
            .iter()
            .map(|&number| {
                marks_by_canonical
                    .get(number as usize - 1)
                    .copied()
                    .flatten()
            })
            .collect();
        marks.sort();
        marks.dedup();
        marks.len() == 1
    })
}

/// The recorded mass minus the element's standard mass, signed —
/// `None` when the atom is the standard isotope or an H (H isotopes
/// ride the carrier).
fn heavy_entry(isotope: u16, element: &str) -> Option<String> {
    if isotope == 0 || element == "H" {
        return None;
    }
    let delta = isotope as i32 - standard_mass(element)?;
    Some(format!("{delta:+}"))
}

fn h_entry(t: u32, d: u32) -> String {
    let mut entry = String::new();
    if t > 0 {
        entry.push('T');
        if t > 1 {
            entry.push_str(&t.to_string());
        }
    }
    if d > 0 {
        entry.push('D');
        if d > 1 {
            entry.push_str(&d.to_string());
        }
    }
    entry
}

/// The element's standard mass for isotope deltas: the reference's
/// `ElData[].nAtMass` — the average atomic mass from the Periodic
/// Chart (util.c), NOT the lowest stable isotope (Br averages to 80
/// and Se to 79; Fe's 56 makes an explicit [56Fe] print `+0`).
fn standard_mass(element: &str) -> Option<i32> {
    Some(match element {
        "H" => 1,
        "He" => 4,
        "Li" => 7,
        "Be" => 9,
        "B" => 11,
        "C" => 12,
        "N" => 14,
        "O" => 16,
        "F" => 19,
        "Ne" => 20,
        "Na" => 23,
        "Mg" => 24,
        "Al" => 27,
        "Si" => 28,
        "P" => 31,
        "S" => 32,
        "Cl" => 35,
        "Ar" => 40,
        "K" => 39,
        "Ca" => 40,
        "Sc" => 45,
        "Ti" => 48,
        "V" => 51,
        "Cr" => 52,
        "Mn" => 55,
        "Fe" => 56,
        "Co" => 59,
        "Ni" => 59,
        "Cu" => 64,
        "Zn" => 65,
        "Ga" => 70,
        "Ge" => 73,
        "As" => 75,
        "Se" => 79,
        "Br" => 80,
        "Kr" => 84,
        "Rb" => 85,
        "Sr" => 88,
        "Y" => 89,
        "Zr" => 91,
        "Nb" => 93,
        "Mo" => 96,
        "Tc" => 98,
        "Ru" => 101,
        "Rh" => 103,
        "Pd" => 106,
        "Ag" => 108,
        "Cd" => 112,
        "In" => 115,
        "Sn" => 119,
        "Sb" => 122,
        "Te" => 128,
        "I" => 127,
        "Xe" => 131,
        "Cs" => 133,
        "Ba" => 137,
        "La" => 139,
        "Ce" => 140,
        "Pr" => 141,
        "Nd" => 144,
        "Pm" => 145,
        "Sm" => 150,
        "Eu" => 152,
        "Gd" => 157,
        "Tb" => 159,
        "Dy" => 163,
        "Ho" => 165,
        "Er" => 167,
        "Tm" => 169,
        "Yb" => 173,
        "Lu" => 175,
        "Hf" => 178,
        "Ta" => 181,
        "W" => 184,
        "Re" => 186,
        "Os" => 190,
        "Ir" => 192,
        "Pt" => 195,
        "Au" => 197,
        "Hg" => 201,
        "Tl" => 204,
        "Pb" => 207,
        "Bi" => 209,
        "Po" => 209,
        "At" => 210,
        "Rn" => 222,
        "Fr" => 223,
        "Ra" => 226,
        "Ac" => 227,
        "Th" => 232,
        "Pa" => 231,
        "U" => 238,
        "Np" => 237,
        "Pu" => 244,
        "Am" => 243,
        "Cm" => 247,
        "Bk" => 247,
        "Cf" => 251,
        "Es" => 252,
        "Fm" => 257,
        "Md" => 258,
        "No" => 259,
        "Lr" => 260,
        "Rf" => 261,
        "Db" => 270,
        "Sg" => 269,
        "Bh" => 270,
        "Hs" => 270,
        "Mt" => 278,
        "Ds" => 281,
        "Rg" => 281,
        "Cn" => 285,
        "Nh" => 278,
        "Fl" => 289,
        "Mc" => 289,
        "Lv" => 293,
        "Ts" => 297,
        "Og" => 294,
        _ => return None,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::graph::AtomRecord;

    fn atom(element: &str, h_count: u32, isotope: u16) -> AtomRecord {
        AtomRecord {
            element: element.to_string(),
            h_count,
            h_pinned: false,
            valence_code: 0,
            charge: 0,
            isotope,
        }
    }

    fn structure(atoms: Vec<AtomRecord>, bonds: Vec<(usize, usize, u32)>) -> Structure {
        Structure {
            atoms,
            bonds,
            ..Default::default()
        }
    }

    #[test]
    fn heavy_deltas_are_signed_against_the_standard_mass() {
        // Oracle battery: [18OH2] -> i1+2; [125IH] -> i1-2;
        // [13CH4] -> i1+1 (fixtures breadth2-1116/1073/c13-methane).
        let s = structure(vec![atom("O", 2, 18)], vec![]);
        assert_eq!(
            IsotopeLayer::with_options(crate::options::Options::default())
                .emit(&s)
                .unwrap()
                .as_deref(),
            Some("i1+2")
        );

        let s = structure(vec![atom("I", 1, 125)], vec![]);
        assert_eq!(
            IsotopeLayer::with_options(crate::options::Options::default())
                .emit(&s)
                .unwrap()
                .as_deref(),
            Some("i1-2")
        );

        let s = structure(vec![atom("C", 4, 13)], vec![]);
        assert_eq!(
            IsotopeLayer::with_options(crate::options::Options::default())
                .emit(&s)
                .unwrap()
                .as_deref(),
            Some("i1+1")
        );
    }

    #[test]
    fn folded_deuterium_reads_per_carrier_and_mobile() {
        // CD3OD (oracle battery): fixed D3 on the carbon rank plus one
        // on the oxygen rank — i1D3,2D. Water's D2 rides the mobile
        // aggregate — i/hD2 (fixture identity/d2o).
        let mut s = structure(vec![atom("C", 0, 0), atom("O", 1, 0)], vec![(0, 1, 1)]);
        s.isotopic_h.insert(0, (3, 0));
        s.isotopic_h.insert(1, (1, 0));
        assert_eq!(
            IsotopeLayer::with_options(crate::options::Options::default())
                .emit(&s)
                .unwrap()
                .as_deref(),
            Some("i1D3,2D")
        );

        let mut s = structure(vec![atom("O", 2, 0)], vec![]);
        s.isotopic_h.insert(0, (2, 0));
        assert_eq!(
            IsotopeLayer::with_options(crate::options::Options::default())
                .emit(&s)
                .unwrap()
                .as_deref(),
            Some("i/hD2")
        );
    }

    #[test]
    fn entries_sort_by_canonical_rank_not_atom_order() {
        // fixture identity/breadth2-1984: i1D,2D,3D,4D — the recorded
        // carriers sit at ranks 1..4 in rank order, not input order.
        let mut s = structure(
            vec![
                atom("C", 1, 0),
                atom("C", 1, 0),
                atom("C", 1, 0),
                atom("C", 1, 0),
            ],
            vec![(0, 1, 2), (1, 2, 1), (2, 3, 1), (3, 0, 1)],
        );
        s.isotopic_h.insert(2, (1, 0));
        s.isotopic_h.insert(0, (1, 0));
        s.isotopic_h.insert(3, (1, 0));
        s.isotopic_h.insert(1, (1, 0));
        assert_eq!(
            IsotopeLayer::with_options(crate::options::Options::default())
                .emit(&s)
                .unwrap()
                .as_deref(),
            Some("i1D,2D,3D,4D")
        );
    }

    #[test]
    fn tritium_precedes_deuterium_and_counts_append() {
        // Oracle battery CD2HOT: i1TD2,2D; T2O: i/hT2.
        let mut s = structure(vec![atom("C", 0, 0), atom("O", 1, 0)], vec![(0, 1, 1)]);
        s.isotopic_h.insert(0, (2, 1));
        s.isotopic_h.insert(1, (1, 0));
        assert_eq!(
            IsotopeLayer::with_options(crate::options::Options::default())
                .emit(&s)
                .unwrap()
                .as_deref(),
            Some("i1TD2,2D")
        );

        let mut s = structure(vec![atom("O", 2, 0)], vec![]);
        s.isotopic_h.insert(0, (0, 2));
        assert_eq!(
            IsotopeLayer::with_options(crate::options::Options::default())
                .emit(&s)
                .unwrap()
                .as_deref(),
            Some("i/hT2")
        );
    }

    #[test]
    fn the_hydrogen_fold_makes_explicit_h_invisible_to_the_skeleton() {
        // D2O parses to ONE atom: the D's fold onto the oxygen —
        // /h h1H2 (isotope-blind) and the /c layer goes silent.
        let molfile = "d2o\n  gem\n\n  3  2  0  0  0  0  0  0  0  0999 V2000\n    0.0000    0.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0  0\n    0.0000    0.0000    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0  0\n  1  2  1  0\n  1  3  1  0\nM  ISO  2   2   2   3   2\nM  END\n";
        let mut s = crate::molfile::parse(molfile).unwrap();
        s.fold_explicit_hydrogens();
        assert_eq!(s.atoms.len(), 1);
        assert_eq!(s.atoms[0].h_count, 2);
        assert_eq!(s.isotopic_h.get(&0), Some(&(2, 0)));
        assert_eq!(s.bonds.len(), 0);
    }
}
