//! Double-bond stereo (`/b`) — M4 slice 2, decoded from oracle
//! probes and the reference's `set_stereo_bonds_parity` /
//! `half_stereo_bond_parity` (ichister.c). Candidacy is the reference
//! walk's: the element window (`bCanAtomHaveAStereoBond` — C, Si, Ge
//! neutral; N neutral or +1), the `MIN/MAX_NUM_STEREO_BOND_NEIGH`
//! range, the `c_point` rejection, the tautomeric alternation state,
//! the ring gate and the symmetric-end prune all live in
//! [`super::stereo_walk::stereo_bond_marks`] — the same port the
//! coordinate-free aux numbering runs. Over the candidates, an end's
//! ligands are the heavy neighbors besides the partner, at most one
//! implicit hydrogen, and — at an end with a single heavy ligand and
//! no hydrogen (=N–R: the oxime, imine, hydrazone and azo ends) — the
//! lone pair the reference synthesizes as the third attachment
//! ("implicit H or lone pair"). Each end contributes a HALF-PARITY —
//! the cyclic order of the bond direction, the end's reference
//! attachment (the smallest canonical number: the synthesized one, 0,
//! always) and its other — and the sign is + when the two halves
//! agree, − when they differ ([`half_parity`]).
//! An end with no heavy ligand (=NH: hydrogen and lone pair) is the
//! reference's UNDEFINED parity, printed `?` beside a defined bond.
//! Equivalent ligands (one symmetry class) go through the reference's
//! calculated removal with the centres ([`super::non_stereo`]): a
//! bond whose two equivalent ligands prove identical loses its parity,
//! one whose branches a stereo element tells apart keeps it. The
//! segment lists each pair with the endpoint ranks descending; /b
//! comes between /p and /t.
//!
//! A cumulene chain is one stereo bond spanning its `=C=` middle
//! atoms (the reference's `chain_length`; at most two). An odd chain
//! is an allene: a stereocentre at its middle atom, printed in `/t`
//! ([`super::stereo`]) — its parity is the two ends' half-parities
//! joined through a triple product along the axis, which a flat
//! drawing leaves near zero, the geometry not well defined, so a
//! laid allene reads UNDEFINED (`?`) and a drawn 3D one is a port yet
//! to make. An even chain is a long stereogenic bond, joined like a
//! double bond. The candidate walk registers a chain by its two END
//! atoms; a mark that is no bond of the structure is one.
//!
//! Non-defined members: a crossed/either code (3 or 4) on the double
//! bond marks UNKNOWN parity — labelled `u` under the SLUUD knob and
//! `?` otherwise; a stereogerm whose drawn sides are degenerate is
//! UNDEFINED (`?`). Both ride along a group that holds at least one
//! well-defined bond, and an all-non-defined group drops unless the
//! SUU knob keeps it (the probes: `-SUU` on the collinear/crossed
//! butene records `b4-3?`, `-SUU -SLUUD` records `b4-3u`).

use super::non_stereo::Topology;
use super::stereo::Emission;
use crate::graph::Structure;

/// One ligand of a double-bond end: its canonical number (the
/// reference-ligand pick) and, for heavy ligands, its drawn position.
#[derive(Clone, Copy)]
struct Ligand {
    number: u32,
    position: Option<(f64, f64)>,
}

/// The implicit hydrogen — never a reference attachment.
const HYDROGEN: Ligand = Ligand {
    number: u32::MAX,
    position: None,
};

/// The lone pair at an end with nothing but its single heavy ligand.
const LONE_PAIR: Ligand = Ligand {
    number: u32::MAX,
    position: None,
};

/// The derived `/b` segment over the resolved bond table: the centres
/// and the bonds perceived together through the calculated removal
/// ([`super::stereo::perceive`]).
pub fn segments(
    structure: &Structure,
    counts: &[u32],
    ranks: &[u32],
    symmetry: &[u32],
    emission: Emission,
) -> Vec<(char, String)> {
    let perception =
        super::stereo::perceive(structure, counts, ranks, symmetry, emission.allow_at_pseudo);
    render(ranks, &perception.bonds, emission)
}

/// The candidate double bonds with their drawn parity states — the
/// removal passes' bond table. The candidate marks are the reference
/// walk's product — the element window, the charge-point rejection,
/// the tautomeric alternation state and the symmetric-end prune all
/// live in [`super::stereo_walk::stereo_bond_marks`]. A crossed/either
/// code is UNKNOWN, never geometry; a frame-shift-moved double bond
/// reads no stereo at all (the reference's both-slots-one-sign state
/// falls through the pointed-edge z read — its type hits the switch's
/// default, ZTYPE_NONE); a degenerate drawing is UNDEFINED.
pub(crate) fn states(
    structure: &Structure,
    counts: &[u32],
    ranks: &[u32],
    symmetry: &[u32],
) -> Vec<(Topology, Option<super::non_stereo::Parity>)> {
    use super::non_stereo::Parity;
    let mut out = Vec::new();
    let mut marks: Option<Vec<(usize, usize)>> = None;
    for (index, &(from, to, kind)) in structure.bonds.iter().enumerate() {
        if kind != 2 {
            continue;
        }
        let marks = marks.get_or_insert_with(|| {
            crate::canonical::stereo_walk::stereo_bond_marks(structure, counts, ranks, symmetry)
        });
        if !marks
            .iter()
            .any(|&(left, right)| (left == from && right == to) || (left == to && right == from))
        {
            continue;
        }
        let code = structure.stereo_bonds.get(&index).copied();
        if crate::graph::is_moved_stereo(code.unwrap_or(0)) {
            continue;
        }
        let topology = Topology::double(from, to);
        let parity = if matches!(code, Some(3 | 4)) {
            if !both_ends_substitutable(structure, counts, ranks, topology) {
                continue;
            }
            Parity::Unknown
        } else {
            match stereogerm(structure, counts, ranks, topology) {
                Stereogerm::None => continue,
                Stereogerm::Undefined => Parity::Undefined,
                Stereogerm::Drawn {
                    left_odd,
                    right_odd,
                } => Parity::Defined(u32::from(left_odd != right_odd)),
            }
        };
        out.push((topology, Some(parity)));
    }
    // The cumulene chains: the walk registered each by its two end
    // atoms, which are no bond of the structure.
    let Some(marks) = marks else {
        return out;
    };
    for &(left, right) in &marks {
        if structure
            .bonds
            .iter()
            .any(|&(from, to, _)| (from == left && to == right) || (from == right && to == left))
        {
            continue;
        }
        let Some((topology, chain)) = chain_topology(structure, counts, left, right) else {
            continue;
        };
        let codes: Vec<Option<u8>> = chain
            .iter()
            .map(|&index| structure.stereo_bonds.get(&index).copied())
            .collect();
        if codes
            .iter()
            .any(|&code| crate::graph::is_moved_stereo(code.unwrap_or(0)))
        {
            continue;
        }
        let parity = if codes.iter().any(|code| matches!(code, Some(3 | 4))) {
            if !both_ends_substitutable(structure, counts, ranks, topology) {
                continue;
            }
            Parity::Unknown
        } else {
            match stereogerm(structure, counts, ranks, topology) {
                Stereogerm::None => continue,
                // An allene's join is a triple product along the axis:
                // a flat drawing leaves it near zero, the geometry not
                // well defined.
                _ if topology.chain % 2 == 1 => Parity::Undefined,
                Stereogerm::Undefined => Parity::Undefined,
                Stereogerm::Drawn {
                    left_odd,
                    right_odd,
                } => Parity::Defined(u32::from(left_odd != right_odd)),
            }
        };
        out.push((topology, Some(parity)));
    }
    out
}

/// The cumulene chain between two end atoms the candidate walk
/// registered: its topology and the bonds along it. The walk has
/// already accepted the chain; this only recovers its middle atoms.
fn chain_topology(
    structure: &Structure,
    counts: &[u32],
    left: usize,
    right: usize,
) -> Option<(Topology, Vec<usize>)> {
    let bonds_of = |atom: usize| -> Vec<(usize, usize)> {
        structure
            .bonds
            .iter()
            .enumerate()
            .filter_map(|(index, &(from, to, kind))| {
                let other = if from == atom {
                    to
                } else if to == atom {
                    from
                } else {
                    return None;
                };
                Some((other, if kind == 2 { index } else { usize::MAX }))
            })
            .collect()
    };
    let middle = |atom: usize| -> bool {
        counts[atom] == 0 && {
            let bonds = bonds_of(atom);
            bonds.len() == 2 && bonds.iter().all(|&(_, index)| index != usize::MAX)
        }
    };
    let mut chain = Vec::new();
    let mut middles = Vec::new();
    let (mut cursor, mut back) = (left, None);
    loop {
        if cursor == right {
            break;
        }
        let onward = bonds_of(cursor).into_iter().find(|&(next, index)| {
            Some(next) != back && index != usize::MAX && (next == right || middle(next))
        })?;
        if onward.0 != right && !middle(onward.0) {
            return None;
        }
        chain.push(onward.1);
        if onward.0 == right {
            break;
        }
        middles.push(onward.0);
        back = Some(cursor);
        cursor = onward.0;
    }
    if middles.is_empty() || middles.len() > 2 {
        return None;
    }
    let faces = [
        (left, middles[0]),
        (right, *middles.last().expect("a chain")),
    ];
    let mut padded = [0, 0];
    padded[..middles.len()].copy_from_slice(&middles);
    Some((
        Topology {
            faces,
            middles: padded,
            chain: middles.len() as u8,
        },
        chain,
    ))
}

/// The `/b` segment over a resolved bond table.
pub(crate) fn render(
    ranks: &[u32],
    states: &[(Topology, Option<super::non_stereo::Parity>)],
    emission: Emission,
) -> Vec<(char, String)> {
    use super::non_stereo::Parity;
    let mut defined: Vec<(u32, u32, char)> = Vec::new();
    let mut unknown: Vec<(u32, u32, char)> = Vec::new();
    let mut undefined: Vec<(u32, u32)> = Vec::new();
    for &(topology, state) in states {
        if topology.allene_center().is_some() {
            continue; // printed in /t, at the chain's middle atom
        }
        let (from, to) = topology.ends();
        let pair = (ranks[from].max(ranks[to]), ranks[from].min(ranks[to]));
        match state {
            Some(Parity::Defined(odd)) => {
                defined.push((pair.0, pair.1, if odd == 1 { '-' } else { '+' }));
            }
            Some(Parity::Unknown) => unknown.push((
                pair.0,
                pair.1,
                if emission.label_unknown { 'u' } else { '?' },
            )),
            Some(Parity::Undefined) => undefined.push(pair),
            None => {}
        }
    }
    if defined.is_empty() && !emission.keep_undefined {
        // No well-defined bond parity: the group drops unless SUU
        // keeps the unknown/undefined members.
        return Vec::new();
    }
    let mut bonds: Vec<(u32, u32, char)> = defined;
    bonds.extend(unknown);
    bonds.extend(undefined.into_iter().map(|(hi, lo)| (hi, lo, '?')));
    if bonds.is_empty() {
        return Vec::new();
    }
    bonds.sort_unstable();
    let text: String = bonds
        .iter()
        .map(|(hi, lo, sign)| format!("{hi}-{lo}{sign}"))
        .collect::<Vec<_>>()
        .join(",");
    vec![('b', format!("b{text}"))]
}

/// The stereogerm verdict for one CANDIDATE double bond. The walk in
/// [`super::stereo_walk::stereo_bond_marks`] has already settled the
/// candidature — the element window, the charge points, the
/// tautomeric alternation state, the ring gate and the symmetric-end
/// prune — so this only reads the ligands and their drawn directions.
/// Equivalent ligands are the calculated removal's question
/// ([`super::non_stereo`]), not this read's.
enum Stereogerm {
    /// The ends do not carry two readable ligands apiece, or a heavy
    /// ligand has no coordinates (the unlaid contract).
    None,
    /// The reference's UNDEFINED parity: a degenerate drawing, or an
    /// end with no drawn ligand (=NH — hydrogen and lone pair only).
    Undefined,
    /// Both ends' half-parities: each ODD when its reference
    /// attachment precedes the other counterclockwise from the bond.
    Drawn { left_odd: bool, right_odd: bool },
}

/// The reference's geometry floor (ichister.c): a bond or a synthesized
/// direction shorter than this, or two attachments this close in
/// direction, leaves the parity UNDEFINED.
const MIN_BOND_LEN: f64 = 0.000001;
const MIN_SINE: f64 = 0.03;

fn both_ends_substitutable(
    structure: &Structure,
    counts: &[u32],
    ranks: &[u32],
    topology: Topology,
) -> bool {
    let [(a, partner_a), (b, partner_b)] = topology.faces;
    end_ligands(structure, counts, ranks, a, partner_a).is_some()
        && end_ligands(structure, counts, ranks, b, partner_b).is_some()
}

fn stereogerm(
    structure: &Structure,
    counts: &[u32],
    ranks: &[u32],
    topology: Topology,
) -> Stereogerm {
    let [(a, partner_a), (b, partner_b)] = topology.faces;
    let left = end_ligands(structure, counts, ranks, a, partner_a);
    let right = end_ligands(structure, counts, ranks, b, partner_b);
    let (left, right) = match (left, right) {
        (Some(left), Some(right)) => (left, right),
        _ => return Stereogerm::None,
    };
    let Some(end_a) = structure.positions.get(a).copied() else {
        return Stereogerm::None;
    };
    let Some(end_b) = structure.positions.get(b).copied() else {
        return Stereogerm::None;
    };
    let Some(facing_a) = structure.positions.get(partner_a).copied() else {
        return Stereogerm::None;
    };
    let Some(facing_b) = structure.positions.get(partner_b).copied() else {
        return Stereogerm::None;
    };
    let Some(left_odd) = half_parity(end_a, facing_a, &left) else {
        return Stereogerm::None;
    };
    let Some(right_odd) = half_parity(end_b, facing_b, &right) else {
        return Stereogerm::None;
    };
    let (Some(left_odd), Some(right_odd)) = (left_odd, right_odd) else {
        return Stereogerm::Undefined;
    };
    Stereogerm::Drawn {
        left_odd,
        right_odd,
    }
}

/// One end's half of the bond parity — the reference's
/// `half_stereo_bond_parity` over the drawn directions (ichister.c),
/// normalized the way `parity_of_mapped_half_bond` orders it: the
/// end's attachments are its heavy ligands plus — when it has a single
/// one — the synthesized third ("implicit H or lone pair", opposite the
/// bisector of the bond and the ligand). The reference attachment R is
/// the one with the smallest canonical number (the synthesized one, 0,
/// always), O the other; the half is ODD when R precedes O
/// counterclockwise from the bond direction. So drawn, the model needs
/// no separate reference-ligand rule: the hydrogen end of a
/// trisubstituted alkene reads through its synthesized hydrogen, a
/// ligand crossing the axis beyond the far atom keeps its side (the
/// cyclic order is unchanged), and two proper trigonal ligands of one
/// end order by their canonical numbers. Two attachments within
/// MIN_SINE of one direction leave the half UNDEFINED.
///
/// Outer `None`: a heavy ligand without coordinates (the unlaid
/// contract). Inner `None`: the UNDEFINED parity.
fn half_parity(
    end: (f64, f64),
    partner: (f64, f64),
    ligands: &[Ligand; 2],
) -> Option<Option<bool>> {
    let unit = |from: (f64, f64), to: (f64, f64)| -> Option<(f64, f64)> {
        let (dx, dy) = (to.0 - from.0, to.1 - from.1);
        let length = dx.hypot(dy);
        (length.is_finite() && length >= MIN_BOND_LEN).then_some((dx / length, dy / length))
    };
    let Some(bond) = unit(end, partner) else {
        return Some(None);
    };
    let mut attachments: Vec<(u32, (f64, f64))> = Vec::new();
    for ligand in ligands {
        if ligand.number == u32::MAX {
            continue; // the implicit hydrogen / the lone pair
        }
        let position = ligand.position?;
        let Some(direction) = unit(end, position) else {
            return Some(None);
        };
        attachments.push((ligand.number, direction));
    }
    if attachments.is_empty() {
        return Some(None); // =NH: nothing drawn to read
    }
    if attachments.len() == 1 {
        let (dx, dy) = (
            -(bond.0 + attachments[0].1 .0),
            -(bond.1 + attachments[0].1 .1),
        );
        let length = dx.hypot(dy);
        if !length.is_finite() || length < MIN_SINE {
            return Some(None);
        }
        attachments.push((0, (dx / length, dy / length)));
    }
    // Any two of the three directions nearly coincident: the relative
    // angles are undefined.
    for (first, second) in [
        (bond, attachments[0].1),
        (attachments[0].1, attachments[1].1),
        (attachments[1].1, bond),
    ] {
        let separation = (first.0 - second.0).hypot(first.1 - second.1);
        if !separation.is_finite() || separation < MIN_SINE {
            return Some(None);
        }
    }
    attachments.sort_by_key(|(rank, _)| *rank);
    let turn = |direction: (f64, f64)| {
        (direction.1.atan2(direction.0) - bond.1.atan2(bond.0)).rem_euclid(std::f64::consts::TAU)
    };
    Some(Some(turn(attachments[0].1) < turn(attachments[1].1)))
}

/// One end's ligands beside the partner: the heavy neighbors, at most
/// one implicit hydrogen, and — at an end with a spare valence for one
/// (=N–X, the reference's "implicit H or lone pair" third attachment)
/// — the lone pair. The candidate walk has already confined the ends
/// to the reference's window, so exactly two ligands come out of a
/// readable end.
fn end_ligands(
    structure: &Structure,
    counts: &[u32],
    ranks: &[u32],
    atom: usize,
    other: usize,
) -> Option<[Ligand; 2]> {
    let mut ligands: Vec<Ligand> = structure
        .bonds
        .iter()
        .filter_map(|&(from, to, _)| {
            let neighbor = if from == atom && to != other {
                Some(to)
            } else if to == atom && from != other {
                Some(from)
            } else {
                None
            }?;
            Some(Ligand {
                number: ranks[neighbor],
                position: structure.positions.get(neighbor).copied(),
            })
        })
        .collect();
    let hydrogen = counts[atom];
    // Two hydrogens are two identical ligands (=CH2, =NH2).
    if hydrogen > 1 {
        return None;
    }
    if hydrogen == 1 {
        ligands.push(HYDROGEN);
    }
    // The lone pair: a neutral trivalent N (two bonds to its partner
    // and one more, or one plus a hydrogen) keeps one.
    let order: u32 = structure
        .bonds
        .iter()
        .filter_map(|&(from, to, kind)| (from == atom || to == atom).then_some(kind))
        .sum();
    let lone_pair = structure.atoms[atom].element == "N"
        && structure.atoms[atom].charge == 0
        && order + hydrogen == 3
        && ligands.len() < 2;
    if lone_pair {
        ligands.push(LONE_PAIR);
    }
    if ligands.len() != 2 {
        return None;
    }
    Some([ligands[0], ligands[1]])
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::graph::AtomRecord;

    fn atom(element: &str, h_count: u32) -> AtomRecord {
        AtomRecord {
            element: element.to_string(),
            h_count,
            h_pinned: false,
            valence_code: 0,
            isotope: 0,
            charge: 0,
        }
    }

    fn butene(coords: Vec<(f64, f64)>) -> Structure {
        Structure {
            atoms: vec![atom("C", 3), atom("C", 1), atom("C", 1), atom("C", 3)],
            bonds: vec![(0, 1, 1), (1, 2, 2), (2, 3, 1)],
            stereo_bonds: Default::default(),
            positions: coords,
            isotopic_h: Default::default(),
            folded_h: Vec::new(),
            protons_hard_moved: false,
            free_protons: 0,
            ride_marks: Vec::new(),
            fold_source: Vec::new(),
            taut_ext: Default::default(),
            chiral_flag: false,
            polymer: None,
            smiles_parities: Default::default(),
            bond_directions: Default::default(),
        }
    }

    #[test]
    fn trans_and_cis_2_butene_match_the_oracle_signs() {
        // Oracle: trans -> b4-3+, cis -> b4-3- over ranks [1,3,4,2].
        let ranks = [1u32, 3, 4, 2];
        // The methyls 0/3 and the alkene carbons 1/2 are the two orbits.
        let symmetry = [1u32, 3, 3, 1];
        let trans = butene(vec![
            (12.0, 85.0),
            (60.0, 50.0),
            (120.0, 50.0),
            (168.0, 15.0),
        ]);
        assert_eq!(
            segments(
                &trans,
                &[3, 1, 1, 3],
                &ranks,
                &symmetry,
                crate::canonical::stereo::Emission::default()
            ),
            vec![('b', "b4-3+".to_string())]
        );
        let cis = butene(vec![
            (12.0, 15.0),
            (60.0, 50.0),
            (120.0, 50.0),
            (168.0, 15.0),
        ]);
        assert_eq!(
            segments(
                &cis,
                &[3, 1, 1, 3],
                &ranks,
                &symmetry,
                crate::canonical::stereo::Emission::default()
            ),
            vec![('b', "b4-3-".to_string())]
        );
    }

    fn laid(
        atoms: Vec<(&str, u32)>,
        bonds: Vec<(usize, usize, u32)>,
        positions: Vec<(f64, f64)>,
    ) -> Structure {
        Structure {
            atoms: atoms
                .into_iter()
                .map(|(element, hydrogens)| atom(element, hydrogens))
                .collect(),
            bonds,
            stereo_bonds: Default::default(),
            positions,
            isotopic_h: Default::default(),
            folded_h: Vec::new(),
            protons_hard_moved: false,
            free_protons: 0,
            ride_marks: Vec::new(),
            fold_source: Vec::new(),
            taut_ext: Default::default(),
            chiral_flag: false,
            polymer: None,
            smiles_parities: Default::default(),
            bond_directions: Default::default(),
        }
    }

    #[test]
    fn symmetric_ends_are_not_stereogenic() {
        // Tetramethylethene: each end carries two methyls of one
        // symmetry class. The oracle records no /b.
        let structure = laid(
            vec![("C", 0), ("C", 0), ("C", 3), ("C", 3), ("C", 3), ("C", 3)],
            vec![(0, 1, 2), (0, 2, 1), (0, 3, 1), (1, 4, 1), (1, 5, 1)],
            vec![
                (0.0, 0.0),
                (2.0, 0.0),
                (-1.0, 1.0),
                (-1.0, -1.0),
                (3.0, 1.0),
                (3.0, -1.0),
            ],
        );
        assert!(segments(
            &structure,
            &[0, 0, 3, 3, 3, 3],
            &[1, 2, 3, 4, 5, 6],
            &[1, 2, 3, 3, 5, 5],
            crate::canonical::stereo::Emission::default()
        )
        .is_empty());
    }

    #[test]
    fn the_lone_pair_end_is_a_stereogerm() {
        // Acetaldoxime, the oxime oxygen cis to the methyl: the =N–O
        // end's ligands are the oxygen and the lone pair the
        // reference synthesizes ("implicit H or lone pair").
        let structure = laid(
            vec![("C", 3), ("C", 1), ("N", 0), ("O", 1)],
            vec![(0, 1, 1), (1, 2, 2), (2, 3, 1)],
            vec![(0.0, 1.0), (1.0, 0.0), (3.0, 0.0), (4.0, 1.0)],
        );
        assert_eq!(
            segments(
                &structure,
                &[3, 1, 0, 1],
                &[1, 2, 3, 4],
                &[1, 2, 3, 4],
                crate::canonical::stereo::Emission::default()
            ),
            vec![('b', "b3-2-".to_string())]
        );
    }

    #[test]
    fn the_hydrogen_imine_end_is_the_undefined_parity() {
        // Ethanimine: the =NH end has only its hydrogen and lone pair
        // — no drawn reference ligand. The oracle prints it `?` under
        // -SUU and drops an all-undefined group otherwise.
        let structure = laid(
            vec![("C", 3), ("C", 1), ("N", 1)],
            vec![(0, 1, 1), (1, 2, 2)],
            vec![(0.0, 1.0), (1.0, 0.0), (3.0, 0.0)],
        );
        let counts = [3u32, 1, 1];
        let ranks = [1u32, 2, 3];
        assert!(segments(
            &structure,
            &counts,
            &ranks,
            &ranks,
            crate::canonical::stereo::Emission::default()
        )
        .is_empty());
        assert_eq!(
            segments(
                &structure,
                &counts,
                &ranks,
                &ranks,
                crate::canonical::stereo::Emission {
                    keep_undefined: true,
                    ..crate::canonical::stereo::Emission::default()
                }
            ),
            vec![('b', "b3-2?".to_string())]
        );
    }

    #[test]
    fn the_hydrogen_end_reads_through_its_synthesized_direction() {
        // 3-methyl-2-pentene, the gem's own laid drawing (the oracle:
        // b6-4-). The left end's reference attachment is its synthesized
        // hydrogen — opposite the bisector of the bond and the methyl —
        // so the end's half-parity is the hydrogen's, not the methyl's
        // the heavy ligands alone would show the other relation.
        let structure = laid(
            vec![("C", 3), ("C", 1), ("C", 0), ("C", 3), ("C", 2), ("C", 3)],
            vec![(0, 1, 1), (1, 2, 2), (2, 3, 1), (2, 4, 1), (4, 5, 1)],
            vec![
                (72.0, -43.0),
                (72.0, 17.0),
                (132.0, 17.0),
                (132.0, 77.0),
                (192.0, 62.0),
                (252.0, 62.0),
            ],
        );
        let counts = [3u32, 1, 0, 3, 2, 3];
        // Canonical numbers c1-4-6(3)5-2 over the input order.
        let numbers = [1u32, 4, 6, 3, 5, 2];
        assert_eq!(
            segments(
                &structure,
                &counts,
                &numbers,
                &numbers,
                crate::canonical::stereo::Emission::default()
            ),
            vec![('b', "b6-4-".to_string())]
        );
        // Both ends heavy-only (a tetrasubstituted alkene): no light
        // reference anywhere, the heavy relation stands.
        let tetra = laid(
            vec![
                ("C", 3),
                ("C", 0),
                ("C", 0),
                ("C", 3),
                ("C", 2),
                ("C", 3),
                ("F", 0),
            ],
            vec![
                (0, 1, 1),
                (1, 2, 2),
                (2, 3, 1),
                (2, 4, 1),
                (4, 5, 1),
                (1, 6, 1),
            ],
            vec![
                (72.0, -43.0),
                (72.0, 17.0),
                (132.0, 17.0),
                (132.0, 77.0),
                (192.0, 62.0),
                (252.0, 62.0),
                (72.0, 77.0),
            ],
        );
        assert_eq!(
            segments(
                &tetra,
                &[3, 0, 0, 3, 2, 3, 0],
                &[1, 4, 6, 3, 5, 2, 7],
                &[1, 2, 3, 4, 5, 6, 7],
                crate::canonical::stereo::Emission::default()
            ),
            vec![('b', "b6-4+".to_string())]
        );
    }

    #[test]
    fn a_ligand_on_the_axis_keeps_its_side() {
        // The gem's C(Br)(Et)=C(Et)CH2Cl drawing: one ligand of the
        // right end sits exactly on the bond axis beyond the far atom.
        // The reference's cyclic order is unchanged as a ligand crosses
        // the axis there, so the ligand keeps the side it came from and
        // the bond reads b7-6+ (the oracle).
        let structure = laid(
            vec![
                ("C", 3),
                ("C", 2),
                ("C", 1),
                ("C", 0),
                ("C", 2),
                ("C", 3),
                ("C", 2),
                ("Cl", 0),
                ("Br", 0),
            ],
            vec![
                (0, 1, 1),
                (1, 2, 1),
                (2, 3, 2),
                (3, 4, 1),
                (4, 5, 1),
                (3, 6, 1),
                (6, 7, 1),
                (2, 8, 1),
            ],
            vec![
                (12.0, 57.0),
                (137.0, -3.0),
                (132.0, 57.0),
                (192.0, 62.0),
                (197.0, 2.0),
                (312.0, 17.0),
                (252.0, 67.0),
                (312.0, 67.0),
                (192.0, 12.0),
            ],
        );
        let numbers = [2u32, 4, 7, 6, 3, 1, 5, 9, 8];
        assert_eq!(
            segments(
                &structure,
                &[3, 2, 0, 0, 2, 3, 2, 0, 0],
                &numbers,
                &numbers,
                crate::canonical::stereo::Emission::default()
            ),
            vec![('b', "b7-6+".to_string())]
        );
    }

    #[test]
    fn charged_and_non_stereo_elements_are_no_ends() {
        // The reference's element table: a phosphoryl end (C=P–C) and
        // a carbonyl oxygen end never carry a stereogenic bond.
        let phosphorus = laid(
            vec![("C", 3), ("C", 1), ("P", 0), ("C", 3)],
            vec![(0, 1, 1), (1, 2, 2), (2, 3, 1)],
            vec![(0.0, 1.0), (1.0, 0.0), (3.0, 0.0), (4.0, 1.0)],
        );
        assert!(segments(
            &phosphorus,
            &[3, 1, 0, 3],
            &[1, 2, 3, 4],
            &[1, 2, 3, 4],
            crate::canonical::stereo::Emission::default()
        )
        .is_empty());
    }

    #[test]
    fn non_finite_coordinates_carry_no_stereo() {
        // A corrupt writer can emit NaN coordinate fields; every NaN
        // relation reads false and the sign would fall through to '+'
        // (the fuzz-era breadth5-289/290 divergence, chemomer#156).
        // The oracle records no /b for such geometry.
        let nan = f64::NAN;
        let structure = butene(vec![(nan, nan), (nan, nan), (nan, nan), (nan, nan)]);
        assert!(segments(
            &structure,
            &[3, 1, 1, 3],
            &[1, 3, 4, 2],
            &[1, 3, 3, 1],
            crate::canonical::stereo::Emission::default()
        )
        .is_empty());
    }

    #[test]
    fn terminal_methylene_is_not_stereogenic() {
        // Propene: the =CH2 end carries two identical H.
        let structure = Structure {
            atoms: vec![atom("C", 3), atom("C", 1), atom("C", 2)],
            bonds: vec![(0, 1, 1), (1, 2, 2)],
            stereo_bonds: Default::default(),
            positions: vec![(12.0, 22.0), (72.0, 50.0), (132.0, 50.0)],
            isotopic_h: Default::default(),
            folded_h: Vec::new(),
            protons_hard_moved: false,
            free_protons: 0,
            ride_marks: Vec::new(),
            fold_source: Vec::new(),
            taut_ext: Default::default(),
            chiral_flag: false,
            polymer: None,
            smiles_parities: Default::default(),
            bond_directions: Default::default(),
        };
        assert!(segments(
            &structure,
            &[3, 1, 2],
            &[1, 2, 3],
            &[1, 2, 3],
            crate::canonical::stereo::Emission::default()
        )
        .is_empty());
    }

    #[test]
    fn crossed_terminal_methylene_emits_no_unknown_parity() {
        // Hexa-1,3-diene with a crossed terminal =CH2 (stereo 3) beside a
        // defined internal double bond: the =CH2 end carries two identical H
        // so the crossed code is ignored (matches the oracle; breadth17-4/9).
        let mut structure = laid(
            vec![("C", 2), ("C", 1), ("C", 1), ("C", 1), ("C", 2), ("C", 3)],
            vec![(0, 1, 2), (1, 2, 1), (2, 3, 2), (3, 4, 1), (4, 5, 1)],
            vec![
                (0.0, 0.0),
                (1.5, 0.0),
                (2.25, 1.299),
                (3.75, 1.299),
                (4.5, 0.0),
                (6.0, 0.0),
            ],
        );
        structure.stereo_bonds.insert(0, 3);
        let ranks = [1u32, 3, 5, 6, 4, 2];
        assert_eq!(
            segments(
                &structure,
                &[2, 1, 1, 1, 2, 3],
                &ranks,
                &ranks,
                crate::canonical::stereo::Emission::default()
            ),
            vec![('b', "b6-5-".to_string())]
        );
        // Crossed =NH imine still emits unknown parity under SUU (H + lone pair).
        let mut imine = laid(
            vec![("C", 3), ("C", 1), ("N", 1)],
            vec![(0, 1, 1), (1, 2, 2)],
            vec![(0.0, 0.0), (1.5, 0.0), (2.25, 1.299)],
        );
        imine.stereo_bonds.insert(1, 3);
        assert_eq!(
            segments(
                &imine,
                &[3, 1, 1],
                &[1, 2, 3],
                &[1, 2, 3],
                crate::canonical::stereo::Emission {
                    keep_undefined: true,
                    ..Default::default()
                }
            ),
            vec![('b', "b3-2?".to_string())]
        );
    }

    #[test]
    fn small_ring_double_bonds_are_not_stereogenic() {
        // Cyclohexene skeleton: the double bond sits in a 6-ring.
        let coords: Vec<(f64, f64)> = (0..6)
            .map(|i| {
                let angle = i as f64 * std::f64::consts::TAU / 6.0;
                (60.0 + 30.0 * angle.cos(), 50.0 + 30.0 * angle.sin())
            })
            .collect();
        let bonds: Vec<(usize, usize, u32)> = (0..6)
            .map(|i| (i, (i + 1) % 6, if i == 0 { 2 } else { 1 }))
            .collect();
        let structure = Structure {
            atoms: (0..6)
                .map(|i| atom("C", if i % 2 == 0 { 1 } else { 2 }))
                .collect(),
            bonds,
            stereo_bonds: Default::default(),
            positions: coords,
            isotopic_h: Default::default(),
            folded_h: Vec::new(),
            protons_hard_moved: false,
            free_protons: 0,
            ride_marks: Vec::new(),
            fold_source: Vec::new(),
            taut_ext: Default::default(),
            chiral_flag: false,
            polymer: None,
            smiles_parities: Default::default(),
            bond_directions: Default::default(),
        };
        assert!(segments(
            &structure,
            &[1, 2, 1, 2, 1, 2],
            &[1, 2, 3, 4, 5, 6],
            &[1, 1, 3, 4, 4, 3],
            crate::canonical::stereo::Emission::default()
        )
        .is_empty());
    }
}
