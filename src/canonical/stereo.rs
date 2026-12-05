//! Tetrahedral stereo (`/t`, `/m`, `/s`) — M4 slice 1, ported from
//! the reference (ichister.c `set_stereo_atom_parity`; dev-time
//! source read, never compiled or called). Input contract: a wedge
//! (1) or dash (6) bond-stereo code whose FIRST atom is the
//! stereocenter — the gem writer's shape; the atom-parity field is
//! ignored for 2D input, and degenerate coordinates void wedges. The
//! geometry itself is [`super::tetra_geometry`]'s letter port: a
//! wedge's wide end is inert, three ligands read with the implicit
//! hydrogen, four read their drawn directions. A wiggly bond (code 4)
//! marks its center UNKNOWN — the parity the standard reads `?` and
//! the SLUUD option reads `u`.
//!
//! Per center: the parity the geometry read composes with the
//! input→canonical ligand permutation and one global convention
//! constant. Emission: the first defined center's `/t` char is
//! normalized `-`, other defined centers show `p_i ⊕ p_first`
//! (`-` same, `+` differ), undefined candidate centers `?`; `/m` is
//! the first center's parity and `/s1` rides it; two same-orbit
//! centers with opposite parity are the meso case — bare `/t`, no
//! `/m` `/s`. A group with no defined parity at all drops unless the
//! SUU option keeps it (then the bare `/t` prints, no `/m` `/s`).

use super::tetra_geometry::{self, Lift, Verdict};
use crate::graph::Structure;

/// The emission knobs the generation options map onto: whether a
/// stereo group with no well-defined parity still prints (SUU) and
/// whether unknown (wiggly) stereo carries its own label `u` (SLUUD).
/// `allow_at_pseudo` is the `SAtZZ` gate's allow side (ichister.c
/// 1380-1393): without it a center directly bonded to a `Zz`/`Zy`
/// pseudoatom never qualifies — the polymer frame shift re-flanks the
/// caps, so a CRU's defined center can land pseudo-adjacent AFTER the
/// edit and drop out of the set.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct Emission {
    pub keep_undefined: bool,
    pub label_unknown: bool,
    pub allow_at_pseudo: bool,
}

/// One center's derived state.
#[derive(Debug, Clone)]
struct Center {
    atom: usize,
    /// Heavy-neighbor atom indices in input order (atom-index order).
    neighbors: Vec<usize>,
    parity: Option<u32>,
    /// A wiggly bond (code 4) points at this center: UNKNOWN parity,
    /// labelled `u` under SLUUD and `?` otherwise.
    unknown: bool,
    /// The equivalent ligands are told apart only by an ill-defined
    /// parity: the reference sets the center UNDEFINED even where a
    /// wedge drew it.
    dependent: bool,
}

impl Center {
    /// The heavy ligands in neighbor order — the reference pushes
    /// neighbors in molfile bond order (mol2atom.c), which the parity
    /// is defined over; atom-number order diverges from it exactly on
    /// centers whose first-listed bonds differ from their numbering.
    fn heavy_by_neighbor_order(&self) -> Vec<usize> {
        self.neighbors.clone()
    }

    /// The permutation sequence the parity composes with: the heavy
    /// ligands' input positions reordered rank-ascending (the implicit
    /// H is rank-last and adds no transposition).
    fn permutation_sequence(&self, ranks: &[u32]) -> Vec<usize> {
        let mut remaining: Vec<(usize, u32)> = self
            .neighbors
            .iter()
            .enumerate()
            .map(|(position, &atom)| (position, ranks[atom]))
            .collect();
        remaining.sort_by_key(|&(_, rank)| rank);
        remaining
            .into_iter()
            .map(|(position, _)| position)
            .collect()
    }
}

/// The composition constant between the reference's atom parity and
/// our canonical parity bit, one global convention flip fitted on the
/// alanine pair.
const PARITY_CONSTANT: u32 = 1;

/// The absolute parity convention the AUX stereo rows speak (the
/// reference's t_parity): witnessed against the instrumented oracle —
/// l-alanine's absolute pass reads parity 2, its inverted pass 1.
const AUX_PARITY_CONSTANT: u32 = 0;

/// The derived segments in `/t`, `/m`, `/s` order; empty when the
/// structure carries no wedge parity at all and the SUU knob does not
/// keep the undefined group.
pub fn segments(
    structure: &Structure,
    hydrogens: &[u32],
    ranks: &[u32],
    symmetry: &[u32],
    ligand_symmetry: &[u32],
    emission: Emission,
) -> Vec<(char, String)> {
    let wedged = center_wedges(structure);
    let defined_exists = wedged
        .iter()
        .any(|(_, wedges)| wedges.iter().any(|(_, down)| down.is_some()));
    if !defined_exists && !emission.keep_undefined {
        return Vec::new();
    }
    let potential = potential_centers(structure, hydrogens, ligand_symmetry);
    let mut centers = resolved_centers(
        structure,
        &potential,
        ranks,
        ligand_symmetry,
        emission.allow_at_pseudo,
    );
    for center in &mut centers {
        let Some((_, wedges)) = wedged.iter().find(|(atom, _)| *atom == center.atom) else {
            continue;
        };
        if wedges.iter().any(|&(_, down)| down.is_none()) {
            // The wiggly bond: UNKNOWN parity, no geometry read.
            center.unknown = true;
            continue;
        }
        if center.dependent {
            continue;
        }
        match center_parity(structure, center, wedges) {
            Some(Verdict::Parity(value)) => {
                let perm = permutation_parity(center.permutation_sequence(ranks));
                center.parity = Some((2 - value) ^ perm ^ PARITY_CONSTANT);
            }
            Some(Verdict::Unknown) => center.unknown = true,
            _ => {} // undefined: the candidate keeps no parity
        }
    }
    let Some(first) = centers.iter().find(|c| c.parity.is_some()) else {
        // No defined parity anywhere — wedges all degenerate, wiggly
        // or absent: the group drops unless the SUU knob keeps it
        // (then the bare `/t` prints over every candidate — unknown
        // centres labelled, undefined ones `?` — with no `/m` `/s`:
        // all-non-well-def rows leave nCompInv2Abs at 0, SP3_ONLY).
        // No perceivable center at all is SP3_NONE: nothing prints.
        if centers.is_empty() || !emission.keep_undefined {
            return Vec::new();
        }
        return vec![('t', render_t(&centers, ranks, None, emission.label_unknown))];
    };
    let first_parity = first.parity.expect("checked");

    // Meso: same-orbit defined centers with opposite parity — the
    // relative case takes neither /m nor /s.
    let mut meso = false;
    for (i, a) in centers.iter().enumerate() {
        for b in centers.iter().skip(i + 1) {
            if let (Some(pa), Some(pb)) = (a.parity, b.parity) {
                if symmetry[a.atom] == symmetry[b.atom] && pa != pb {
                    meso = true;
                }
            }
        }
    }

    let mut out = vec![(
        't',
        render_t(&centers, ranks, Some(first_parity), emission.label_unknown),
    )];
    if !meso {
        out.push(('m', format!("m{first_parity}")));
        out.push(('s', "s1".to_string()));
    }
    out
}

/// The `/t` text: per center its rank and mark — defined centers
/// relative to `first` (None renders every defined center `-`, the
/// all-undefined bare group), unknown centers `u`/`?` by the SLUUD
/// knob, undefined candidates `?`.
fn render_t(centers: &[Center], ranks: &[u32], first: Option<u32>, label_unknown: bool) -> String {
    let mut t = String::from("t");
    for (index, center) in centers.iter().enumerate() {
        let mark = match center.parity {
            None if center.unknown => {
                if label_unknown {
                    'u'
                } else {
                    '?'
                }
            }
            None => '?',
            Some(p) => match first {
                Some(first_parity) if index > 0 && p != first_parity => '+',
                _ => '-',
            },
        };
        if index > 0 {
            t.push(',');
        }
        t.push_str(&format!("{}{}", ranks[center.atom], mark));
    }
    t
}

/// Permutation parity (1 = odd) of the sequence that orders the heavy
/// ligands rank-ascending; the implicit H is rank-last and adds no
/// transposition.
fn permutation_parity(sequence: Vec<usize>) -> u32 {
    u32::try_from(inversions(&sequence) % 2).expect("parity fits u32")
}

fn inversions(sequence: &[usize]) -> usize {
    let mut count = 0;
    for i in 0..sequence.len() {
        for j in (i + 1)..sequence.len() {
            if sequence[i] > sequence[j] {
                count += 1;
            }
        }
    }
    count
}
/// The reference's atom parity for one wedge-carrying center
/// (ichister.c `set_stereo_atom_parity` over the flat drawing, ported
/// in [`super::tetra_geometry`]): the heavy ligands' offsets in
/// neighbor[] order, each with the lift its bond reads at the center —
/// a wedge the center points FROM lifts its ligand, a wedge pointing
/// AT the center is inert. `None` when a ligand has no position (a 0D
/// structure carries no drawing to read).
fn center_parity(
    structure: &Structure,
    center: &Center,
    wedges: &[(usize, Option<u32>)],
) -> Option<Verdict> {
    let (cx, cy) = structure.positions.get(center.atom).copied()?;
    let mut ligands = Vec::with_capacity(center.neighbors.len());
    let mut lifts = Vec::with_capacity(center.neighbors.len());
    for &neighbor in &center.neighbors {
        let (x, y) = structure.positions.get(neighbor).copied()?;
        ligands.push((x - cx, y - cy));
        lifts.push(
            wedges
                .iter()
                .find(|&&(bond, _)| structure.bonds[bond].1 == neighbor)
                .map_or(Lift::Plane, |&(_, down)| match down {
                    None => Lift::Either,
                    Some(1) => Lift::Down,
                    Some(_) => Lift::Up,
                }),
        );
    }
    Some(tetra_geometry::parity(&ligands, &lifts))
}

/// The SMILES layout synthesis's geometric comparator, in the fitted
/// form its hand constants were calibrated against (chemomer#159): the
/// three heavy ligands in neighbor[] order lifted with the wedge bond
/// carrying z = ± its drawn length, the implicit hydrogen at −(sum),
/// the parity the sign of the triple product of ligands 1, 2, H viewed
/// from ligand 0, inverted once for the appended H. The synthesis only
/// ever asks it to compare two drawings of one marked centre — a
/// deviation detector, not the perception, which is
/// [`super::tetra_geometry`]. `None` for degenerate geometry.
pub(crate) fn drawn_parity(
    structure: &Structure,
    ligands: &[usize],
    wedge_bond: usize,
    down: u32,
) -> Option<u32> {
    let position = |atom: usize| structure.positions.get(atom).copied();
    let (cx, cy) = position(structure.bonds[wedge_bond].0)?;
    let sign = if down == 1 { -1.0 } else { 1.0 };
    let mut coord = [[0.0f64; 3]; 3];
    for (slot, &atom) in ligands.iter().take(3).enumerate() {
        let (x, y) = position(atom)?;
        let (dx, dy) = (x - cx, y - cy);
        let len = (dx * dx + dy * dy).sqrt();
        if len < 1e-9 {
            return None;
        }
        let z = if structure.bonds[wedge_bond].1 == atom {
            sign * len
        } else {
            0.0
        };
        coord[slot] = [dx / len, dy / len, z / len];
    }
    let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let cross = |a: [f64; 3], b: [f64; 3]| {
        [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ]
    };
    let sub = |a: [f64; 3], b: [f64; 3]| [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
    // The implicit hydrogen closes the tetrahedron.
    let hydrogen = [
        -(coord[0][0] + coord[1][0] + coord[2][0]),
        -(coord[0][1] + coord[1][1] + coord[2][1]),
        -(coord[0][2] + coord[1][2] + coord[2][2]),
    ];
    // Origin at ligand 0; orientation of ligands 1, 2, H viewed from it.
    let v1 = sub(coord[1], coord[0]);
    let v2 = sub(coord[2], coord[0]);
    let v3 = sub(hydrogen, coord[0]);
    let triple = dot(cross(v1, v2), v3);
    if triple.abs() < 1e-12 {
        return None;
    }
    // Negative triple = odd; then the appended-H inversion (3 − parity).
    Some(u32::from(triple < 0.0) ^ 1)
}

/// The wedge codes per centre: `(centre atom, [(bond index, direction)])`
/// with `Some(1)` = dash, `Some(0)` = up and `None` the wiggly code 4.
type CentreWedges = Vec<(usize, Vec<(usize, Option<u32>)>)>;

/// The wedge codes grouped by the atom they point FROM (the code's
/// first atom), both levels ascending: per bond its index and the
/// direction (`Some(1)` = dash, `Some(0)` = up, `None` = the wiggly
/// code 4 — the UNKNOWN parity mark). A frame-shift-moved code
/// ([`crate::graph::STEREO_MOVED_INERT`]) never defines a center: the
/// reference's moved state carries the captured stereo on BOTH
/// endpoint slots with one sign, and the pointed-edge perception reads
/// only non-negative slots — the parity is lost outright.
fn center_wedges(structure: &Structure) -> CentreWedges {
    let mut grouped: std::collections::BTreeMap<usize, Vec<(usize, Option<u32>)>> =
        Default::default();
    for (&bond_index, &code) in &structure.stereo_bonds {
        let Some(&(from, _, _)) = structure.bonds.get(bond_index) else {
            continue;
        };
        let down = match crate::graph::visible_stereo(code) {
            6 => Some(1),
            1 => Some(0),
            4 => None,
            _ => continue,
        };
        if crate::graph::is_moved_stereo(code) {
            continue;
        }
        grouped.entry(from).or_default().push((bond_index, down));
    }
    grouped.into_iter().collect()
}

/// The wedge-defined centers with their geometry parity bit and heavy
/// ligands (neighbor order) — the per-terminal stereo-row inputs the
/// aux numbering's informed search compares. The geometry bit is
/// terminal-independent; only the ligand permutation composes with
/// the canonical ranks. Wiggly-marked centers carry no geometry bit
/// and stay out (the rows speak defined parity only).
///
/// The DOUBLE-BOND descriptors ride the same list (the reference's
/// LinearCTStereoDble section feeds the same stereo canonicalization
/// pass — bCanonStereo fires on `LinearCTStereoDble ||
/// LinearCTStereoCarb`, and the aux numbering reads that pass's
/// order): every stereogerm-eligible C=X bond, defined geometry or
/// not — an all-zero-coordinate hex-2-ene still marks its bond
/// (AB_PARITY_UNDF) and the pass's row minimization then breaks the
/// within-class numbering ties the base pass leaves alone (the
/// instrumented BASE-ORD/STEREO-ORD pair: 1 6 2 5 3 4 vs 6 1 5 2 4 3,
/// the aux /N: following STEREO-ORD). A crossed/either bond code
/// marks UNKNOWN parity (AB_PARITY_UNKN) without the ligand test.
///
/// Encoding in the `(atom, ligands, bit)` tuple: tetrahedral centers
/// keep their 3–4 heavy ligands and bit 0/1; a bond center carries
/// exactly ONE ligand (the opposite endpoint) and bit 2 = undefined
/// parity, 3 = unknown, 4/5 = defined with side bit 0/1.
pub fn center_inputs(
    structure: &Structure,
    hydrogens: &[u32],
    ranks: &[u32],
    ligand_symmetry: &[u32],
    allow_at_pseudo: bool,
    double_bond_descriptors: bool,
) -> Vec<(usize, Vec<usize>, u32)> {
    // The provisional rows: every wedge-defined potential center. A
    // wedge on a center with two constitutionally equivalent ligands
    // still enters — the informed ranking tells those ligands apart
    // through the other defined parities, and the stereo-aware filter
    // (`resolved_centers`) decides whether the center survives.
    let wedged = center_wedges(structure);
    let potential = potential_centers(structure, hydrogens, ligand_symmetry);
    let mut out = Vec::new();
    for (atom, wedges) in &wedged {
        if wedges.iter().any(|&(_, down)| down.is_none()) {
            continue;
        }
        if !allow_at_pseudo && structure.pseudo_adjacent(*atom) {
            continue;
        }
        if !potential.contains(atom) {
            continue;
        }
        if let Some(row) = defined_row(structure, *atom, wedges) {
            out.push(row);
        }
    }
    finish_rows(
        structure,
        hydrogens,
        ranks,
        ligand_symmetry,
        out,
        double_bond_descriptors,
    )
}

/// One wedge-defined center's stereo row: the heavy ligands in
/// neighbor order with the geometry bit (`2 − parity`, the encoding
/// `terminal_rows` composes with the ligand permutation).
fn defined_row(
    structure: &Structure,
    atom: usize,
    wedges: &[(usize, Option<u32>)],
) -> Option<(usize, Vec<usize>, u32)> {
    let center = Center {
        atom,
        neighbors: neighbors_in_bond_order(structure, atom),
        parity: None,
        unknown: false,
        dependent: false,
    };
    let ligands = center.heavy_by_neighbor_order();
    let Verdict::Parity(value) = center_parity(structure, &center, wedges)? else {
        return None;
    };
    Some((atom, ligands, 2 - value))
}

/// The rows the stereo-aware filter keeps: the wedge-defined centers
/// among `resolved`, plus the double-bond descriptors.
fn resolved_rows(
    structure: &Structure,
    hydrogens: &[u32],
    ranks: &[u32],
    ligand_symmetry: &[u32],
    resolved: &[Center],
    wedged: &CentreWedges,
    double_bond_descriptors: bool,
) -> Vec<(usize, Vec<usize>, u32)> {
    let mut out = Vec::new();
    for center in resolved {
        let Some((_, wedges)) = wedged.iter().find(|(atom, _)| *atom == center.atom) else {
            continue;
        };
        if wedges.iter().any(|&(_, down)| down.is_none()) {
            continue;
        }
        if let Some(row) = defined_row(structure, center.atom, wedges) {
            out.push(row);
        }
    }
    finish_rows(
        structure,
        hydrogens,
        ranks,
        ligand_symmetry,
        out,
        double_bond_descriptors,
    )
}

/// The double-bond descriptors join the center rows, the whole sorted
/// by the canonical rank (the CT's stereo sections speak that order).
fn finish_rows(
    structure: &Structure,
    hydrogens: &[u32],
    ranks: &[u32],
    ligand_symmetry: &[u32],
    mut out: Vec<(usize, Vec<usize>, u32)>,
    double_bond_descriptors: bool,
) -> Vec<(usize, Vec<usize>, u32)> {
    if double_bond_descriptors {
        // The parity atoms the prune's paths may reach: the wedge
        // centers already in the list.
        let parity_atoms: Vec<usize> = out.iter().map(|(atom, _, _)| *atom).collect();
        let bond_marks = double_bond_centers(structure, hydrogens, ligand_symmetry, &parity_atoms);
        out.extend(bond_marks);
    }
    out.sort_by_key(|&(atom, _, _)| ranks[atom]);
    out
}

/// The double-bond descriptor centers: eligible C=X bonds as
/// `(from, [to], bit)` tuples. Crossed/either codes carry UNKNOWN
/// parity (3); every other qualifying mark stands UNDEFINED (2) —
/// the DoNotAddH stereo pass computes no bond parity from the drawn
/// geometry at all (the e-2-butene instrumented CT reads (4,3,4):
/// parity AB_PARITY_UNDF over live trans coordinates).
///
/// The marks then run through the UnmarkNonStereo prune (the
/// reference's FillOutStereoParities opener): a constitutional
/// equivalence class whose EVERY member carries two or more mutually
/// equivalent neighbours with no parity path through any of them
/// cannot speak stereo — all its marks drop. It is what separates the
/// hex-2-ene chain (atoms 4 and 5 sit in classes (3,4)/(2,5); each
/// atom's neighbours 3,5 / 4,6 are class-distinct, the marks stand)
/// from the thiophene-chain breadth-994 (atoms 13 and 5 share a
/// class and both gaze at equivalent neighbour pairs — the mark
/// dies).
fn double_bond_centers(
    structure: &Structure,
    counts: &[u32],
    ligand_symmetry: &[u32],
    parity_atoms: &[usize],
) -> Vec<(usize, Vec<usize>, u32)> {
    let mut out = Vec::new();
    let isolated = isolated_double_bonds(structure);
    for (index, &(from, to, kind)) in structure.bonds.iter().enumerate() {
        if kind != 2 || !isolated.contains(&index) {
            continue;
        }
        let code = structure.stereo_bonds.get(&index).copied();
        if crate::graph::is_moved_stereo(code.unwrap_or(0)) {
            // A frame-shift-moved double bond reads no stereo at all
            // (ZTYPE_NONE — the /b reader's fall-through).
            continue;
        }
        if matches!(code, Some(3 | 4)) {
            out.push((from, vec![to], 3));
            continue;
        }
        let Some(()) = bond_descriptor_gate(structure, counts, from, to) else {
            continue;
        };
        out.push((from, vec![to], 2));
    }
    unmark_non_stereo(&mut out, structure, ligand_symmetry, parity_atoms);
    out
}

/// The kind-2 bond indices outside the aromatic cycles and the
/// conjugated systems — the bonds the strict stereo-bond gates read.
/// The corpus-arbitrated reading of the mark_alt states: cycle bonds
/// carry bt=TAUTOM and open alternating bonds bt=ALT_13, and
/// set_stereo_bonds_parity's switch rejects both (`case BOND_SINGLE:
/// case BOND_TAUTOM: continue`), while an isolated chain C=C (the
/// hex-2-ene witness) stays SINGLE/DOUBLE around the switch and
/// marks.
pub(crate) fn isolated_double_bonds(structure: &Structure) -> std::collections::BTreeSet<usize> {
    let aromatic = crate::canonical::aromatic::aromatic_bonds(structure);
    let conjugated = {
        let mut set = std::collections::BTreeSet::new();
        for (index, &(from, to, kind)) in structure.bonds.iter().enumerate() {
            if kind != 2 {
                continue;
            }
            // A double bond is conjugated when one of its ends'
            // OTHER neighbours carries another double bond — the
            // alternating system extends past the bond.
            let end_conjugated = |atom: usize, other: usize| -> bool {
                let neighbors: Vec<usize> = structure
                    .bonds
                    .iter()
                    .filter_map(|&(f, t, _)| {
                        if f == atom && t != other {
                            Some(t)
                        } else if t == atom && f != other {
                            Some(f)
                        } else {
                            None
                        }
                    })
                    .collect();
                // The alternation the reference's mark_alt speaks is
                // a carbon chain reading (a C=O never joins it: the
                // ene of an alpha,beta-unsaturated acid stays
                // bt=DOUBLE and marks — the instrumented breadth-27
                // witness).
                let carbon_carbon = |f: usize, t: usize| -> bool {
                    structure.atoms[f].element == "C" && structure.atoms[t].element == "C"
                };
                neighbors.iter().any(|&neighbor| {
                    structure.bonds.iter().any(|&(f, t, o)| {
                        o == 2
                            && carbon_carbon(f, t)
                            && ((f == neighbor && t != atom) || (t == neighbor && f != atom))
                    })
                })
            };
            if end_conjugated(from, to) || end_conjugated(to, from) {
                set.insert(index);
            }
        }
        set
    };
    structure
        .bonds
        .iter()
        .enumerate()
        .filter(|&(index, &(_, _, kind))| {
            kind == 2 && !aromatic.contains(&index) && !conjugated.contains(&index)
        })
        .map(|(index, _)| index)
        .collect()
}

/// The UnmarkNonStereo prune over the bond marks: a class of
/// constitutionally equivalent atoms all of whose members carry two
/// or more mutually equivalent neighbours with no parity path loses
/// every mark touching the class. Iterates until stable (a dropped
/// mark can open no new paths — parity atoms never appear — but the
/// reference loops all the same).
fn unmark_non_stereo(
    marks: &mut Vec<(usize, Vec<usize>, u32)>,
    structure: &Structure,
    symmetry: &[u32],
    parity_atoms: &[usize],
) {
    let n = structure.atoms.len();
    let neighbors = |atom: usize| -> Vec<usize> {
        structure
            .bonds
            .iter()
            .filter_map(|&(from, to, _)| {
                if from == atom {
                    Some(to)
                } else if to == atom {
                    Some(from)
                } else {
                    None
                }
            })
            .collect()
    };
    // find_atoms_with_parity: a parity atom reachable from `start`
    // without stepping back through `from`.
    let reaches_parity = |from: usize, start: usize| -> bool {
        let mut visited = vec![false; n];
        visited[from] = true;
        let mut stack = vec![start];
        while let Some(atom) = stack.pop() {
            if parity_atoms.contains(&atom) {
                return true;
            }
            if visited[atom] {
                continue;
            }
            visited[atom] = true;
            for next in neighbors(atom) {
                if !visited[next] {
                    stack.push(next);
                }
            }
        }
        false
    };
    // The equivalence classes over the symmetry.
    let mut classes: std::collections::BTreeMap<u32, Vec<usize>> = Default::default();
    for (atom, &class) in symmetry.iter().enumerate() {
        classes.entry(class).or_default().push(atom);
    }
    let mut alive: Vec<bool> = vec![true; n];
    loop {
        let mut changed = false;
        for members in classes.values() {
            if members.len() < 2 {
                continue;
            }
            let all_no_parity = members.iter().all(|&jc| {
                if !alive[jc] {
                    return true;
                }
                let mut by_class: std::collections::BTreeMap<u32, usize> = Default::default();
                for next in neighbors(jc) {
                    *by_class.entry(symmetry[next]).or_default() += 1;
                }
                // 2+ mutually equivalent neighbours, none reaching a
                // parity atom.
                let groups: Vec<Vec<usize>> = neighbors(jc)
                    .into_iter()
                    .fold(
                        std::collections::BTreeMap::<u32, Vec<usize>>::new(),
                        |mut acc, next| {
                            acc.entry(symmetry[next]).or_default().push(next);
                            acc
                        },
                    )
                    .into_values()
                    .filter(|group| group.len() >= 2)
                    .collect();
                if groups.is_empty() {
                    return false; // no equivalent-neighbour pair: survives
                }
                !groups
                    .iter()
                    .any(|group| group.iter().any(|&start| reaches_parity(jc, start)))
            });
            if all_no_parity {
                for &member in members {
                    if alive[member] {
                        alive[member] = false;
                        changed = true;
                    }
                }
            }
        }
        if !changed {
            break;
        }
    }
    marks.retain(|(from, ligands, _)| {
        let to = ligands[0];
        alive[*from] && alive[to]
    });
}

/// The mark gates (the corpus-arbitrated core of the reference's
/// set_stereo_bonds_parity): both ends carry degree + H in the
/// stereo-bond window — under the DoNotAddH counts the working shape
/// is the planar CH= carbon (one heavy neighbor besides the partner;
/// an =CH2 end, degree zero, falls out; a caged C= with two heavy
/// neighbors never marks) — and no charged endpoint (the iminium
/// C=N⁺ and its cage neighbours read unmarked;
/// bCanAtomHaveAStereoBond's charge refusal), and no small ring.
fn bond_descriptor_gate(structure: &Structure, counts: &[u32], a: usize, b: usize) -> Option<()> {
    if in_small_ring_stereo(structure, a, b) {
        return None;
    }
    let ends_planar = |atom: usize, other: usize| -> bool {
        // Heavy neighbours besides the bond partner: the planar CH=
        // carbon carries exactly one (plus its implicit hydrogen, the
        // pinned DoNotAddH counts read zero). An =CH2 end (zero),
        // a caged C= with two (the b2-1960/b2-1325 cage bonds), all
        // fall out.
        let degree = structure
            .bonds
            .iter()
            .filter(|&&(from, to, _)| {
                (from == atom && to != other) || (to == atom && from != other)
            })
            .count();
        degree + counts[atom] as usize == 1
    };
    let charged = |atom: usize| structure.atoms[atom].charge != 0;
    if !ends_planar(a, b) || !ends_planar(b, a) || charged(a) || charged(b) {
        return None;
    }
    Some(())
}

/// The shortest cycle through the bond; `true` when it is smaller
/// than 8 (the reference's `is_bond_in_Nmax_memb_ring` at
/// MIN_SB_RING_SIZE; the stereo-bond walk gates the /b candidates
/// through it, and the descriptor perception reads it directly).
pub(crate) fn in_small_ring_stereo(structure: &Structure, a: usize, b: usize) -> bool {
    use std::collections::VecDeque;
    let adjacency = |atom: usize| -> Vec<usize> {
        structure
            .bonds
            .iter()
            .filter_map(|&(from, to, _)| {
                if from == atom {
                    Some(to)
                } else if to == atom {
                    Some(from)
                } else {
                    None
                }
            })
            .filter(|&next| next != b)
            .collect()
    };
    let mut distance = vec![usize::MAX; structure.atoms.len()];
    let mut queue = VecDeque::new();
    distance[a] = 0;
    queue.push_back(a);
    while let Some(atom) = queue.pop_front() {
        for next in adjacency(atom) {
            if distance[next] == usize::MAX {
                distance[next] = distance[atom] + 1;
                queue.push_back(next);
            }
        }
    }
    structure
        .bonds
        .iter()
        .filter(|&&(from, to, _)| from == b || to == b)
        .map(|&(from, to, _)| if from == b { to } else { from })
        .filter(|&neighbor| neighbor != a)
        .map(|neighbor| distance[neighbor].saturating_add(2))
        .min()
        .map(|cycle| cycle < 8)
        .unwrap_or(false)
}

/// The (center rank, parity) pairs of [`terminal_rows`] — the compare
/// the reference's CopyLinearCTStereoToINChIStereo diff runs.
pub fn terminal_pairs(
    centers: &[(usize, Vec<usize>, u32)],
    ranks: &[u32],
    flip: bool,
) -> Vec<(u32, u32)> {
    let mut ordered: Vec<&(usize, Vec<usize>, u32)> = centers
        .iter()
        .filter(|(atom, _, _)| ranks[*atom] > 0)
        .collect();
    let _ = &mut ordered;
    // Two sections like the CT: the double bonds (keyed by the
    // HIGHER rank) first, then the tetrahedral centers.
    let mut bonds: Vec<(u32, u32)> = Vec::new();
    let mut atoms: Vec<(u32, u32)> = Vec::new();
    for &(atom, ref ligands, bit) in centers {
        if ranks[atom] == 0 {
            continue;
        }
        if ligands.len() == 1 {
            let other = ligands[0];
            let parity = match bit {
                2 => 4,
                3 => 3,
                4 | 5 => {
                    let side = bit - 4;
                    let perm = u32::from(ranks[atom] > ranks[other]);
                    2 - ((side ^ perm ^ AUX_PARITY_CONSTANT) ^ u32::from(flip))
                }
                other_bit => unreachable!("bond center bit {other_bit}"),
            };
            bonds.push((ranks[atom].max(ranks[other]), parity));
            continue;
        }
        let mut sequence: Vec<(usize, u32)> = ligands
            .iter()
            .enumerate()
            .map(|(position, &ligand)| (position, ranks[ligand]))
            .collect();
        sequence.sort_by_key(|&(_, rank)| rank);
        let perm = permutation_parity(sequence.into_iter().map(|(position, _)| position).collect());
        let parity = 2 - ((bit ^ perm ^ AUX_PARITY_CONSTANT) ^ u32::from(flip));
        atoms.push((ranks[atom], parity));
    }
    bonds.sort_unstable();
    atoms.sort_unstable();
    let mut out = bonds;
    out.extend(atoms);
    out
}

/// The stereo-informed ranking verdict — the machinery the AuxInfo
/// speaks (the reference's nCanonOrdStereo + nCompInv2Abs): the
/// winning pass's ranks and symmetry, both passes' terminal pairs,
/// and the inversion sign (`-1` the inverted pass won and its
/// numbering was adopted, `0` the rows tie, `1` the absolute pass won
/// on rows alone). `None` when the structure carries no wedge-defined
/// center. Callers assemble the exact ranking inputs (tautomeric
/// structures strip the mobile H and drop the group rows) so the aux
/// and the identifier speak one verdict.
pub(crate) struct StereoVerdict {
    pub ranks: Vec<u32>,
    pub symmetry: Vec<u32>,
    pub main_pairs: Vec<(u32, u32)>,
    pub inv_pairs: Vec<(u32, u32)>,
    pub sign: i32,
}

/// Computes [`StereoVerdict`] over `counts` (the adjusted hydrogen
/// counts the centers perceive against) and `ranks` (the base
/// canonical ranks [`crate::layers::hydrogen::canonical_ranks_for`]
/// supplies). `strip_mobile_h` mirrors the aux's tautomeric branch:
/// the ranking reads the mobile-H-stripped counts and no group rows.
/// `double_bond_descriptors` admits the double-bond marks — corpus
/// arbitration gates them to the DoNotAddH path, the only recordings
/// that witness the renumbering (under the standard pipeline the
/// H-aware base numbering already speaks every recorded aux, and our
/// row model over-maps where the reference's mapping walk holds).
pub(crate) fn informed_verdict(
    structure: &Structure,
    counts: &[u32],
    ranks: &[u32],
    strip_mobile_h: bool,
    allow_at_pseudo: bool,
    double_bond_descriptors: bool,
) -> Option<StereoVerdict> {
    let (adjacency, invariants) = crate::canonical::graph_of(structure);
    // The ligand-identity classes the candidate filter judges with
    // (the reference's nSymmRank): the H-aware constitutional
    // equivalence of the same input assembly the verdict speaks.
    let ligand_symmetry = if strip_mobile_h {
        let mask = crate::canonical::tautomer::endpoint_mask(structure, counts);
        crate::canonical::canonical_ranks_and_symmetry(
            &adjacency,
            &invariants,
            &crate::canonical::tautomer::without_mobile_h(counts, &mask),
            &[],
        )
        .1
    } else {
        let groups = crate::canonical::main_canon_groups(structure, counts);
        crate::canonical::canonical_ranks_and_symmetry(&adjacency, &invariants, counts, &groups).1
    };
    let potential = potential_centers(structure, counts, &ligand_symmetry);
    let centers = center_inputs(
        structure,
        counts,
        ranks,
        &ligand_symmetry,
        allow_at_pseudo,
        double_bond_descriptors,
    );
    if centers.is_empty() {
        return None;
    }
    let (hydrogens, groups): (Vec<u32>, Vec<(u32, Vec<usize>)>) = if strip_mobile_h {
        let mask = crate::canonical::tautomer::endpoint_mask(structure, counts);
        (
            crate::canonical::tautomer::without_mobile_h(counts, &mask),
            Vec::new(),
        )
    } else {
        (
            counts.to_vec(),
            crate::canonical::main_canon_groups(structure, counts),
        )
    };
    let wedged = center_wedges(structure);
    let resolved = resolved_centers(
        structure,
        &potential,
        ranks,
        &ligand_symmetry,
        allow_at_pseudo,
    );
    // A paired center's parity is relative to the numbering of its two
    // equivalent ligands: inverting it is absorbed by swapping them,
    // so the inversion verdict is the ABSOLUTE centers' alone (the
    // ring cis/trans cases print /t with no /m /s; a wedge-defined
    // absolute center elsewhere still speaks).
    let absolute: Vec<usize> = resolved
        .iter()
        .filter(|center| ligands_distinct(center, &ligand_symmetry))
        .map(|center| center.atom)
        .collect();
    let centers = resolved_rows(
        structure,
        counts,
        ranks,
        &ligand_symmetry,
        &resolved,
        &wedged,
        double_bond_descriptors,
    );
    if centers.is_empty() {
        return None;
    }
    let (verdict_ranks, verdict_symmetry, (main_pairs, inv_pairs, sign)) =
        crate::canonical::canonical_ranks_and_symmetry_stereo(
            &adjacency,
            &invariants,
            &hydrogens,
            &groups,
            &centers,
        );
    let (main_pairs, inv_pairs, sign) = if absolute.len() == resolved.len() {
        (main_pairs, inv_pairs, sign)
    } else {
        // The absolute centers' own verdict.
        let absolute: Vec<Center> = resolved
            .iter()
            .filter(|center| absolute.contains(&center.atom))
            .cloned()
            .collect();
        let rows = resolved_rows(
            structure,
            counts,
            ranks,
            &ligand_symmetry,
            &absolute,
            &wedged,
            double_bond_descriptors,
        );
        if rows.iter().all(|(_, ligands, _)| ligands.len() == 1) {
            // No absolute tetrahedral center: relative stereo only.
            (Vec::new(), Vec::new(), 0)
        } else {
            crate::canonical::canonical_ranks_and_symmetry_stereo(
                &adjacency,
                &invariants,
                &hydrogens,
                &groups,
                &rows,
            )
            .2
        }
    };
    Some(StereoVerdict {
        ranks: verdict_ranks,
        symmetry: verdict_symmetry,
        main_pairs,
        inv_pairs,
        sign,
    })
}

/// The inverted-stereo marker test — the aux's `/it:im` condition
/// (aux.rs's flip-pairs check, hoisted so the engine's FixedH /F:
/// marker reads the same verdict): the inverted layer is the pairwise
/// parity-flip of the main over the same centers. The single-component
/// corpus never prints the list form.
pub(crate) fn inverted_marker(verdict: &StereoVerdict) -> bool {
    verdict.main_pairs.len() == verdict.inv_pairs.len()
        && verdict
            .main_pairs
            .iter()
            .zip(&verdict.inv_pairs)
            .all(|(main, inv)| {
                main.0 == inv.0
                    && (main.1 + inv.1 == 3 || (!matches!(main.1, 1 | 2) && main.1 == inv.1))
            })
}

/// One terminal's stereo rows over `ranks`, in canonical order — the
/// single rank-ordered sequence the reference's stereo CT walks.
/// Tetrahedral centers (3–4 ligands) emit the center's rank, the
/// parity number (1 = odd, 2 = even — the geometry bit composed with
/// the ligand permutation and the convention constant, flipped once
/// for the inverted pass), then the ligand ranks ascending. Double
/// bonds (exactly one ligand: the opposite endpoint) emit
/// `[lower_rank, higher_rank, parity]` — the AT_STEREO_DBLE entry the
/// CT fills in canonical order — with parity 3 (AB_PARITY_UNKN,
/// crossed/either) or 4 (AB_PARITY_UNDF, the mark without geometry)
/// standing constant across both passes, and a defined side composing
/// like the tetrahedral bit.
pub fn terminal_rows(centers: &[(usize, Vec<usize>, u32)], ranks: &[u32], flip: bool) -> Vec<u32> {
    // Two CT sections, compared separately (CompareLinCtStereoDble
    // before CompareLinCtStereoCarb): the double bonds as
    // (at_num1, at_num2, parity) with at_num1 the HIGHER rank — the
    // corpus CT dumps: (5,3,4) for hex-2-ene, (2,1,4) for
    // cyclodecene, sorted by the entry — then the tetrahedral centers
    // as (at_num, parity, ligand ranks).
    let mut bonds: Vec<(u32, u32, u32)> = Vec::new();
    let mut atoms: Vec<(u32, u32, Vec<u32>)> = Vec::new();
    for &(atom, ref ligands, bit) in centers {
        if ranks[atom] == 0 {
            continue;
        }
        if ligands.len() == 1 {
            let other = ligands[0];
            let (hi, lo) = (ranks[atom].max(ranks[other]), ranks[atom].min(ranks[other]));
            let parity = match bit {
                2 => 4, // AB_PARITY_UNDF: the mark, no geometry
                3 => 3, // AB_PARITY_UNKN: crossed/either
                4 | 5 => {
                    let side = bit - 4;
                    let perm = u32::from(ranks[atom] > ranks[other]);
                    2 - ((side ^ perm ^ AUX_PARITY_CONSTANT) ^ u32::from(flip))
                }
                other_bit => unreachable!("bond center bit {other_bit}"),
            };
            bonds.push((hi, lo, parity));
            continue;
        }
        let mut sequence: Vec<(usize, u32)> = ligands
            .iter()
            .enumerate()
            .map(|(position, &ligand)| (position, ranks[ligand]))
            .collect();
        sequence.sort_by_key(|&(_, rank)| rank);
        let perm = permutation_parity(sequence.into_iter().map(|(position, _)| position).collect());
        let parity = 2 - ((bit ^ perm ^ AUX_PARITY_CONSTANT) ^ u32::from(flip));
        let mut ligand_ranks: Vec<u32> = ligands.iter().map(|&l| ranks[l]).collect();
        ligand_ranks.sort_unstable();
        atoms.push((ranks[atom], parity, ligand_ranks));
    }
    bonds.sort_unstable();
    atoms.sort_unstable();
    let mut out = Vec::new();
    for (hi, lo, parity) in bonds {
        out.push(hi);
        out.push(lo);
        out.push(parity);
    }
    for (rank, parity, ligand_ranks) in atoms {
        out.push(rank);
        out.push(parity);
        out.extend(ligand_ranks);
    }
    out
}

/// The heavy neighbours of `atom` in bond order — the reference's
/// neighbor[] order (mol2atom.c pushes both ends of every bond as
/// read), the order the atom parity is defined over.
fn neighbors_in_bond_order(structure: &Structure, atom: usize) -> Vec<usize> {
    structure
        .bonds
        .iter()
        .filter_map(|&(from, to, _)| {
            if from == atom {
                Some(to)
            } else if to == atom {
                Some(from)
            } else {
                None
            }
        })
        .collect()
}

/// The tetrahedral atoms that may carry a parity at all — the
/// reference's `UnmarkNonStereo` over atoms (ichicans.c), iterated to
/// its fixed point. Every valence-compatible center (three heavy
/// neighbors and one implicit H, or four heavy neighbors) starts
/// potential; a constitutional class loses it when a member carries a
/// class of two or more constitutionally equivalent neighbors NONE of
/// which reaches another potential atom along a path avoiding the
/// center — unless those neighbors share a ring system, the case the
/// stereo-aware filter ([`resolved_centers`]) decides instead. The
/// reference judges with every parity-bearing atom present, undefined
/// and unknown included (a plain carbon opposite a wedged one keeps
/// the wedged center's ring paths distinguishable), and so does this.
pub(crate) fn potential_centers(
    structure: &Structure,
    hydrogens: &[u32],
    ligand_symmetry: &[u32],
) -> Vec<usize> {
    let n = structure.atoms.len();
    let mut neighbors: Vec<Vec<usize>> = vec![Vec::new(); n];
    for &(from, to, _) in &structure.bonds {
        neighbors[from].push(to);
        neighbors[to].push(from);
    }
    let mut potential: Vec<bool> = hydrogens
        .iter()
        .enumerate()
        .map(|(atom, &hydrogen_count)| {
            let heavy = neighbors[atom].len();
            (hydrogen_count == 1 && heavy == 3) || (hydrogen_count == 0 && heavy == 4)
        })
        .collect();
    let systems = crate::canonical::tautomer::ring_systems(structure);
    let mut classes: std::collections::BTreeMap<u32, Vec<usize>> = Default::default();
    for (atom, &class) in ligand_symmetry.iter().enumerate() {
        classes.entry(class).or_default().push(atom);
    }
    // find_atoms_with_parity: from `current`, never stepping back
    // through `previous`, is a potential atom reached?
    fn reaches_potential(
        current: usize,
        previous: usize,
        potential: &[bool],
        neighbors: &[Vec<usize>],
        visited: &mut [bool],
    ) -> bool {
        if visited[current] {
            return false;
        }
        if potential[current] {
            return true;
        }
        visited[current] = true;
        neighbors[current].iter().any(|&next| {
            next != previous && reaches_potential(next, current, potential, neighbors, visited)
        })
    }
    loop {
        let mut removed = false;
        for members in classes.values() {
            if !members.iter().any(|&member| potential[member]) {
                continue;
            }
            let center = members[0];
            let mut ordered = neighbors[center].clone();
            ordered.sort_by_key(|&ligand| ligand_symmetry[ligand]);
            // The last class walked decides unless an earlier one
            // already showed no route — the reference's break.
            let (mut reachable, mut ring_mates) = (-1i32, 0usize);
            let mut index = 0;
            while index < ordered.len() {
                let mut end = index + 1;
                while end < ordered.len()
                    && ligand_symmetry[ordered[end]] == ligand_symmetry[ordered[index]]
                {
                    end += 1;
                }
                let count = end - index;
                if count > 1 {
                    let group = &ordered[index..end];
                    let mut found = 0;
                    for &member in group {
                        let mut visited = vec![false; n];
                        visited[center] = true;
                        if reaches_potential(member, center, &potential, &neighbors, &mut visited) {
                            found += 1;
                        }
                    }
                    ring_mates = group[1..]
                        .iter()
                        .filter(|&&member| systems.system[member] == systems.system[group[0]])
                        .count();
                    reachable = found;
                    if found == 0 && ring_mates == 0 {
                        break;
                    }
                }
                index = end;
            }
            if reachable == 0 && ring_mates == 0 {
                for &member in members {
                    potential[member] = false;
                }
                removed = true;
            }
        }
        if !removed {
            break;
        }
    }
    (0..n).filter(|&atom| potential[atom]).collect()
}

/// The tetrahedral centers the reference's stereo validation keeps
/// (`UnmarkNonStereo`'s ring pass and
/// `RemoveCalculatedNonStereoCenterParities`' path comparison,
/// ichimap2.c, in its standard mode). A potential center whose
/// ligands are pairwise constitutionally distinct is a center — the
/// long-standing rule. A center with a class of equivalent ligands
/// survives through its branches:
///
/// * **Ring branches** (the pair shares a ring system, the case
///   `potential_centers` leaves open): the two paths around the ring
///   are walked in lockstep and the center drops only when they meet
///   no other stereo row — a far stereo atom (defined or `?`) read
///   from both sides changes the numbering parity there, which is not
///   an automorphism. So the center survives iff each branch reaches
///   another potential center: the 1,4-disubstituted ring, the decalin
///   junction, the one-wedged ring whose plain carbon stays `?`. The
///   spiro atom's branches meet only CH2 and it drops.
/// * **Chain branches**: the comparison reads the stereo rows each
///   branch traverses; equal well-defined parities on both sides make
///   the branches identical (the center drops — the C2-symmetric
///   same-handed pair), an ill-defined parity on either path marks
///   the center `?`, and different parities keep it.
///
/// `dependent` marks the centers that survive only through an
/// ill-defined parity.
fn resolved_centers(
    structure: &Structure,
    potential: &[usize],
    ranks: &[u32],
    ligand_symmetry: &[u32],
    allow_at_pseudo: bool,
) -> Vec<Center> {
    let n = structure.atoms.len();
    let systems = crate::canonical::tautomer::ring_systems(structure);
    let defined: Vec<usize> = center_wedges(structure)
        .into_iter()
        .filter(|(_, wedges)| wedges.iter().all(|&(_, down)| down.is_some()))
        .map(|(atom, _)| atom)
        .collect();
    // The canonical parity bit a wedge-defined center speaks.
    let parity_bit = |atom: usize| -> Option<u32> {
        let wedges = &center_wedges(structure)
            .into_iter()
            .find(|(center, _)| *center == atom)?
            .1;
        let center = Center {
            atom,
            neighbors: neighbors_in_bond_order(structure, atom),
            parity: None,
            unknown: false,
            dependent: false,
        };
        let Verdict::Parity(value) = center_parity(structure, &center, wedges)? else {
            return None;
        };
        Some((2 - value) ^ permutation_parity(center.permutation_sequence(ranks)) ^ PARITY_CONSTANT)
    };
    // The potential atoms a path from `ligand` — never back through
    // the center — reaches, with their parity bits (None = ill-defined).
    let branch_rows = |ligand: usize, center: usize| -> Vec<(usize, Option<u32>)> {
        let mut visited = vec![false; n];
        visited[center] = true;
        let mut stack = vec![ligand];
        let mut rows = Vec::new();
        while let Some(current) = stack.pop() {
            if visited[current] {
                continue;
            }
            visited[current] = true;
            if potential.contains(&current) {
                rows.push((
                    current,
                    if defined.contains(&current) {
                        parity_bit(current)
                    } else {
                        None
                    },
                ));
            }
            for &(from, to, _) in &structure.bonds {
                if from == current {
                    stack.push(to);
                } else if to == current {
                    stack.push(from);
                }
            }
        }
        rows
    };
    let mut out = Vec::new();
    for &atom in potential {
        // The SAtZZ gate (ichister.c:1380-1393): no stereo at centers
        // directly bonded to a pseudoatom, unless the option admits
        // them. The gate runs on the WORKING (frame-shift-edited)
        // structure — the caps' new bonds decide.
        if !allow_at_pseudo && structure.pseudo_adjacent(atom) {
            continue;
        }
        let neighbors = neighbors_in_bond_order(structure, atom);
        let mut classes: Vec<u32> = neighbors
            .iter()
            .map(|&ligand| ligand_symmetry[ligand])
            .collect();
        classes.sort_unstable();
        classes.dedup();
        let mut groups: std::collections::BTreeMap<u32, Vec<usize>> = Default::default();
        for &ligand in &neighbors {
            groups
                .entry(ligand_symmetry[ligand])
                .or_default()
                .push(ligand);
        }
        let mut dependent = false;
        let mut kept = classes.len() == neighbors.len();
        for group in groups.values().filter(|group| group.len() > 1) {
            let ring_pair = systems.system[group[0]] == systems.system[group[1]];
            let rows: Vec<Vec<(usize, Option<u32>)>> = group
                .iter()
                .map(|&ligand| branch_rows(ligand, atom))
                .collect();
            if ring_pair {
                // Survives when the ring paths' transposition reaches
                // a stereo atom: one it moves, or one whose neighbour
                // order it reorders (the merge atom read from both
                // sides). A stereo atom hanging off the merged far side
                // is fixed with its neighbours and does not count.
                kept |= group.windows(2).all(|pair| {
                    ring_transposition_touches(
                        structure,
                        potential,
                        atom,
                        pair[0],
                        pair[1],
                        ligand_symmetry,
                    )
                });
                continue;
            }
            // Chain branches: identical rows with every parity defined
            // drop the center; an ill-defined parity marks it `?`.
            let mut bits: Vec<Vec<Option<u32>>> = rows
                .iter()
                .map(|branch| branch.iter().map(|&(_, bit)| bit).collect())
                .collect();
            for branch in &mut bits {
                branch.sort();
            }
            let ill_defined = bits.iter().flatten().any(Option::is_none);
            let identical = bits.windows(2).all(|pair| pair[0] == pair[1]);
            if ill_defined {
                kept = true;
                dependent = true;
            } else {
                kept |= !identical && rows.iter().all(|branch| !branch.is_empty());
            }
        }
        if std::env::var_os("PAIRDBG").is_some() {
            eprintln!(
                "PAIR at={atom} ligands={neighbors:?} classes={classes:?} kept={kept} dependent={dependent}"
            );
        }
        if kept {
            out.push(Center {
                atom,
                neighbors,
                parity: None,
                unknown: false,
                dependent,
            });
        }
    }
    out.sort_by_key(|center| ranks[center.atom]);
    out
}

/// The reference's lockstep walk from a center's two equivalent ring
/// branches (`CreateCheckSymmPaths`): the two paths advance through
/// constitutionally matching atoms until they merge, the transposition
/// pairing what they traverse. The center survives when a potential
/// atom is touched by that transposition — moved by it, or fixed with
/// two of its neighbors exchanged (which changes its neighbor
/// permutation parity: the numbering no automorphism preserves). A
/// walk whose sides stop matching is a difference in itself.
fn ring_transposition_touches(
    structure: &Structure,
    potential: &[usize],
    center: usize,
    left: usize,
    right: usize,
    ligand_symmetry: &[u32],
) -> bool {
    let n = structure.atoms.len();
    let mut tau: Vec<usize> = (0..n).collect();
    let (mut visited_left, mut visited_right) = (vec![false; n], vec![false; n]);
    visited_left[center] = true;
    visited_right[center] = true;
    let forward = |atom: usize, previous: usize| -> Vec<usize> {
        let mut next: Vec<(u32, u32, usize)> = structure
            .bonds
            .iter()
            .filter_map(|&(from, to, kind)| {
                if from == atom && to != previous {
                    Some((to, kind))
                } else if to == atom && from != previous {
                    Some((from, kind))
                } else {
                    None
                }
            })
            .map(|(next, kind)| (ligand_symmetry[next], kind, next))
            .collect();
        next.sort();
        next.into_iter().map(|(_, _, next)| next).collect()
    };
    let mut walked = true;
    let mut stack = vec![(left, right, center, center)];
    while let Some((u1, u2, previous1, previous2)) = stack.pop() {
        if visited_left[u1] {
            continue;
        }
        visited_left[u1] = true;
        visited_right[u2] = true;
        if u1 != u2 {
            tau[u1] = u2;
            tau[u2] = u1;
        }
        let (next1, next2) = (forward(u1, previous1), forward(u2, previous2));
        if next1.len() != next2.len()
            || next1
                .iter()
                .zip(&next2)
                .any(|(&a, &b)| ligand_symmetry[a] != ligand_symmetry[b])
        {
            // The sides stop matching: no symmetry identifies them.
            walked = false;
            break;
        }
        for (&n1, &n2) in next1.iter().zip(&next2) {
            if !visited_left[n1] {
                stack.push((n1, n2, u1, u2));
            }
        }
    }
    if !walked {
        return true;
    }
    // The starting center's own inversion is the premise of the
    // test, not a difference.
    potential.iter().any(|&atom| {
        if atom == center {
            return false;
        }
        if tau[atom] != atom {
            return true;
        }
        // The neighbor list's permutation parity under the transposition.
        let neighbors = neighbors_in_bond_order(structure, atom);
        let mut permuted: Vec<usize> = neighbors.iter().map(|&ligand| tau[ligand]).collect();
        let mut sorted = permuted.clone();
        sorted.sort_unstable();
        let mut original = neighbors.clone();
        original.sort_unstable();
        if sorted != original {
            return true;
        }
        // The parity of the sequence position map.
        let sequence: Vec<usize> = permuted
            .iter()
            .map(|ligand| {
                neighbors
                    .iter()
                    .position(|&candidate| candidate == *ligand)
                    .expect("a rearrangement")
            })
            .collect();
        let _ = &mut permuted;
        inversions(&sequence) % 2 == 1
    })
}

/// Whether a center's ligands are pairwise distinct in the
/// constitutional symmetry (the reference's nSymmRank identity).
fn ligands_distinct(center: &Center, ligand_symmetry: &[u32]) -> bool {
    let mut classes: Vec<u32> = center
        .neighbors
        .iter()
        .map(|&ligand| ligand_symmetry[ligand])
        .collect();
    classes.sort_unstable();
    classes.dedup();
    classes.len() == center.neighbors.len()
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

    /// 2-butanol: atom1 is the center; the wedge rides the bond to the
    /// OH (atom2) unless the layout moves it. Recorded oracle answers:
    /// the canonical numbering is c1-3-4(2)5 (ranks [5,4,2,3,1]).
    fn butanol(wedge: u8, positions: Vec<(f64, f64)>, wedge_bond: usize) -> Structure {
        Structure {
            atoms: vec![
                atom("C", 3),
                atom("C", 1),
                atom("O", 2),
                atom("C", 2),
                atom("C", 3),
            ],
            bonds: vec![(0, 1, 1), (1, 2, 1), (1, 3, 1), (3, 4, 1)],
            stereo_bonds: if wedge == 0 {
                Default::default()
            } else {
                [(wedge_bond, wedge)].into_iter().collect()
            },
            positions,
            isotopic_h: Default::default(),
            protons_hard_moved: false,
            ride_marks: Vec::new(),
            fold_source: Vec::new(),
            taut_ext: Default::default(),
            chiral_flag: false,
            polymer: None,
            smiles_parities: Default::default(),
            bond_directions: Default::default(),
        }
    }

    fn check(name: &str, structure: &Structure, expected: &[(&str, &str)]) {
        let hydrogens = crate::graph::Structure::hydrogens(structure);
        let (adjacency, invariants) = crate::canonical::graph_of(structure);
        let symmetry = crate::canonical::base_symmetry(&adjacency, &invariants);
        let ranks = crate::canonical::canonical_ranks(&adjacency, &invariants, &hydrogens, &[]);
        let ligand_symmetry = crate::canonical::canonical_ranks_and_symmetry(
            &adjacency,
            &invariants,
            &hydrogens,
            &[],
        )
        .1;
        let got = segments(
            structure,
            &hydrogens,
            &ranks,
            &symmetry,
            &ligand_symmetry,
            Emission::default(),
        );
        let want: Vec<(char, String)> = expected
            .iter()
            .map(|(k, v)| (k.chars().next().unwrap(), v.to_string()))
            .collect();
        assert_eq!(got, want, "{name}");
    }

    #[test]
    fn the_probe_grid_reproduces_the_oracle_recordings() {
        // The identity-probe layout: wedge centre->OH up gives /m1,
        // down /m0 (oracle-recorded).
        let layout = vec![
            (12.0, 22.0),
            (72.0, 67.0),
            (132.0, 22.0),
            (72.0, 12.0),
            (132.0, 62.0),
        ];
        check(
            "original up",
            &butanol(1, layout.clone(), 1),
            &[("t", "t4-"), ("m", "m1"), ("s", "s1")],
        );
        check(
            "original down",
            &butanol(6, layout.clone(), 1),
            &[("t", "t4-"), ("m", "m0"), ("s", "s1")],
        );
    }

    #[test]
    fn mirrored_layouts_flip_the_parity_like_the_oracle() {
        // Probe grid A (CH3 west, CH2 north) and its mirror A-m
        // (CH2 south): the same wedge code flips /m between them.
        let a = vec![
            (27.0, 67.0),
            (72.0, 67.0),
            (117.0, 67.0),
            (72.0, 112.0),
            (87.0, 129.0),
        ];
        let a_mirrored = vec![
            (27.0, 67.0),
            (72.0, 67.0),
            (117.0, 67.0),
            (72.0, 22.0),
            (87.0, 5.0),
        ];
        check(
            "A up",
            &butanol(1, a.clone(), 1),
            &[("t", "t4-"), ("m", "m0"), ("s", "s1")],
        );
        check(
            "A down",
            &butanol(6, a.clone(), 1),
            &[("t", "t4-"), ("m", "m1"), ("s", "s1")],
        );
        check(
            "A-m up",
            &butanol(1, a_mirrored.clone(), 1),
            &[("t", "t4-"), ("m", "m1"), ("s", "s1")],
        );
        check(
            "A-m down",
            &butanol(6, a_mirrored, 1),
            &[("t", "t4-"), ("m", "m0"), ("s", "s1")],
        );
    }

    #[test]
    fn no_wedge_carries_no_stereo() {
        let layout = vec![
            (12.0, 22.0),
            (72.0, 67.0),
            (132.0, 22.0),
            (72.0, 12.0),
            (132.0, 62.0),
        ];
        // Default emission drops the all-undefined group...
        assert!(segments(
            &butanol(0, layout.clone(), 1),
            &[3, 1, 2, 2, 3],
            &[5, 4, 2, 3, 1],
            &[1, 2, 3, 4, 5],
            &[1, 2, 3, 4, 5],
            Emission::default()
        )
        .is_empty());
        // ...while the SUU knob keeps it as the bare /t of undefined
        // candidates (the oracle's -SUU recording on the flat probe:
        // t4?).
        assert_eq!(
            segments(
                &butanol(0, layout, 1),
                &[3, 1, 2, 2, 3],
                &[5, 4, 2, 3, 1],
                &[1, 2, 3, 4, 5],
                &[1, 2, 3, 4, 5],
                Emission {
                    keep_undefined: true,
                    label_unknown: false,
                    allow_at_pseudo: false,
                }
            ),
            vec![('t', "t4?".to_string())]
        );
    }
}
