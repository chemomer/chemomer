//! The reference's calculated non-stereo removal
//! (`RemoveCalculatedNonStereo`, ichimap2.c; read at development time,
//! never compiled or called). A stereogenic element — a tetrahedral
//! centre or a double bond — with two constitutionally equivalent
//! ligands is stereogenic only when no transposition of the chemical
//! graph that swaps those ligands preserves every other element's
//! parity. The ligands' branches are walked in lockstep
//! (`CreateCheckSymmPaths`), the transposition pairing what the two
//! sides traverse; the paired elements' parities are then compared
//! (`CalculatedPathsParitiesAreIdentical`):
//!
//! * **the walk fails** — the branches differ, exactly one of a paired
//!   pair carries a tetra parity, or the two paths cross stereo bonds
//!   of different ill-defined state — the element keeps its parity;
//! * **a paired element's parity differs from its twin's**: kept;
//! * **a paired element is ill-defined on either side**: the tested
//!   element turns undefined (`?`) — the NOT_WELL_DEF propagation;
//! * **an element FIXED by the transposition** (the merge atom, a
//!   branch off it) whose neighbour order the transposition reverses:
//!   kept — the new numbering is no automorphism;
//! * **a paired element constitutionally equivalent to the tested one
//!   with an equal parity**: kept (the trimethylcyclopropane clause);
//! * otherwise the paths are identical and the element loses its
//!   parity.
//!
//! Ring pairs (the ligands share a ring system) are judged after the
//! chain pairs, bonds before centres, the whole to a fixed point — a
//! removal in one pass changes the next comparison.

use crate::graph::Structure;

/// A stereo element's parity as the comparison reads it: a centre's
/// canonical bit or a bond's half-parity join when well defined, else
/// the ill-defined state the standard prints `?` and SLUUD splits.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Parity {
    Defined(u32),
    Undefined,
    Unknown,
}

impl Parity {
    /// `Some(true)` for the wiggly unknown, `Some(false)` for the
    /// undefined parity, `None` when well defined.
    fn ill_defined(self) -> Option<bool> {
        match self {
            Self::Undefined => Some(false),
            Self::Unknown => Some(true),
            Self::Defined(_) => None,
        }
    }
}

/// One stereo bond's topology — the reference's `(at_1, i_next_at_1,
/// at_2, i_next_at_2)`: each end with the neighbour it faces across
/// the stereo bond. A double bond faces its own pair both ways; a
/// cumulene chain's ends each face the first middle atom, and the
/// middle atoms ride between them (`>X=C=C=Y<`: one, an allene — a
/// stereocentre printed at the middle atom; `>X=C=C=C=Y<`: two, a
/// long stereogenic bond). The reference stores an allene at its two
/// ends only, so a walk crossing the chain sees a stereo bond when
/// it steps from an end and a plain bond when it steps from a middle.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Topology {
    /// `(end, the neighbour it faces)`, per end.
    pub faces: [(usize, usize); 2],
    /// The middle atoms from the first face's end to the second's,
    /// `chain` of them (`MAX_CUMULENE_LEN` = 2).
    pub middles: [usize; 2],
    /// 0 for a double bond; odd makes an allene.
    pub chain: u8,
}

impl Topology {
    /// A double bond's topology.
    pub(crate) fn double(from: usize, to: usize) -> Self {
        Self {
            faces: [(from, to), (to, from)],
            middles: [0, 0],
            chain: 0,
        }
    }

    /// The two end atoms.
    pub(crate) fn ends(self) -> (usize, usize) {
        (self.faces[0].0, self.faces[1].0)
    }

    /// The atom the stereocentre sits on: an allene's middle, else
    /// `None` (a bond, printed between its ends).
    pub(crate) fn allene_center(self) -> Option<usize> {
        (self.chain % 2 == 1).then(|| self.middles[self.chain as usize / 2])
    }
}

/// The stereo elements of one perception: every potential centre and
/// every candidate stereo bond (a double bond or a cumulene chain)
/// with its parity, `None` once removed.
#[derive(Debug, Default)]
pub(crate) struct Elements {
    /// `(atom, parity)` per potential tetrahedral centre.
    pub centers: Vec<(usize, Option<Parity>)>,
    /// `(topology, parity)` per candidate stereo bond.
    pub bonds: Vec<(Topology, Option<Parity>)>,
}

impl Elements {
    fn center(&self, atom: usize) -> Option<Parity> {
        self.centers
            .iter()
            .find(|(other, _)| *other == atom)
            .and_then(|(_, parity)| *parity)
    }

    /// The stereo bond a walk crosses stepping `a → b`: the element
    /// whose face is exactly that step — a chain's end facing its
    /// middle, never its middle facing an end.
    fn bond(&self, a: usize, b: usize) -> Option<Parity> {
        self.bonds.iter().find_map(|&(topology, parity)| {
            topology.faces.contains(&(a, b)).then_some(parity).flatten()
        })
    }

    /// Whether the atom carries a stereo bond (an end, never a chain's
    /// middle).
    fn is_bond_end(&self, atom: usize) -> bool {
        self.bonds.iter().any(|&(topology, parity)| {
            parity.is_some() && topology.faces.iter().any(|&(end, _)| end == atom)
        })
    }
}

/// The element under test.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Tested {
    Center(usize),
    /// A stereo bond at one of its faces (the end the ligand pair
    /// sits on).
    Bond {
        topology: Topology,
        face: usize,
    },
}

impl Tested {
    fn is_edge(self, a: usize, b: usize) -> bool {
        match self {
            Self::Bond { topology, .. } => topology.faces.contains(&(a, b)),
            Self::Center(_) => false,
        }
    }

    /// The tested bond's topology.
    fn topology(self) -> Option<Topology> {
        match self {
            Self::Bond { topology, .. } => Some(topology),
            Self::Center(_) => None,
        }
    }
}

/// What one comparison decided.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Outcome {
    Keep,
    Remove,
    /// The NOT_WELL_DEF propagation; the bit is the UNKNOWN state
    /// (`u`), else UNDEFINED (`?`).
    Undefined(bool),
}

/// The graph view the passes read.
struct Context<'a> {
    structure: &'a Structure,
    ligand_symmetry: &'a [u32],
    systems: Vec<usize>,
    neighbors: Vec<Vec<usize>>,
}

impl<'a> Context<'a> {
    fn new(structure: &'a Structure, ligand_symmetry: &'a [u32]) -> Self {
        let n = structure.atoms.len();
        let mut neighbors = vec![Vec::new(); n];
        for &(from, to, _) in &structure.bonds {
            neighbors[from].push(to);
            neighbors[to].push(from);
        }
        Self {
            structure,
            ligand_symmetry,
            systems: crate::canonical::tautomer::ring_systems(structure).system,
            neighbors,
        }
    }

    /// The next atoms of a walk step, excluding the previous one, in
    /// the lockstep order: class, bond kind, index.
    fn forward(&self, atom: usize, previous: usize) -> Vec<usize> {
        let mut next: Vec<(u32, u32, usize)> = self
            .structure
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
            .map(|(next, kind)| (self.ligand_symmetry[next], kind, next))
            .collect();
        next.sort();
        next.into_iter().map(|(_, _, next)| next).collect()
    }
}

/// The lockstep walk's transposition.
struct Traversal {
    /// The pairing: `tau[a]` is `a`'s twin, itself when fixed.
    tau: Vec<usize>,
    left: Vec<bool>,
    right: Vec<bool>,
}

impl Traversal {
    fn moved(&self, atom: usize) -> bool {
        self.tau[atom] != atom
    }

    /// The reference's `GetPermutationParity` comparison at a fixed
    /// element: whether the transposition reverses the order of its
    /// neighbours besides `avoid` (or brings an outside atom in).
    fn reorder(&self, neighbors: &[usize], avoid: usize) -> bool {
        let ligands: Vec<usize> = neighbors.iter().copied().filter(|&l| l != avoid).collect();
        let permuted: Vec<usize> = ligands.iter().map(|&l| self.tau[l]).collect();
        let mut sorted = permuted.clone();
        sorted.sort_unstable();
        let mut original = ligands.clone();
        original.sort_unstable();
        if sorted != original {
            return true;
        }
        let sequence: Vec<usize> = permuted
            .iter()
            .map(|ligand| {
                ligands
                    .iter()
                    .position(|&l| l == *ligand)
                    .expect("a rearrangement")
            })
            .collect();
        crate::canonical::stereo::inversions(&sequence) % 2 == 1
    }
}

/// `CreateCheckSymmPaths`: the two branches advance through
/// constitutionally matching atoms, paired as traversed; a mismatch,
/// an asymmetric visit, a stereo bond on one side only, or a paired
/// pair whose parities disagree ends the walk in failure.
fn traverse(
    ctx: &Context,
    elements: &Elements,
    tested: Tested,
    start: usize,
    from_left: usize,
    from_right: usize,
) -> Option<Traversal> {
    let n = ctx.structure.atoms.len();
    let mut walk = Traversal {
        tau: (0..n).collect(),
        left: vec![false; n],
        right: vec![false; n],
    };
    walk.left[start] = true;
    walk.right[start] = true;
    let mut stack = vec![(from_left, from_right, start, start)];
    while let Some((u1, u2, previous1, previous2)) = stack.pop() {
        if walk.left[u1] || walk.right[u2] {
            // A pair entered twice must pair the same atoms
            // (`CheckNextSymmNeighborsAndBonds`' visited-state check).
            if walk.left[u1] && walk.right[u2] && walk.tau[u1] == u2 {
                continue;
            }
            return None;
        }
        if u1 != u2 {
            // One of the pair stereogenic, the other not: the paths
            // cannot be told apart by comparison. A stereo-bond end is
            // exempt — the bond loop judges it.
            if !elements.is_bond_end(u1) && !elements.is_bond_end(u2) {
                match (elements.center(u1), elements.center(u2)) {
                    (None, None) => {}
                    (Some(p1), Some(p2)) if p1.ill_defined() != p2.ill_defined() => return None,
                    (Some(_), Some(_)) => {}
                    _ => return None,
                }
            }
            if ctx.neighbors[u1].len() != ctx.neighbors[u2].len() {
                return None;
            }
        }
        walk.left[u1] = true;
        walk.right[u2] = true;
        if u1 != u2 {
            walk.tau[u1] = u2;
            walk.tau[u2] = u1;
        }
        let (next1, next2) = (ctx.forward(u1, previous1), ctx.forward(u2, previous2));
        if next1.len() != next2.len() {
            return None;
        }
        for (&n1, &n2) in next1.iter().zip(&next2) {
            if ctx.ligand_symmetry[n1] != ctx.ligand_symmetry[n2] {
                return None;
            }
            let (visited1, visited2) = (walk.left[n1], walk.right[n2]);
            if visited1 && visited2 {
                if walk.tau[n1] != n2 {
                    return None;
                }
            } else if visited1 || visited2 {
                return None;
            }
            // The crossed edges: a stereo bond and a plain bond differ;
            // two stereo bonds of different ill-defined state differ.
            let (edge1, edge2) = (elements.bond(u1, n1), elements.bond(u2, n2));
            if edge1.is_some() != edge2.is_some() {
                return None;
            }
            if let (Some(p1), Some(p2)) = (edge1, edge2) {
                let (skip1, skip2) = (tested.is_edge(u1, n1), tested.is_edge(u2, n2));
                if skip1 != skip2 {
                    return None;
                }
                if !skip1 && p1.ill_defined() != p2.ill_defined() {
                    return None;
                }
            }
            if !visited1 {
                stack.push((n1, n2, u1, u2));
            }
        }
    }
    Some(walk)
}

/// The comparison over one ligand pair: `Keep`, `Remove`, or the
/// ill-defined propagation.
fn judge(
    ctx: &Context,
    elements: &Elements,
    tested: Tested,
    left: usize,
    right: usize,
    ring: bool,
) -> Outcome {
    let start = match tested {
        Tested::Center(atom) => atom,
        Tested::Bond { topology, face } => topology.faces[face].0,
    };
    let Some(walk) = traverse(ctx, elements, tested, start, left, right) else {
        return Outcome::Keep;
    };
    // The tested element's other attachments must move with the
    // transposition — an unmoved one leaves its parity unchanged, so
    // the swap proves nothing. A tested bond's opposite atom counts
    // the same way.
    let mut others: Vec<usize> = ctx.neighbors[start]
        .iter()
        .copied()
        .filter(|&atom| atom != left && atom != right)
        .collect();
    if let Tested::Bond { topology, face } = tested {
        let (opposite, opposite_partner) = topology.faces[1 - face];
        others.retain(|&atom| atom != topology.faces[face].1);
        if walk.left[opposite] || walk.right[opposite] {
            others.extend(
                ctx.neighbors[opposite]
                    .iter()
                    .copied()
                    .filter(|&a| a != opposite_partner),
            );
        }
    }
    if others.iter().any(|&atom| walk.moved(atom)) {
        return Outcome::Keep;
    }
    let mut unknown = false;
    let mut undefined = false;
    let mut equivalent = false;
    for &(atom, parity) in &elements.centers {
        let Some(parity) = parity else { continue };
        if matches!(tested, Tested::Center(start) if start == atom) {
            continue;
        }
        let (s1, s2) = (walk.left[atom], walk.right[atom]);
        if !s1 && !s2 {
            continue;
        }
        if s1 && s2 {
            if !ring {
                // A chain walk never traverses one element on both
                // sides; reaching one means the branches meet.
                return Outcome::Keep;
            }
            if !walk.moved(atom) {
                if walk.reorder(&ctx.neighbors[atom], usize::MAX) {
                    return Outcome::Keep;
                }
                continue;
            }
        }
        if atom > walk.tau[atom] {
            continue; // the twin's entry speaks for the pair
        }
        let Some(twin) = elements.center(walk.tau[atom]) else {
            return Outcome::Keep;
        };
        match (parity, twin) {
            (Parity::Defined(a), Parity::Defined(b)) => {
                if a != b {
                    return Outcome::Keep;
                }
                if ring && ctx.ligand_symmetry[atom] == ctx.ligand_symmetry[start] {
                    equivalent = true;
                }
            }
            _ => {
                unknown |= parity.ill_defined() == Some(true) || twin.ill_defined() == Some(true);
                undefined |=
                    parity.ill_defined() == Some(false) || twin.ill_defined() == Some(false);
            }
        }
    }
    for &(topology, parity) in &elements.bonds {
        let Some(parity) = parity else { continue };
        let [(a, partner_a), (b, partner_b)] = topology.faces;
        if tested.topology() == Some(topology) {
            continue;
        }
        let (t1, t2) = (walk.left[a] && walk.left[b], walk.right[a] && walk.right[b]);
        if !t1 && !t2 {
            continue;
        }
        if t1 && t2 && !ring {
            return Outcome::Keep;
        }
        let (moved_a, moved_b) = (walk.moved(a), walk.moved(b));
        if !moved_a && !moved_b {
            if ring
                && (walk.reorder(&ctx.neighbors[a], partner_a)
                    || walk.reorder(&ctx.neighbors[b], partner_b))
            {
                return Outcome::Keep;
            }
            continue;
        }
        if moved_a != moved_b {
            // The transposed bond is no stereo bond under the new
            // numbering (`GetStereoNeighborPos` fails).
            return Outcome::Keep;
        }
        let Some(twin) = elements.bond(walk.tau[a], walk.tau[partner_a]) else {
            return Outcome::Keep;
        };
        match (parity, twin) {
            (Parity::Defined(x), Parity::Defined(y)) => {
                if x != y {
                    return Outcome::Keep;
                }
                if ring {
                    if let Some(tested_topology) = tested.topology() {
                        let (s, o) = tested_topology.ends();
                        let (cs, co, ca, cb) = (
                            ctx.ligand_symmetry[s],
                            ctx.ligand_symmetry[o],
                            ctx.ligand_symmetry[a],
                            ctx.ligand_symmetry[b],
                        );
                        if (cs == ca && co == cb) || (cs == cb && co == ca) {
                            equivalent = true;
                        }
                    }
                }
            }
            _ => {
                unknown |= parity.ill_defined() == Some(true) || twin.ill_defined() == Some(true);
                undefined |=
                    parity.ill_defined() == Some(false) || twin.ill_defined() == Some(false);
            }
        }
    }
    if equivalent {
        return Outcome::Keep;
    }
    if unknown {
        return Outcome::Undefined(true);
    }
    if undefined {
        return Outcome::Undefined(false);
    }
    Outcome::Remove
}

/// The NOT_WELL_DEF replacement: a defined element takes the new state,
/// an undefined one takes the UNKNOWN state (`?` yields to `u`), an
/// unknown one keeps it.
fn replace(current: Parity, outcome: Outcome) -> Option<Parity> {
    match (current, outcome) {
        (_, Outcome::Remove) => None,
        (Parity::Undefined, Outcome::Undefined(true)) => Some(Parity::Unknown),
        (Parity::Undefined, _) | (Parity::Unknown, _) => Some(current),
        (Parity::Defined(_), Outcome::Undefined(true)) => Some(Parity::Unknown),
        (Parity::Defined(_), Outcome::Undefined(false)) => Some(Parity::Undefined),
        (_, Outcome::Keep) => Some(current),
    }
}

/// One pass over the bonds or the centres, in the chain or the ring
/// mode; whether anything changed. A bond is tested at each of its
/// ends that carries two attachments besides the partner
/// (`at[i1].valence == 3`).
fn pass(ctx: &Context, elements: &mut Elements, bonds: bool, ring: bool) -> bool {
    let mut work: Vec<(usize, Tested, Vec<usize>)> = Vec::new();
    if bonds {
        for (key, &(topology, _)) in elements.bonds.iter().enumerate() {
            for (face, &(end, other)) in topology.faces.iter().enumerate() {
                let ligands: Vec<usize> = ctx.neighbors[end]
                    .iter()
                    .copied()
                    .filter(|&atom| atom != other)
                    .collect();
                if ligands.len() == 2 {
                    work.push((key, Tested::Bond { topology, face }, ligands));
                }
            }
        }
    } else {
        for &(atom, _) in &elements.centers {
            work.push((atom, Tested::Center(atom), ctx.neighbors[atom].clone()));
        }
    }
    let mut changed = false;
    for (key, tested, ligands) in work {
        let current = if bonds {
            elements.bonds.get(key).and_then(|(_, state)| *state)
        } else {
            elements
                .centers
                .iter()
                .find(|(atom, _)| *atom == key)
                .and_then(|(_, state)| *state)
        };
        let Some(current) = current else { continue };
        let mut state = current;
        let mut removed = false;
        'pairs: for j in 0..ligands.len() {
            for k in j + 1..ligands.len() {
                let (a, b) = (ligands[j], ligands[k]);
                if ctx.ligand_symmetry[a] != ctx.ligand_symmetry[b] {
                    continue;
                }
                if (ctx.systems[a] == ctx.systems[b]) != ring {
                    continue;
                }
                match judge(ctx, elements, tested, a, b, ring) {
                    Outcome::Keep => {}
                    Outcome::Remove => {
                        removed = true;
                        break 'pairs;
                    }
                    outcome => {
                        let Some(next) = replace(state, outcome) else {
                            removed = true;
                            break 'pairs;
                        };
                        if next != state {
                            state = next;
                            *if bonds {
                                &mut elements.bonds[key].1
                            } else {
                                &mut elements
                                    .centers
                                    .iter_mut()
                                    .find(|(atom, _)| *atom == key)
                                    .expect("the centre")
                                    .1
                            } = Some(state);
                            changed = true;
                        }
                    }
                }
            }
        }
        if removed {
            *if bonds {
                &mut elements.bonds[key].1
            } else {
                &mut elements
                    .centers
                    .iter_mut()
                    .find(|(atom, _)| *atom == key)
                    .expect("the centre")
                    .1
            } = None;
            changed = true;
        }
    }
    changed
}

/// The removal to its fixed point: bonds, then centres, chain pairs
/// then ring pairs, repeated while anything changed.
pub(crate) fn resolve(structure: &Structure, elements: &mut Elements, ligand_symmetry: &[u32]) {
    let ctx = Context::new(structure, ligand_symmetry);
    loop {
        let mut changed = false;
        for bonds in [true, false] {
            changed |= pass(&ctx, elements, bonds, false);
            changed |= pass(&ctx, elements, bonds, true);
        }
        if !changed {
            break;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn an_undefined_element_yields_to_the_unknown_state_only() {
        assert_eq!(
            replace(Parity::Defined(0), Outcome::Undefined(false)),
            Some(Parity::Undefined)
        );
        assert_eq!(
            replace(Parity::Defined(1), Outcome::Undefined(true)),
            Some(Parity::Unknown)
        );
        assert_eq!(
            replace(Parity::Undefined, Outcome::Undefined(false)),
            Some(Parity::Undefined)
        );
        assert_eq!(
            replace(Parity::Undefined, Outcome::Undefined(true)),
            Some(Parity::Unknown)
        );
        assert_eq!(
            replace(Parity::Unknown, Outcome::Undefined(false)),
            Some(Parity::Unknown)
        );
        assert_eq!(replace(Parity::Defined(0), Outcome::Remove), None);
    }
}
