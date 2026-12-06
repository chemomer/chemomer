//! The isotopic stereocentres: tetrahedral carbons whose single
//! isotopic hydrogen makes four distinct ligands. The main layer is
//! isotope-blind — a CHD carbon reads as CH2 there — so these centres
//! exist only in the isotopic stereo layer (`/i…/t…/m…/s…`), where the
//! reference lists them beside the main centres.
//!
//! The candidate is the reference's `can_be_a_stereo_atom_with_isotopic_H`
//! (ichister.c) in its organic shape: a carbon with one plain and one
//! isotopic implicit hydrogen (CHD, CHT) and two constitutionally
//! distinct heavy neighbours. A carbon with three heavy neighbours and
//! a T is a MAIN centre (CH with three heavy ligands); CD2 has two
//! identical ligands; a planar C–D is never a centre (the oracle
//! battery: `bcd-obenzene` prints `/i2D` alone).
//!
//! The hand is read exactly as a three-ligand centre's — the two heavy
//! neighbours and the explicit isotope's DRAWN position, lifted by
//! its bond's code — with the plain hydrogen closing the tetrahedron
//! ([`super::tetra_geometry`]). The reference reads its removed
//! hydrogens' coordinates the same way (`set_stereo_atom_parity`, the
//! `at_removed_H` loop); a CHD drawn without a wedge stays undefined.

use crate::graph::Structure;

/// One isotopic centre's derived state (the main layer's `Center`
/// shape, reduced to what the isotopic layer prints).
#[derive(Debug, Clone)]
pub(crate) struct IsotopicCenter {
    pub atom: usize,
    /// The canonical parity bit, `None` when undefined. Read here for
    /// the CHD centres only — a main-shaped centre's bit is the main
    /// layer's (the caller carries it over).
    pub parity: Option<u32>,
    /// The geometry value the stereo rows carry (the row machinery
    /// composes the ligand permutation); `None` when undefined.
    pub geometry: Option<u32>,
    /// A wiggly bond at the centre: UNKNOWN parity.
    pub unknown: bool,
    /// A carbon whose single isotopic hydrogen makes it a centre
    /// (CHD); `false` for a main-shaped centre the isotopic pass keeps.
    pub isotopic_hydrogen: bool,
    /// The heavy neighbours in neighbour order (the row's ligands).
    pub neighbors: Vec<usize>,
}

/// The centres of the reference's ISOTOPIC stereo pass, in
/// canonical-rank order: every tetrahedral centre the pass judges with
/// — the main layer's shapes AND the CHD shapes — resolved together
/// over the union through the calculated removal
/// ([`super::non_stereo`]), beside the same double bonds. The set is a
/// superset of the main layer's: a main-shaped carbon whose equivalent
/// branches reach a CHD centre survives here where the main pass,
/// blind to the isotope, dropped it. The CHD centres' hands are read
/// here; a main-shaped centre carries no bit (the caller takes it from
/// the main layer).
pub(crate) fn centers(
    structure: &Structure,
    hydrogens: &[u32],
    ranks: &[u32],
    ligand_symmetry: &[u32],
    allow_at_pseudo: bool,
) -> Vec<IsotopicCenter> {
    use super::non_stereo::Parity;
    use super::stereo::{neighbors_in_bond_order, potential_centers_shaped, resolve_elements};
    let isotopic_hydrogen = |atom: usize| -> bool {
        structure
            .isotopic_h
            .get(&atom)
            .is_some_and(|&(deuteriums, tritiums)| deuteriums + tritiums == 1)
            && hydrogens[atom] == 2
            && neighbors_in_bond_order(structure, atom).len() == 2
    };
    let main_shape = |atom: usize| super::stereo::main_center_shape(structure, atom, hydrogens);
    let candidates = potential_centers_shaped(
        structure,
        ligand_symmetry,
        &|atom| main_shape(atom) || isotopic_hydrogen(atom),
        &[],
    );
    let (resolved, _) = resolve_elements(
        structure,
        hydrogens,
        ranks,
        ligand_symmetry,
        allow_at_pseudo,
        &candidates,
    );
    let mut out = Vec::new();
    for (atom, state) in resolved.centers {
        let Some(state) = state else { continue };
        let neighbors = neighbors_in_bond_order(structure, atom);
        let mut center = IsotopicCenter {
            atom,
            parity: match state {
                Parity::Defined(bit) => Some(bit),
                _ => None,
            },
            geometry: None,
            unknown: state == Parity::Unknown,
            isotopic_hydrogen: isotopic_hydrogen(atom),
            neighbors,
        };
        // The row's geometry value for a CHD centre the pass kept
        // defined — the explicit isotope's drawn position.
        if center.isotopic_hydrogen && center.parity.is_some() {
            if let Some(super::stereo::ExplicitRead::Parity(value)) =
                super::stereo::explicit_hydrogen_read(structure, atom, &center.neighbors)
            {
                center.geometry = Some(value);
            }
        }
        out.push(center);
    }
    out.sort_by_key(|center| ranks[center.atom]);
    out
}

#[cfg(test)]
mod tests {
    use super::super::tetra_geometry::Lift;

    #[test]
    fn the_fold_codes_map_onto_the_geometry_lifts() {
        assert_eq!(Lift::from_code(1), Lift::Up);
        assert_eq!(Lift::from_code(2), Lift::Down);
        assert_eq!(Lift::from_code(3), Lift::Either);
        assert_eq!(Lift::from_code(0), Lift::Plane);
    }
}
