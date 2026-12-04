//! The AuxInfo emitter: the auxiliary information the reference
//! writes beside every identifier — the canonical numbering of the
//! input atoms (`/N:`), the constitutional equivalence classes
//! (`/E:`), the normalized charges (`/CRV:`), and the reversibility
//! echo of the ORIGINAL submitted structure (`/rA`, `/rB`, `/rC`).
//! The canonical fields read the normalized structure the layers
//! speak; the echo fields are a pure function of the parse, explicit
//! hydrogens and all (the reference's `WriteOrigAtoms` /
//! `WriteOrigBonds` / `WriteOrigCoord`, ichiprt1.c).

use crate::canonical::fixedh::FixedH;
use crate::error::Result;
use crate::graph::Structure;
use crate::layers::hydrogen::canonical_ranks_for;
use crate::layers::standardization;
use crate::options::Options;

/// The rendered `/N:` numbering — the original atom numbers in
/// canonical order (the shared recipe of the main block and the /F:
/// second pass).
fn canonical_numbering(
    working: &Structure,
    ranks: &[u32],
    original_index: &[usize],
) -> Vec<String> {
    let mut order: Vec<usize> = (0..working.atoms.len()).collect();
    order.sort_by_key(|&atom| ranks[atom]);
    order
        .iter()
        .map(|&atom| (original_index[atom] + 1).to_string())
        .collect()
}

/// The non-singleton equivalence classes as sorted member lists —
/// members by canonical number, classes ordered by their minimum (the
/// shared recipe of the main `/E:` and the /F: second pass).
fn equivalence_classes(symmetry: &[u32], ranks: &[u32]) -> Vec<Vec<u32>> {
    let mut classes: std::collections::BTreeMap<u32, Vec<u32>> = Default::default();
    for (atom, class) in symmetry.iter().enumerate() {
        classes.entry(*class).or_default().push(ranks[atom]);
    }
    let mut equivalents: Vec<Vec<u32>> = classes
        .into_values()
        .filter(|members| members.len() > 1)
        .map(|mut members| {
            members.sort_unstable();
            members
        })
        .collect();
    equivalents.sort();
    equivalents
}

/// The rendered class text — `(2,3)(4,5)` (the `/E:` field shape).
pub(crate) fn render_equivalents(equivalents: &[Vec<u32>]) -> String {
    equivalents
        .iter()
        .map(|members| {
            format!(
                "({})",
                members
                    .iter()
                    .map(|m| m.to_string())
                    .collect::<Vec<_>>()
                    .join(",")
            )
        })
        .collect()
}

/// The AuxInfo line for a submitted structure (`original`, exactly as
/// parsed) and its normalized form (`working`, the one the layers
/// read). `proton_shift` is the net protons the (DE)PROTONATION
/// standardization moved — the `/p` layer's pinned-path value. The
/// options ride along: `SNon` clears the inverted-stereo block (the
/// oracle's SNon recordings drop `/it:` while keeping the
/// stereo-informed numbering). The Fixed-H analysis (`fixed`) appends
/// the `/F:` repetition block when the identifier's /f carried
/// non-isotopic content (`fixed_block`) — ichiprt1.c's aux second
/// pass over the TAUT_NON INChI with AL_FIXH tags.
pub fn aux_info(
    original: &Structure,
    working: &Structure,
    proton_shift: i32,
    options: &Options,
    fixed: Option<&FixedH>,
    fixed_block: bool,
) -> Result<String> {
    standardization::ensure_typable_charges(working)?;
    let counts = standardization::adjusted_hydrogens(working);
    let ranks = canonical_ranks_for(working);
    // One registration fixpoint feeds both the group reading and the
    // salt-phase completion (the norm digit's salt bit).
    let (groups, salt_done) =
        crate::canonical::tautomer::mobile_groups_and_salt(working, &counts, &ranks);

    // The normalization-type digit (the reference's io.bTautomeric):
    // +1 a tautomeric representation exists — a registered mobile
    // group holding real hydrogen, or the normalization moved protons
    // (the `/p` layer — the reference's FLAG_NORM_CONSIDER_TAUT
    // marker), or an exchangeable isotopic H sits on a heteroatom
    // (the reference's isotopic-endpoint branch). +1 the salt bit —
    // real emitted t-groups AND the post-taut-cycle salt phase
    // completed (the reference: ichimak2.c sets INCHI_FLAG_ACID_TAUT
    // only under `SortTautomerGroupsAndEndpoints() > 0` — real
    // t-groups in the emitted identifier — AND bTautFlagsDone &
    // TG_FLAG_ALL_SALT_DONE, the salt step 0 / step 1 / terminal
    // merge completions; ichiprt1.c adds it under `if
    // (io.bTautomeric)`). +4 a hard (DE)PROTONATION moved a proton.
    // The salt and hard bits count only when the +1 did (the
    // reference adds them under `if (io.bTautomeric)`); charge-only
    // c-point registrations are not t-groups and count nothing. The
    // salt phase runs read-only here: the registration rounds and
    // their (Hn) folds are the identifier's — only their completions
    // are recorded.
    let real_h = |group: &crate::canonical::tautomer::MobileGroup| group.count > group.charge;
    let real_groups = groups.iter().any(&real_h);
    let tautomeric = real_groups;
    let has_p = proton_shift != 0 || standardization::proton_layer(working).is_some();
    let iso_exchangeable = exchangeable_isotopic_h(working, &counts);
    let mut norm = i32::from(tautomeric || has_p || iso_exchangeable);
    if norm > 0 {
        norm += i32::from(real_groups && salt_done);
        norm += 4 * i32::from(working.protons_hard_moved);
    }

    let (adjacency, invariants) = crate::canonical::graph_of(working);
    // The aux speaks the numbering and symmetry of the representation
    // the reference fills AuxInfo from: for a tautomeric structure the
    // NON-TAUT one (mobile H removed from the endpoints, no t-group
    // rows), otherwise the structure as the layers read it. Chiral
    // structures number by the STEREO-informed canonicalization (the
    // reference's nCanonOrdStereo): the terminal compare extends with
    // the stereo rows, and when the inverted-parity pass wins its
    // numbering is adopted (nCompInv2Abs = -1) — the verdict also
    // decides the `/it:` inverted-stereo block.
    let ranks_aux;
    let symmetry;
    let mut inverted_block = String::new();
    // Chiral structures number by the STEREO-informed canonicalization
    // (the reference's nCanonOrdStereo): the terminal compare extends
    // with the stereo rows, and when the inverted-parity pass wins its
    // numbering is adopted (nCompInv2Abs = -1) — the verdict also
    // decides the `/it:` inverted-stereo block. Tautomeric structures
    // rank the NON-TAUT representation (mobile H stripped, no t-group
    // rows); the helper mirrors that input assembly.
    if let Some(verdict) = crate::canonical::stereo::informed_verdict(
        working,
        &counts,
        &ranks,
        tautomeric,
        options.stereo_at_zz,
        // The double-bond descriptors ride the DoNotAddH path only —
        // corpus arbitration (see informed_verdict).
        options.do_not_add_h,
    ) {
        // SNon withholds the stereo layers and the inverted-stereo
        // fields alike (ichiparm.c:248–253): the block never prints
        // under that mode. The stereo-TYPE modes (SRel/SRac/SUCF)
        // suppress it too — their rows are already the lexicographic
        // minimum, so there is no inverted pass to speak of
        // (witnessed: the CRU recordings carry /it:im under the
        // default and under SUU, never under SRel/SRac/SUCF).
        let marker = verdict.sign != 0
            && !options.no_stereo
            && options.requested_stereo_type().is_none()
            && !options.chiral_flag_stereo
            && crate::canonical::stereo::inverted_marker(&verdict);
        ranks_aux = verdict.ranks;
        symmetry = verdict.symmetry;
        if marker {
            inverted_block = "/it:im".to_string();
        }
    } else if tautomeric {
        // The tautomeric aux numbering speaks the TAUT pass: the
        // t-group nodes join the canonicalization over the base pass's
        // equitable seed, so the numbering and the equivalence classes
        // see the group membership (an acid pair ranks ahead of a
        // non-endpoint twin, and the pair alone is the class). Without
        // stereo-bond marks the taut layer runs no stereo pass
        // (`bCanonStereo` false over an empty stereo CT) and reads the
        // TAUT walk's own order; with marks the numbering goes through
        // the pass's FixCanonEquivalenceInfo hand-off (nCanonOrdStereo).
        let mask = crate::canonical::tautomer::endpoint_mask(working, &counts);
        let notaut = crate::canonical::tautomer::without_mobile_h(&counts, &mask);
        let groups_charged =
            crate::canonical::tautomer::main_canon_groups_charged(working, &counts);
        let (ranks, classes) = if groups_charged.is_empty() || !options.do_not_add_h {
            crate::canonical::canonical_ranks_and_symmetry(&adjacency, &invariants, &notaut, &[])
        } else {
            crate::canonical::taut_layer_ranks(
                working,
                &counts,
                &adjacency,
                &invariants,
                &notaut,
                &groups_charged,
            )
        };
        ranks_aux = ranks;
        symmetry = classes;
    } else {
        let groups_rows = crate::canonical::main_canon_groups(working, &counts);
        let (ranks, classes) = crate::canonical::canonical_ranks_and_symmetry(
            &adjacency,
            &invariants,
            &counts,
            &groups_rows,
        );
        // The stereo pass's numbering (the reference's nCanonOrdStereo):
        // the pass runs on every structure — center-free included — and
        // the aux reads its order in the no-stereo branch too
        // (ichimak2.c). Under DoNotAddH the zero coordinates leave the
        // eligible double bonds at AB_PARITY_UNDF, and the pass's
        // mapping walk reorders within the base winner's equivalence
        // classes; the equivalence classes themselves stay the base
        // orbits (pCS->nSymmRank never sees the pass), decoded under
        // the new numbering.
        ranks_aux = if options.do_not_add_h {
            let marks =
                crate::canonical::stereo_walk::undf_bond_marks(working, &counts, &ranks, &classes);
            if marks.is_empty() {
                ranks
            } else {
                crate::canonical::stereo_walk::stereo_pass_ranks(
                    &adjacency, &ranks, &classes, &marks,
                )
                .unwrap_or(ranks)
            }
        } else {
            ranks
        };
        symmetry = classes;
    }

    let mut out = format!("AuxInfo=1/{norm}/N:");
    // `/N:` — the ORIGINAL atom numbers in canonical order (the
    // reference's nOrigAtNosInCanonOrd reads orig_at_number; the
    // normalized structure's indices shift when explicit hydrogen
    // atoms folded away, so the fold's own source map supplies the
    // exact correspondence — hydrogen-bearing originals included,
    // H2's surviving atom is original atom 1 or 2 by the fold).
    let original_index: Vec<usize> = if working.fold_source.is_empty() {
        (0..original.atoms.len()).collect()
    } else {
        working.fold_source.clone()
    };
    let numbering: Vec<String> = canonical_numbering(working, &ranks_aux, &original_index);
    let main_numbering = numbering.clone();
    out.push_str(&numbering.join(","));

    // `/E:` — the constitutional equivalence classes: members by
    // canonical number, non-singleton classes only, classes ordered
    // by their minimum.
    let equivalents_main = equivalence_classes(&symmetry, &ranks_aux);
    let equivalents = equivalents_main.clone();
    if !equivalents.is_empty() {
        out.push_str("/E:");
        out.push_str(&render_equivalents(&equivalents));
    }

    // `/gE:` — equivalence of the registered mobile groups: groups
    // whose members fill the same symmetry classes are one class,
    // labelled by the groups' 1-based positions in the identifier.
    // Only t-group-born registrations (real mobile hydrogen) speak —
    // charge-only c-points register no identifier rows.
    let taut_groups: Vec<usize> = groups
        .iter()
        .enumerate()
        .filter(|(_, group)| group.count > group.charge)
        .map(|(index, _)| index)
        .collect();
    if taut_groups.len() > 1 {
        // The member ranks re-resolve through the numbering the groups
        // were rendered with (`ranks` — the layer numbering whose order
        // also fixes the identifier's group positions); the aux's own
        // `ranks_aux` may speak another model (the NON-TAUT pass under
        // DoNotAddH) and cannot map them.
        let atom_of_rank = |rank: u32| ranks.iter().position(|&r| r == rank);
        let mut signatures: std::collections::BTreeMap<Vec<u32>, Vec<usize>> = Default::default();
        for index in &taut_groups {
            let group = &groups[*index];
            let mut signature: Vec<u32> = group
                .ranks
                .iter()
                .filter_map(|&rank| atom_of_rank(rank))
                .map(|atom| symmetry[atom])
                .collect();
            signature.sort_unstable();
            signatures.entry(signature).or_default().push(*index);
        }
        let mut equivalents: Vec<Vec<u32>> = signatures
            .into_values()
            .filter(|members| members.len() > 1)
            .map(|mut members| {
                members.sort_unstable();
                members.into_iter().map(|i| i as u32 + 1).collect()
            })
            .collect();
        equivalents.sort();
        if !equivalents.is_empty() {
            out.push_str("/gE:");
            let text: Vec<String> = equivalents
                .iter()
                .map(|members| {
                    format!(
                        "({})",
                        members
                            .iter()
                            .map(|m| m.to_string())
                            .collect::<Vec<_>>()
                            .join(",")
                    )
                })
                .collect();
            out.push_str(&text.join(""));
        }
    }

    // `/it:` — the inverted-stereo block from the informed search's
    // verdict (empty when the absolute pass won or the rows tied).
    out.push_str(&inverted_block);

    // `/I:/E:m` — the isotopic block: an isotope present that splits NO
    // equivalence class, and constitutional equivalence spoken — the
    // isotopic numbering adds nothing (the empty /I:) and the isotopic
    // equivalence equals the plain classes (the `m` marker, "same as
    // the main layer"). The reference gates the block on the isotopic
    // pass's OWN equivalence array (ichiprt1.c bIsotopicAtomEqu ←
    // nConstitEquIsotopicNumbers); the discriminator lives in
    // `isotopic_aux_echo`.
    let marks_by_canonical: Vec<Option<(i32, u32, u32)>> = {
        let mut by_canonical = vec![None; working.atoms.len()];
        for (atom, mark) in crate::layers::isotope::isotopic_marks(working)
            .into_iter()
            .enumerate()
        {
            by_canonical[ranks_aux[atom] as usize - 1] = mark;
        }
        by_canonical
    };
    let fixed_isotopes =
        crate::layers::isotope::isotopic_aux_echo(&marks_by_canonical, &equivalents_main);
    if fixed_isotopes && out.contains("/E:") {
        out.push_str("/I:/E:m");
    }

    // The `/F:` block — the fixed-H representation's numbering,
    // equivalence and inverted-stereo marker, each an `m` repetition
    // mark when it repeats the main block (ichiprt1.c's aux second
    // pass; prints only when the identifier's /f carried non-isotopic
    // content — the corpus's FI-only /f (d2o) has no /F: block).
    if let (Some(fixed), true) = (fixed, fixed_block) {
        let mut block = String::from("/F:");
        let fixed_numbering: Vec<String> =
            canonical_numbering(working, &fixed.ranks, &original_index);
        if fixed_numbering == main_numbering {
            block.push('m');
        } else {
            block.push_str(&fixed_numbering.join(","));
        }
        // /E: — the fixed representation's equivalence classes from
        // its own symmetry: `m` when they repeat the main list, the
        // list when they differ, nothing when all classes are
        // singletons (aspirin's split carboxyl oxygens).
        let equivalents = equivalence_classes(&fixed.symmetry, &fixed.ranks);
        if !equivalents.is_empty() {
            let text = render_equivalents(&equivalents);
            if text == render_equivalents(&equivalents_main) {
                block.push_str("/E:m");
            } else {
                block.push_str("/E:");
                block.push_str(&text);
            }
        }
        if fixed.inverted {
            block.push_str("/it:m");
        }
        out.push_str(&block);
    }

    // `/CRV:` — normalized charges and unusual valences, ascending
    // canonical number: `<canon>[±charge][.valence]`. The charges are
    // the reference's norm_at charges: our salt normalization zeroes a
    // bonded fixed-cation/anion pair the reference's norm_at KEEPS
    // (its BNS rides the valence internally), so those two atoms read
    // their submitted charges. The unusual valence reads the
    // BNS-resolved integer bond valence (norm_at's
    // `chem_bonds_valence` = valence + resolved flow — the aromatic
    // bonds resolve one π per matched bond over the atoms whose
    // registered valence still lacks a unit), not the 1.5 aromatic
    // sums (witnessed: naphthalene's bridgeheads read cbv 4 —
    // unflagged — against round(4.5) = 5).
    let resolved = crate::canonical::bns::resolved_chem_valence(working, &counts);
    let degrees = working.degrees();
    let kept = kept_ion_pair_charges(original);
    let original_sums = original.bond_order_sums();
    let mut flagged: Vec<(u32, i32, i32)> = working
        .atoms
        .iter()
        .enumerate()
        .map(|(atom, a)| {
            let el = crate::canonical::protons::el_number(&a.element).unwrap_or(0);
            // A kept ion-pair atom reads its SUBMITTED charge and the
            // SUBMITTED bond valence — the reference's norm_at keeps
            // both (its BNS rides the valence without rewriting).
            let kept = kept
                .as_ref()
                .and_then(|map| map.get(&original_index[atom]).copied())
                .unwrap_or(0);
            let (charge, bond_valence) = if a.charge == 0 && kept != 0 {
                (kept, original_sums[original_index[atom]].round() as i32)
            } else {
                (a.charge, resolved[atom])
            };
            let unusual = crate::canonical::protons::unusual_el_valence(
                el,
                charge,
                bond_valence,
                counts[atom],
                degrees[atom],
            );
            // A BARE atom (no bonds, no H) never records its charge —
            // "charge of a single atom component is in the INChI"
            // (ichimak2.c:1309-1311 gates the whole OrigInfo entry on
            // valence || num_H): the disconnected Pt⁴⁺ and Na⁺ speak
            // through the identifier's /q, not /CRV:.
            if degrees[atom] == 0 && counts[atom] == 0 {
                return (ranks_aux[atom], 0, 0);
            }
            (ranks_aux[atom], charge, unusual)
        })
        .filter(|&(_, charge, unusual)| charge != 0 || unusual != 0)
        .collect();
    flagged.sort_unstable();
    if !flagged.is_empty() {
        out.push_str("/CRV:");
        let text: Vec<String> = flagged
            .iter()
            .map(|(rank, charge, unusual)| {
                let mut entry = rank.to_string();
                if *charge < 0 {
                    entry.push('-');
                } else if *charge > 0 {
                    entry.push('+');
                }
                if *charge != 0 {
                    entry.push_str(&charge.abs().to_string());
                }
                if *unusual != 0 {
                    entry.push('.');
                    entry.push_str(&unusual.to_string());
                }
                entry
            })
            .collect();
        out.push_str(&text.join(","));
    }

    out.push_str(&reversibility_block(original, options));
    Ok(out)
}

/// Exchangeable isotopic hydrogen on a heteroatom: the structure
/// carries isotopes AND a non-carbon atom holds hydrogen — the
/// reference's isotopic-endpoint branch (its salt-candidate scan
/// counts the heteroatom and sets `nNumIsotopicEndpoints` above one;
/// isotopes riding carbon — toluene-d3's methyl — never qualify).
fn exchangeable_isotopic_h(structure: &Structure, counts: &[u32]) -> bool {
    let isotopic =
        !structure.isotopic_h.is_empty() || structure.atoms.iter().any(|atom| atom.isotope != 0);
    isotopic
        && structure
            .atoms
            .iter()
            .enumerate()
            .any(|(index, atom)| atom.element != "C" && atom.element != "H" && counts[index] > 0)
}

/// The charges the salt normalization zeroes but the reference's
/// norm_at KEEPS: a directly-bonded fixed-cation/anion pair (the
/// terminal ion pair). CRV reads these submitted charges for the two
/// consumed atoms — and nothing else: everywhere else the normalized
/// structure's charges stand (the hard (DE)PROTONATION sites among
/// them, whose CRV values are the MOVED ones).
fn kept_ion_pair_charges(original: &Structure) -> Option<std::collections::HashMap<usize, i32>> {
    let sums = original.bond_order_sums();
    let degrees = original.degrees();
    let mut neighbors: Vec<Vec<usize>> = vec![Vec::new(); original.atoms.len()];
    for &(from, to, _) in &original.bonds {
        neighbors[from].push(to);
        neighbors[to].push(from);
    }
    let mut consumed = vec![false; original.atoms.len()];
    let mut map = std::collections::HashMap::new();
    let anions: Vec<usize> = original
        .atoms
        .iter()
        .enumerate()
        .filter(|(_, atom)| {
            atom.charge < 0 && matches!(atom.element.as_str(), "O" | "S" | "Se" | "Te" | "N")
        })
        .map(|(index, _)| index)
        .collect();
    for anion in anions {
        if consumed[anion] {
            continue;
        }
        let found = neighbors[anion].iter().copied().find(|&site| {
            original.atoms[site].charge > 0
                && !consumed[site]
                && degrees[site] == 4
                && !standardization::cation_is_proton_related(
                    &original.atoms[site],
                    degrees[site],
                    sums[site],
                )
        });
        if let Some(site) = found {
            map.insert(anion, original.atoms[anion].charge);
            map.insert(site, original.atoms[site].charge);
            consumed[anion] = true;
            consumed[site] = true;
        }
    }
    (!map.is_empty()).then_some(map)
}

/// The `/rA` `/rB` `/rC` echo of the submitted structure, in the
/// input's own atom order, explicit hydrogens included.
pub(crate) fn reversibility_block(original: &Structure, options: &Options) -> String {
    let n = original.atoms.len();
    // The atom-block prefix letter records the counts-line chiral
    // flag (the reference's WriteOrigAtoms: `c` chiral, `n`
    // non-chiral — every molfile carries one of the two bits).
    let chiral_letter = if original.chiral_flag { 'c' } else { 'n' };
    let mut out = format!("/rA:{n}{chiral_letter}");
    // The unusual-valence digit and the charge suffixes read the
    // SUBMITTED structure (ichiprt1.c WriteOrigAtoms): the digit is
    // the valence the read-time derivation cannot reconstruct
    // unambiguously (the two-bond Na of the diethylamide recording
    // echoes `Na2`), printed before the charge. The digit's `num_H`
    // is the count the READ left on the atom: the standard read
    // derived it from the same chemical bond valence (mol2atom.c
    // calculate_valences), so the substitution below is exact —
    // while DoNotAddH threads its flag into the very same get_num_H,
    // which then keeps the submitted `inp_num_H` (util.c: the
    // H-count column the reader never reads) — zero here — and the
    // digit fires on the raw bond valence (the sodium-citrate
    // deprotonated hydroxyl: the C–O⁻ oxygen and the H-short carbons
    // echo `C2C3CO1`).
    let echo_context = crate::canonical::metals::MetalContext::new(original);
    for (index, atom) in original.atoms.iter().enumerate() {
        let el = crate::canonical::protons::el_number(&atom.element).unwrap_or(0);
        // The read-time bond valences: the aromatic-blended chemical
        // valence (pyrrole decrement applied) and the writer's own
        // bond sum — they differ exactly when the decrement fired,
        // which is the reference's needs-hydrogen branch trigger.
        let (cbv, actual) = echo_context.read_cbv(original, index);
        // The standard read threads the molfile valence code (the
        // same seat get_num_H's caller passes atom_input_valence),
        // deriving from the decremented valence the way the
        // reference's calculate_valences orders its steps;
        // DoNotAddH keeps the submitted count — its flag rides the
        // same get_num_H in the reference and keeps inp_num_H, which
        // is what the read left here.
        let num_h = if options.do_not_add_h {
            atom.h_count
        } else {
            crate::canonical::metals::get_num_h(el, atom.charge, cbv, atom.valence_code)
        };
        let valence = crate::canonical::metals::needed_unusual_valence(
            el,
            atom.charge,
            cbv,
            actual,
            num_h,
            echo_context.degrees[index],
        );
        out.push_str(&atom.element);
        // The −1 sentinel (chemical valence zero: no valence fits an
        // isolated atom) prints as `0` (ichiprt1.c: `val > 0 ? val :
        // 0`); zero itself prints nothing.
        if valence != 0 {
            out.push_str(&valence.max(0).to_string());
        }
        match atom.charge {
            0 => {}
            negative if negative < 0 => {
                out.push('-');
                if negative < -1 {
                    out.push_str(&negative.abs().to_string());
                }
            }
            positive => {
                out.push('+');
                if positive > 1 {
                    out.push_str(&positive.to_string());
                }
            }
        }
        // The isotope dot separates the `i` marker from a BARE element
        // symbol only (ichiprt1.c: `len == len0 ? "." : ""`) — a
        // valence digit or charge sign ahead of it swallows the dot
        // (the DoNotAddH lone isotopes: `I0i125`, `O0i18` — not
        // `I0.i125`).
        let dotted = valence == 0 && atom.charge == 0;
        if atom.isotope != 0 {
            if dotted {
                out.push('.');
            }
            out.push('i');
            out.push_str(&atom.isotope.to_string());
        }
    }

    // `/rB` — one `;`-terminated entry per atom 2..n: the bonds to
    // lower-numbered neighbors, ascending, each a type char and the
    // neighbor's 1-based number.
    out.push_str("/rB:");
    for j in 1..n {
        let mut entries: Vec<(usize, char)> = Vec::new();
        for (index, &(from, to, kind)) in original.bonds.iter().enumerate() {
            let (_end, other) = if from == j {
                (j, to)
            } else if to == j {
                (j, from)
            } else {
                continue;
            };
            if other >= j {
                continue;
            }
            // The moved marker never reaches the echo: the reference's
            // `/rB` reader speaks the raw per-endpoint value, which the
            // moved bond's drawn-first atom encodes (the p/P case).
            let stereo = original
                .stereo_bonds
                .get(&index)
                .map(|&code| crate::graph::visible_stereo(code))
                .unwrap_or(0);
            // The wedge perspective reads the bond line's FIRST atom
            // (the reference stores +stereo there, -stereo at the
            // other end): `p`/`n` when this end is first, `P`/`N`
            // when the wedge points from the other end.
            let this_end_first = from == j;
            entries.push((other, bond_char(kind, stereo, this_end_first)));
        }
        entries.sort_unstable();
        for (neighbor, character) in entries {
            out.push(character);
            out.push_str(&(neighbor + 1).to_string());
        }
        out.push(';');
    }

    // `/rC` — one `;`-terminated coordinate per atom, trailing zeros
    // trimmed, an all-zero coordinate an empty entry.
    out.push_str("/rC:");
    for (x, y) in &original.positions {
        if *x == 0.0 && *y == 0.0 {
            out.push(';');
        } else {
            out.push_str(&format!("{},{},0;", clean_coord(*x), clean_coord(*y)));
        }
    }
    out
}

/// The bond-type character (the reference's WriteOrigBonds switch,
/// `at[j].bond_stereo` read at the current endpoint with its sign):
/// an up wedge is `p` at the bond-line-first atom, `P` at the other
/// (the wedge points from the neighbor); a dash is `n`/`N` the same
/// way; either is `v`; plain bonds `s`/`d`/`t`/`a`.
fn bond_char(kind: u32, stereo: u8, this_end_first: bool) -> char {
    match kind {
        2 => 'd',
        3 => 't',
        4 => 'a',
        _ => match stereo {
            1 => {
                if this_end_first {
                    'p'
                } else {
                    'P'
                }
            }
            6 => {
                if this_end_first {
                    'n'
                } else {
                    'N'
                }
            }
            4 => 'v',
            _ => 's',
        },
    }
}

/// The reference's `CleanOrigCoord`: fixed four-decimal coordinates
/// with trailing zeros (and the trailing point) trimmed; a leading
/// zero before the point goes too, the point staying — the oracle
/// writes `.5` and `-.7`.
fn clean_coord(value: f64) -> String {
    let mut text = format!("{value:.4}");
    while text.ends_with('0') {
        text.pop();
    }
    if text.ends_with('.') {
        text.pop();
    }
    if let Some(rest) = text.strip_prefix("-0.") {
        return format!("-.{rest}");
    }
    if let Some(rest) = text.strip_prefix("0.") {
        return format!(".{rest}");
    }
    text
}

/// The per-component fields of the aux /F: second pass — the slice
/// the multi-component assembly `;`-joins (ichiprt3.c str_AuxNumb /
/// str_AuxEqu with bSecondNonTautPass). `main_numbering` is the
/// component's rendered main `/N:` value and `main_equivalents` its
/// rendered main `/E:` value (empty when the main block printed no
/// classes); both carry the exact text these recipes rendered, so the
/// repetition marks compare strings.
pub(crate) struct FixedHPassFields {
    /// The numbering field: `m` when the fixed numbering repeats the
    /// main one, else the comma-joined fixed numbering.
    pub numbering: String,
    /// The second-pass equivalence field: `m` when the fixed classes
    /// repeat the main ones, the class text when they differ, empty
    /// when the fixed classes are all singletons.
    pub equ: String,
    /// The fixed pass adopted the inverted stereo verdict (`it:m`).
    pub inverted: bool,
}

pub(crate) fn fixed_pass_fields(
    working: &Structure,
    fixed: &FixedH,
    main_numbering: &str,
    main_equivalents: &str,
) -> FixedHPassFields {
    let original_index: Vec<usize> = if working.fold_source.is_empty() {
        (0..working.atoms.len()).collect()
    } else {
        working.fold_source.clone()
    };
    let fixed_numbering = canonical_numbering(working, &fixed.ranks, &original_index);
    let numbering = if fixed_numbering
        .iter()
        .map(String::as_str)
        .eq(main_numbering.split(','))
    {
        "m".to_string()
    } else {
        fixed_numbering.join(",")
    };
    let equivalents = equivalence_classes(&fixed.symmetry, &fixed.ranks);
    let text = render_equivalents(&equivalents);
    let equ = if text.is_empty() {
        String::new()
    } else if text == main_equivalents {
        "m".to_string()
    } else {
        text
    };
    FixedHPassFields {
        numbering,
        equ,
        inverted: fixed.inverted,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::graph::AtomRecord;

    fn atom(element: &str) -> AtomRecord {
        AtomRecord {
            element: element.to_string(),
            h_count: 0,
            charge: 0,
            h_pinned: false,
            valence_code: 0,
            isotope: 0,
        }
    }

    const WATER_MOL: &str = "water\n  AsciiChem\n\n  1  0  0  0  0  0  0  0  0  0999 V2000\n   12.0000   12.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0  0\nM  END\n";

    #[test]
    fn water_reads_aux_info_with_empty_equivalence() {
        let original = crate::molfile::parse(WATER_MOL).expect("parses");
        let mut working = original.clone();
        working.fold_explicit_hydrogens();
        let aux = aux_info(&original, &working, 0, &Options::default(), None, false).expect("aux");
        assert_eq!(aux, "AuxInfo=1/0/N:1/rA:1nO/rB:/rC:12,12,0;");
    }

    #[test]
    fn do_not_addh_echo_carries_the_unusual_valence_zero() {
        // The reference's WriteOrigAtoms over a bDoNotAddH read: the
        // bare water oxygen's chemical valence (0) matches no
        // registered valence, `needed_unusual_el_valence` returns −1
        // and the writer prints `0`; the plain echo prints nothing
        // (the derived H2 makes the valence exact).
        let original = crate::molfile::parse(WATER_MOL).expect("parses");
        let dna = Options::default().with_do_not_add_h();
        assert_eq!(
            reversibility_block(&original, &dna),
            "/rA:1nO0/rB:/rC:12,12,0;"
        );
        assert_eq!(
            reversibility_block(&original, &Options::default()),
            "/rA:1nO/rB:/rC:12,12,0;"
        );
    }

    #[test]
    fn the_isotope_dot_marks_an_empty_prefix_not_a_short_element() {
        // The reference's `len == len0` test: the dot rides the
        // isotope only when no valence digit or charge preceded — the
        // plain bare isotope reads `C.i13`, the DoNotAddH one `C0i13`
        // (the `0` consuming the dot), a charged isotope `O-i18`.
        let mut carbon = crate::molfile::parse(WATER_MOL).expect("parses");
        carbon.atoms[0].element = "C".to_string();
        carbon.atoms[0].isotope = 13;
        assert_eq!(
            reversibility_block(&carbon, &Options::default()),
            "/rA:1nC.i13/rB:/rC:12,12,0;"
        );
        assert_eq!(
            reversibility_block(&carbon, &Options::default().with_do_not_add_h()),
            "/rA:1nC0i13/rB:/rC:12,12,0;"
        );
        carbon.atoms[0].element = "O".to_string();
        carbon.atoms[0].isotope = 18;
        carbon.atoms[0].charge = -1;
        assert_eq!(
            reversibility_block(&carbon, &Options::default()),
            "/rA:1nO-i18/rB:/rC:12,12,0;"
        );
    }

    #[test]
    fn coord_trimming_matches_the_reference() {
        assert_eq!(clean_coord(12.0), "12");
        assert_eq!(clean_coord(1.4), "1.4");
        assert_eq!(clean_coord(0.5), ".5");
        assert_eq!(clean_coord(-0.7), "-.7");
        assert_eq!(clean_coord(0.0), "0");
    }

    #[test]
    fn bond_chars_render_the_wedge_perspective() {
        assert_eq!(bond_char(1, 0, true), 's');
        assert_eq!(bond_char(2, 0, true), 'd');
        assert_eq!(bond_char(4, 0, true), 'a');
        // Up: p at the bond-line-first atom, P from the other end.
        assert_eq!(bond_char(1, 1, true), 'p');
        assert_eq!(bond_char(1, 1, false), 'P');
        // Dash: n at the first atom, N from the other end.
        assert_eq!(bond_char(1, 6, true), 'n');
        assert_eq!(bond_char(1, 6, false), 'N');
    }

    #[test]
    fn acetate_reads_its_mobile_group_and_charge() {
        // The recorded oracle line for the acetate battery fixture:
        // the mobile group turns the normalization digit to 1, the
        // anionic oxygen shows in /CRV: by its canonical number.
        let o_anion = AtomRecord {
            element: "O".to_string(),
            h_count: 0,
            charge: -1,
            h_pinned: false,
            valence_code: 0,
            isotope: 0,
        };
        let mut working = Structure {
            atoms: vec![atom("C"), atom("C"), atom("O"), o_anion],
            bonds: vec![(0, 1, 1), (1, 2, 2), (1, 3, 1)],
            ..Default::default()
        };
        working.fold_explicit_hydrogens();
        let original = working.clone();
        let aux = aux_info(&original, &working, 0, &Options::default(), None, false).expect("aux");
        assert!(aux.starts_with("AuxInfo=1/1/N:"), "{aux}");
        assert!(aux.contains("/CRV:"), "{aux}");
        assert!(aux.contains("(3,4)"), "{aux}");
    }

    #[test]
    fn the_fixed_pass_fields_repeat_the_main_numbering_as_m() {
        // The multi-component /F: recipe (ichiprt3.c str_AuxNumb /
        // str_AuxEqu over bSecondNonTautPass): the fixed numbering
        // equal to the main one renders `m` — the recorded sodium
        // acetate (`/F:2m/E:m`) and copper sulfate pentahydrate
        // (`/F:m;5,2,4,6,3`) fields.
        let mut working = Structure {
            atoms: vec![atom("C"), atom("C"), atom("O"), atom("O")],
            bonds: vec![(0, 1, 1), (1, 2, 1), (1, 3, 2)],
            ..Default::default()
        };
        working.fold_explicit_hydrogens();
        // Fixed ranks in submission order, all classes distinct: the
        // numbering repeats the main one (`m`), the equivalence has no
        // non-singleton class (empty field).
        let fixed = crate::canonical::fixedh::FixedH {
            ranks: vec![1, 2, 3, 4],
            symmetry: vec![1, 2, 3, 4],
            deltas: vec![0, 0, 0, 0],
            formula: "C2H4O2".to_string(),
            total_charge: 0,
            inverted: false,
            stereo_sign: 0,
        };
        let fields = fixed_pass_fields(&working, &fixed, "1,2,3,4", "");
        assert_eq!(fields.numbering, "m");
        assert_eq!(fields.equ, "");
        assert!(!fields.inverted);
        // A differing fixed numbering prints the list; a differing
        // non-singleton class prints its text (the sulfate recording's
        // `5,2,4,6,3` with `/E:(2,3,4)`).
        let fixed = crate::canonical::fixedh::FixedH {
            ranks: vec![3, 1, 2, 4],
            symmetry: vec![1, 2, 2, 2],
            deltas: vec![0, 0, 0, 0],
            formula: "H2O4S".to_string(),
            total_charge: 0,
            inverted: false,
            stereo_sign: 0,
        };
        let fields = fixed_pass_fields(&working, &fixed, "1,2,3,4", "");
        assert_eq!(fields.numbering, "2,3,1,4");
        assert_eq!(fields.equ, "(1,2,4)");
        // A fixed equivalence repeating the main one renders the `m`
        // mark (the sodium acetate recording's `/E:m`).
        let fixed = crate::canonical::fixedh::FixedH {
            ranks: vec![1, 2, 3, 4],
            symmetry: vec![1, 2, 3, 3],
            deltas: vec![0, 0, 0, 0],
            formula: "C2H4O2".to_string(),
            total_charge: 0,
            inverted: false,
            stereo_sign: 0,
        };
        let fields = fixed_pass_fields(&working, &fixed, "1,2,3,4", "(3,4)");
        assert_eq!(fields.numbering, "m");
        assert_eq!(fields.equ, "m");
    }
}
