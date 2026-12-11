//! The molecular graph the layers derive from: atoms (element,
//! explicit H count, charge) plus bond orders, with the graph-level
//! queries layers need. Implicit-hydrogen and valence conventions
//! live here because they are graph semantics, not layer semantics.

use crate::error::{err, Result};

#[derive(Debug, Clone, PartialEq)]
pub struct AtomRecord {
    pub element: String,
    /// Explicit H count: MDL code n means n−1 hydrogens (0 = infer
    /// from the valence gap).
    pub h_count: u32,
    pub charge: i32,
    /// The molfile valence code (V2000 atom-column `vvv` or the V3000
    /// `VAL=` attribute; the reference's `ctab.atoms[].valence`): 1-14
    /// pin the chemical valence, 15 (V3000 may spell -1) marks zero
    /// valence, 0 = unset (derive from the valence gap as before).
    /// Unlike [`Self::h_count`] — source-proven never read by the
    /// release engine — this column IS consumed by the oracle's
    /// identity pipeline (get_num_H, util.c:894-899) and shifts
    /// identifiers on every corpus-recorded probe carrying a code.
    /// Signed i16: the V3000 reader casts the raw integer through the
    /// C `char`, so out-of-15 spellings stay truthy negatives whose
    /// H gap clamps to zero exactly as the reference's.
    pub valence_code: i16,
    /// The hydrogen count is final as read: the internal-salt
    /// annihilation pins the neutralized anion at its anionic reading
    /// (zero implicit H) — the reference never re-derives H after
    /// moving a charge.
    pub h_pinned: bool,
    /// Recorded mass number (M ISO); zero when the element's standard
    /// isotope. Hydrogen isotopes 2/3 are D/T, never heavy deltas.
    pub isotope: u16,
}

/// A hydrogen atom the reader folded onto its carrier, kept for the
/// isotopic stereo read: the reference reads its removed hydrogens'
/// drawn positions as ligands of the carrier (ichister.c
/// `set_stereo_atom_parity`, the `at_removed_H` loop) — a deuterium
/// drawn off its carbon is what tells a CHD centre's hand.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct FoldedHydrogen {
    /// The carrier, in the folded numbering.
    pub carrier: usize,
    /// The drawn offset from the carrier; `None` when the input
    /// carried no coordinates.
    pub offset: Option<(f64, f64)>,
    /// How the bond reads at the carrier: 0 in plane, 1 up, 2 down,
    /// 3 the wiggly (either) code. A wedge whose narrow end sits at
    /// the hydrogen reads as in plane (the pointed-edge contract).
    pub lift: u8,
    /// The hydrogen's isotope (0 plain, 2 deuterium, 3 tritium).
    pub isotope: u16,
}

#[derive(Debug, Clone, PartialEq, Default)]
pub struct Structure {
    pub atoms: Vec<AtomRecord>,
    /// V2000 bond types: 1 single, 2 double, 3 triple, 4 aromatic
    /// (aromatic counts as 1.5 in valence sums).
    pub bonds: Vec<(usize, usize, u32)>,
    /// The polymer repeat-unit data the reader collected (V2000
    /// `M  STY`/`SST`/`SCN`/`SAL`/`SBL`/`SMT`/`SDI` property lines;
    /// V3000 SGROUP blocks are discarded by the reference reader and
    /// never get here). `None` for every non-polymer input — the
    /// field costs nothing then.
    pub polymer: Option<Polymer>,
    /// The experimental tautomerism extensions the engine runs under
    /// (the reference's TG_FLAG_KETO_ENOL_TAUT / TG_FLAG_1_5_TAUT /
    /// TG_FLAG_PT_* taut flags, stamped from the generation options).
    /// All off is the standard pipeline — the perception reads this
    /// only where a flag's pass exists.
    pub taut_ext: TautExt,
    /// Bond-block stereo codes by bond index (1 = wedge, 6 = dash),
    /// sparse — the tetrahedral layer's input. A code may carry the
    /// [`STEREO_MOVED_INERT`] bit: the polymer frame shift moved the
    /// code onto a rewritten bond and the moved state is
    /// parity-inert (see the constant).
    pub stereo_bonds: std::collections::BTreeMap<usize, u8>,
    /// Atom-block (x, y) coordinates — the 2D layout the wedge parity
    /// is read against; empty when the reader carries none.
    pub positions: Vec<(f64, f64)>,
    /// Isotopic hydrogens folded onto their carriers at parse:
    /// carrier index → (D count, T count). The /h layer is
    /// isotope-blind (the D/T add to the carrier's plain count); the
    /// /i layer reads this map.
    pub isotopic_h: std::collections::BTreeMap<usize, (u32, u32)>,
    /// The folded hydrogens with their drawn offsets, for the
    /// isotopic stereo read (empty for every input but a drawing
    /// with explicit hydrogen atoms).
    pub folded_h: Vec<FoldedHydrogen>,
    /// A HARD (DE)PROTONATION phase moved a proton on this structure
    /// (the 5.1b charge-point ride-out or the 5.2b acidic hard
    /// removal) — the reference's FLAG_FORCE_SALT_TAUT: the salt
    /// t-group gates relax to donor-only and the salt merge admits
    /// t-group-carrying candidates without a negative donor.
    pub protons_hard_moved: bool,
    /// Free protons the reader lifted out of the structure: isolated
    /// positively charged hydrogen atoms (the reference's ATT_PROTON)
    /// never reach the formula — each leaves the atom list and rides
    /// the /p balance instead (a lone H+ prints bare `/p+1`).
    pub free_protons: u32,
    /// Per-bond mobility marks the proton ride left (parallel to
    /// `bonds`, zero = plain): the reference's BNS ride persists the
    /// moved bonds as bond TYPES, not concrete orders — ALT12NS (9,
    /// "1 or 2": either salt role) on single/double-sourced moves,
    /// ALTERN|TRIPLE (7, "2 or 3": neither role) on triple-sourced
    /// ones — while the valence arithmetic reads the moved orders.
    pub ride_marks: Vec<u8>,
    /// The molfile counts-line chiral flag: the structure was marked
    /// chiral at submission (the reference's FLAG_INP_AT_CHIRAL).
    /// The SUCF option reads it and the aux `/rA` letter speaks it.
    pub chiral_flag: bool,
    /// The fold's provenance: for each atom of the folded structure,
    /// its index in the submitted one. Empty when no fold ran (then
    /// the structures align index-for-index) — the aux numbering's
    /// exact original-atom map, hydrogen-bearing originals included.
    pub fold_source: Vec<usize>,
    /// SMILES stereo markers pending geometry synthesis — the SMILES
    /// reader's parse state (the molfile reader never sets these):
    /// atom index → 1 (`@`/`@TH1`) | 2 (`@@`/`@TH2`), bond index →
    /// 1 (`/`) | 2 (`\`). The reader's synthesis consumes both into
    /// `stereo_bonds` + `positions` and clears them, so the wedge
    /// perception reads the SMILES parity like any drawn molfile.
    pub smiles_parities: std::collections::BTreeMap<usize, u8>,
    pub bond_directions: std::collections::BTreeMap<usize, u8>,
}

/// The experimental tautomerism extension flags (ichiparm.c
/// 1988–2005): each enables one extra perception pass in the mobile-H
/// machinery. All off is the reference's default — the standard
/// pipeline.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct TautExt {
    /// `KET` — keto-enol (C/O endpoints, the 1,3 keto-enol pass).
    pub keto_enol: bool,
    /// `15T` — 1,5 shifts across alternating paths (one endpoint
    /// off-ring).
    pub t15: bool,
    /// `PT_22_00` — the imine/enamine endpoint pass.
    pub pt_22_00: bool,
    /// `PT_16_00` — the N-oxide/oxime endpoint pass.
    pub pt_16_00: bool,
    /// `PT_06_00` — the general hetero-ene endpoint pass.
    pub pt_06_00: bool,
    /// `PT_39_00` — the nitronic-acid endpoint pass.
    pub pt_39_00: bool,
    /// `PT_13_00` — the thio-cumulene/alkyne endpoint pass.
    pub pt_13_00: bool,
    /// `PT_18_00` — the cyanic-acid endpoint pass.
    pub pt_18_00: bool,
}

impl TautExt {
    /// Whether any experimental pass is on — the perception's
    /// default-shaped behaviors (endpoint seeding by the base
    /// predicate) stay exact only while this reads false.
    #[must_use]
    pub fn any(&self) -> bool {
        self.keto_enol
            || self.t15
            || self.pt_22_00
            || self.pt_16_00
            || self.pt_06_00
            || self.pt_39_00
            || self.pt_13_00
            || self.pt_18_00
    }
}

/// One polymer repeat unit (the reference's OAD_PolymerUnit as read
/// from the V2000 Sgroup property lines, mol_fmt1.c 1451–1900).
/// Atom and bond references are 0-based structure indices.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct PolymerUnit {
    /// The Sgroup number as written (`M  STY` first field).
    pub id: usize,
    /// `M  STY` type: SRU=1, MON=2, COP=3, MOD=4, CRO=5, MER=6;
    /// anything else reads 0 (the reference's MOL_FMT_M_STY_NON).
    pub unit_type: u8,
    /// `M  SST` subtype: unset=0, ALT=1, RAN=2, BLK=3.
    pub subtype: u8,
    /// `M  SCN` connection pattern: unset=0, HT=1, HH=2, EU=3.
    pub conn: u8,
    /// `M  SMT` subscript; empty when the line is absent (the aux
    /// /Z: echo renders "n" for the empty label).
    pub smt: String,
    /// `M  SAL` atoms of the unit, 0-based, in the written order.
    pub alist: Vec<usize>,
    /// `M  SBL` crossing bonds, 0-based bond indices, in the written
    /// order (pairs: bond 2k and 2k+1 are the unit's two caps).
    pub blist: Vec<usize>,
    /// `M  SDI` bracket coordinates — first line into `xbr1`, second
    /// into `xbr2`; the aux /Z: echo prints them when present.
    pub xbr1: Option<[f64; 4]>,
    pub xbr2: Option<[f64; 4]>,
}

/// The polymer data of a structure: the units as read, in Sgroup
/// declaration order (the reference's OAD_Polymer).
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Polymer {
    pub units: Vec<PolymerUnit>,
}

impl Structure {
    /// Whether the atom carries a DIRECT bond to a pseudoatom
    /// (`Zz`/`Zy`). The reference's SAtZZ gate predicate
    /// (ichister.c:1380-1393): without `-SAtZZ`, "No stereo allowed
    /// at centers connected to pseudoelement atoms" — the frame shift
    /// re-flanks the polymer caps and a stereocenter the senior bond
    /// landed on reads this after the edit, which is why a CRU's
    /// defined center drops its `/t` under the default options.
    #[must_use]
    pub fn pseudo_adjacent(&self, atom: usize) -> bool {
        self.bonds.iter().any(|&(from, to, _)| {
            let other = if from == atom {
                to
            } else if to == atom {
                from
            } else {
                return false;
            };
            matches!(self.atoms[other].element.as_str(), "Zz" | "Zy")
        })
    }

    /// Lift the free protons out of the structure: every isolated
    /// positively charged hydrogen atom (no bonds — the reference's
    /// ATT_PROTON) leaves the atom list, the remaining atoms renumber,
    /// and the count lands on `free_protons` for the /p balance. A
    /// bonded H (even charged) stays — only the disconnected proton is
    /// free.
    pub fn lift_free_protons(&mut self) -> u32 {
        let bonded: std::collections::BTreeSet<usize> = self
            .bonds
            .iter()
            .flat_map(|&(from, to, _)| [from, to])
            .collect();
        let removed: std::collections::BTreeSet<usize> = self
            .atoms
            .iter()
            .enumerate()
            .filter(|(index, atom)| {
                atom.element == "H" && atom.charge == 1 && !bonded.contains(index)
            })
            .map(|(index, _)| index)
            .collect();
        if removed.is_empty() {
            return 0;
        }
        let mut remap = vec![usize::MAX; self.atoms.len()];
        let mut kept_atoms = Vec::with_capacity(self.atoms.len() - removed.len());
        let mut kept_positions = Vec::new();
        for (index, atom) in std::mem::take(&mut self.atoms).into_iter().enumerate() {
            if removed.contains(&index) {
                continue;
            }
            remap[index] = kept_atoms.len();
            kept_atoms.push(atom);
        }
        for (index, position) in std::mem::take(&mut self.positions).into_iter().enumerate() {
            if !removed.contains(&index) {
                kept_positions.push(position);
            }
        }
        self.atoms = kept_atoms;
        self.positions = kept_positions;
        self.bonds = std::mem::take(&mut self.bonds)
            .into_iter()
            .map(|(from, to, kind)| (remap[from], remap[to], kind))
            .collect();
        self.stereo_bonds = std::mem::take(&mut self.stereo_bonds);
        self.isotopic_h = self
            .isotopic_h
            .iter()
            .map(|(index, counts)| {
                let remapped = remap.get(*index).copied().unwrap_or(usize::MAX);
                (remapped, *counts)
            })
            .filter(|(index, _)| *index != usize::MAX)
            .collect();
        self.free_protons = removed.len() as u32;
        self.free_protons
    }

    /// The disconnected fragments as independent structures, in
    /// first-appearance order. Each fragment's `fold_source` carries
    /// the fragment-internal index -> WHOLE-structure index map, so a
    /// fragment's aux numbering speaks the submitted numbering
    /// directly. A single-component structure splits into one
    /// fragment identical to itself.
    pub fn split_components(&self) -> Vec<Structure> {
        let n = self.atoms.len();
        let mut component = vec![usize::MAX; n];
        let mut count = 0;
        for start in 0..n {
            if component[start] != usize::MAX {
                continue;
            }
            let mut queue = vec![start];
            component[start] = count;
            while let Some(atom) = queue.pop() {
                for &(from, to, _) in &self.bonds {
                    let other = if from == atom {
                        Some(to)
                    } else if to == atom {
                        Some(from)
                    } else {
                        None
                    };
                    if let Some(other) = other {
                        if component[other] == usize::MAX {
                            component[other] = count;
                            queue.push(other);
                        }
                    }
                }
            }
            count += 1;
        }
        if count <= 1 && self.fold_source.is_empty() {
            return vec![self.clone()];
        }
        let source = |index: usize| -> usize {
            if self.fold_source.is_empty() {
                index
            } else {
                self.fold_source[index]
            }
        };
        let mut fragments = Vec::with_capacity(count);
        for id in 0..count {
            let members: Vec<usize> = (0..n).filter(|&a| component[a] == id).collect();
            let remap: std::collections::HashMap<usize, usize> = members
                .iter()
                .enumerate()
                .map(|(internal, &whole)| (whole, internal))
                .collect();
            let bond_order: Vec<usize> = self
                .bonds
                .iter()
                .enumerate()
                .filter(|(_, (from, to, _))| remap.contains_key(from) && remap.contains_key(to))
                .map(|(new_index, _)| new_index)
                .collect();
            fragments.push(Structure {
                atoms: members.iter().map(|&a| self.atoms[a].clone()).collect(),
                bonds: bond_order
                    .iter()
                    .map(|&old| {
                        let (from, to, kind) = self.bonds[old];
                        (remap[&from], remap[&to], kind)
                    })
                    .collect(),
                stereo_bonds: self
                    .stereo_bonds
                    .iter()
                    .filter_map(|(old, &code)| {
                        let position = bond_order.iter().position(|&b| b == *old)?;
                        Some((position, code))
                    })
                    .collect(),
                positions: members.iter().map(|&a| self.positions[a]).collect(),
                isotopic_h: self
                    .isotopic_h
                    .iter()
                    .filter(|(carrier, _)| remap.contains_key(carrier))
                    .map(|(carrier, counts)| (remap[carrier], *counts))
                    .collect(),
                folded_h: self
                    .folded_h
                    .iter()
                    .filter(|hydrogen| remap.contains_key(&hydrogen.carrier))
                    .map(|hydrogen| FoldedHydrogen {
                        carrier: remap[&hydrogen.carrier],
                        ..*hydrogen
                    })
                    .collect(),
                protons_hard_moved: self.protons_hard_moved,
                free_protons: 0,
                ride_marks: Vec::new(),
                taut_ext: self.taut_ext,
                chiral_flag: self.chiral_flag,
                fold_source: members.iter().map(|&a| source(a)).collect(),
                polymer: None,
                smiles_parities: self
                    .smiles_parities
                    .iter()
                    .filter_map(|(old, &mark)| {
                        let position = members.iter().position(|&a| a == *old)?;
                        Some((position, mark))
                    })
                    .collect(),
                bond_directions: self
                    .bond_directions
                    .iter()
                    .filter_map(|(old, &dir)| {
                        let position = bond_order.iter().position(|&b| b == *old)?;
                        Some((position, dir))
                    })
                    .collect(),
            });
        }
        fragments
    }
}

/// Marker bit over a [`Structure::stereo_bonds`] code: the polymer
/// frame shift moved the code onto a rewritten bond, and the moved
/// state carries no parity. The reference's edit pair is why
/// (runichi.c `OrigAtData_RemoveBond`/`OrigAtData_AddBond`): the
/// remove captures the old bond's per-endpoint stereo value at the
/// edit quadruple's SECOND atom (the second half-bond removal
/// overwrites the first capture), and the add re-applies that one
/// captured value verbatim to BOTH endpoints of the new bond — so a
/// capture read at the negative side (the old bond's drawn-first
/// atom was not the second edit atom) leaves both endpoints
/// negative. The pointed-edge stereo perception
/// (ichister.c `get_z_coord`, `bPointedEdgeStereo > 0`) reads only
/// non-negative slots, so no endpoint of the moved bond defines a
/// center — the wedge parity is lost outright, `-SAtZZ` included.
/// The `/rB` echo still speaks the moved bond (the writer masks the
/// bit before the p/P case).
pub const STEREO_MOVED_INERT: u8 = 0x80;

/// The code a stereo map entry carries without the moved marker.
#[must_use]
pub fn visible_stereo(code: u8) -> u8 {
    code & !STEREO_MOVED_INERT
}

/// Whether the entry is a frame-shift-moved (parity-inert) code.
#[must_use]
pub fn is_moved_stereo(code: u8) -> bool {
    code & STEREO_MOVED_INERT != 0
}

/// Allowed valences of the organic subset; the implicit hydrogen
/// count is the smallest allowed valence that absorbs the bond-order
/// sum, so hypervalent S/P chemistry (sulfate's S, phosphate's P)
/// needs no hydrogens where a single fixed valence would invent them.
pub fn allowed_valences(element: &str) -> &'static [f64] {
    match element {
        "C" => &[4.0],
        "N" => &[3.0],
        "O" => &[2.0],
        "S" => &[2.0, 4.0, 6.0],
        "P" => &[3.0, 5.0],
        "F" | "Cl" | "Br" | "I" | "H" => &[1.0],
        _ => &[],
    }
}

/// The valence-gap hydrogen count for one atom.
pub fn valence_gap(element: &str, bond_order_sum: f64) -> u32 {
    for allowed in allowed_valences(element) {
        if *allowed + 1e-9 >= bond_order_sum {
            return (allowed - bond_order_sum).round().max(0.0) as u32;
        }
    }
    0
}

/// The valence-gap hydrogen count for a positively charged atom: the
/// onium table, where the charge itself satisfies the neutral valence
/// (R3S+ sulfonium, R4P+ phosphonium carry no riding hydrogen). Only
/// the group-15/16 onium series realizes its charge as a removable
/// proton; all other cations read gap zero and keep their charge in
/// `/q`.
pub fn cation_valence_gap(element: &str, bond_order_sum: f64) -> u32 {
    let onium: &[f64] = match element {
        "N" | "P" => &[4.0],
        "O" | "S" | "Se" | "Te" => &[3.0],
        _ => return 0,
    };
    for allowed in onium {
        if *allowed + 1e-9 >= bond_order_sum {
            return (allowed - bond_order_sum).round().max(0.0) as u32;
        }
    }
    0
}

/// The charged-valence range: the reference's charged-valence rows
/// (ichirvr1.c:118-469). Neutral atoms admit the whole span between
/// their valence points — N reads [3, 5] (4 is the not-yet-
/// standardized onium state the charge standardization walks to N⁺,
/// 5 the nitro/nitrate N(V)), S reads [2, 6] with S-OH's 3 and 5 real
/// (sulfate reads 5). A charged atom reads the reference's shifted
/// primary valence alone — anions V−1, onium group-15/16/17 cations
/// V+1, group-13/14 (and H) cations V−1: N⁺ is exactly 4, O⁻ exactly
/// 1, C⁺ exactly 3 — a charged N(V) or S(VII) is no valence at all.
pub fn charged_valences(element: &str, charge: i32) -> Option<Vec<f64>> {
    let base: Vec<f64> = match element {
        "H" => vec![1.0],
        "B" => vec![3.0],
        "C" => vec![4.0],
        "N" => vec![3.0, 5.0],
        "O" => vec![2.0],
        "F" | "Cl" | "Br" | "I" => vec![1.0],
        "Si" => vec![4.0],
        "P" => vec![3.0, 5.0],
        "S" | "Se" | "Te" => vec![2.0, 3.0, 4.0, 5.0, 6.0],
        _ => return None,
    };
    if charge == 0 {
        return Some(base);
    }
    let onium = matches!(
        element,
        "N" | "P" | "O" | "S" | "Se" | "Te" | "F" | "Cl" | "Br" | "I"
    );
    let delta = if charge < 0 || onium { charge } else { -charge };
    let value = base[0] + delta as f64;
    if value < 0.0 {
        None
    } else {
        Some(vec![value])
    }
}

/// Whether a bond-order sum plus hydrogens lands in the admitted
/// span (the set's first..last interval).
pub fn valence_admits(set: &[f64], used: f64) -> bool {
    used >= set[0] - 1e-6 && used <= set[set.len() - 1] + 1e-6
}

/// The next admitted valence at or above `used` — the count an
/// under-valent atom still needs (clamped to the span's top).
pub fn valence_needed(set: &[f64], used: f64) -> f64 {
    if used <= set[0] + 1e-6 {
        set[0]
    } else {
        set[set.len() - 1].min(used).max(set[0])
    }
}

pub fn bond_order(kind: u32) -> f64 {
    match kind {
        2 => 2.0,
        3 => 3.0,
        4 => 1.5,
        _ => 1.0,
    }
}

impl Structure {
    /// Folds explicit hydrogen atoms onto their carriers: plain H
    /// and D/T alike add to the carrier's hydrogen count (the /h
    /// layer is isotope-blind), D/T also land in
    /// [`Structure::isotopic_h`] for the /i layer, and the hydrogen
    /// atoms leave the graph — the reference numbers heavy atoms
    /// only.
    pub fn fold_explicit_hydrogens(&mut self) {
        if !self.atoms.iter().any(|atom| atom.element == "H") {
            return;
        }
        let mut isotopic_h = std::mem::take(&mut self.isotopic_h);
        let mut keep = vec![true; self.atoms.len()];
        let mut folds: Vec<(usize, u32, u16)> = Vec::new();
        let mut folded: Vec<FoldedHydrogen> = Vec::new();
        for (index, atom) in self.atoms.iter().enumerate() {
            if atom.element != "H" {
                continue;
            }
            let carrier = self.bonds.iter().find_map(|&(from, to, _)| {
                if from == index {
                    Some(to)
                } else if to == index {
                    Some(from)
                } else {
                    None
                }
            });
            // A hydrogen survives as a structural atom when it is
            // charged (hydride: InChI=1S/H/q-1), when it has no
            // carrier at all (the valence gap reads it as H2), or
            // when it is an H-H pair's LOWER index — the coalescence
            // TARGET, the higher member folding onto it so the
            // survivor keeps the pair's first original number
            // (InChI=1S/H2/h1H, aux N:1). Otherwise it rides: onto
            // its heavy carrier, or downward within an H-H chain.
            let rides = match carrier {
                None => false,
                Some(carrier) => {
                    atom.charge == 0 && (self.atoms[carrier].element != "H" || carrier < index)
                }
            };
            if !rides {
                continue;
            }
            keep[index] = false;
            let carrier = carrier.expect("a riding hydrogen has a carrier");
            folds.push((carrier, 1, atom.isotope));
            let bond = self
                .bonds
                .iter()
                .enumerate()
                .find_map(|(bond_index, &(from, to, _))| {
                    ((from == index && to == carrier) || (to == index && from == carrier))
                        .then_some(bond_index)
                });
            let (code, narrow_at_carrier) = match bond {
                Some(bond_index) => match self.stereo_bonds.get(&bond_index).copied() {
                    Some(code) if !is_moved_stereo(code) => {
                        (visible_stereo(code), self.bonds[bond_index].0 == carrier)
                    }
                    _ => (0, false),
                },
                None => (0, false),
            };
            let lift = match (code, narrow_at_carrier) {
                (1, true) => 1,
                (6, true) => 2,
                (4, _) => 3,
                _ => 0,
            };
            let offset = (self.positions.len() == self.atoms.len()).then(|| {
                let (cx, cy) = self.positions[carrier];
                let (x, y) = self.positions[index];
                (x - cx, y - cy)
            });
            folded.push(FoldedHydrogen {
                carrier,
                offset,
                lift,
                isotope: atom.isotope,
            });
        }
        for (carrier, count, isotope) in folds {
            self.atoms[carrier].h_count += count;
            match isotope {
                2 => isotopic_h.entry(carrier).or_insert((0, 0)).0 += 1,
                3 => isotopic_h.entry(carrier).or_insert((0, 0)).1 += 1,
                _ => {}
            }
        }
        self.isotopic_h = isotopic_h;
        let mut remap = vec![0usize; self.atoms.len()];
        let mut next = 0usize;
        let mut fold_source = Vec::with_capacity(self.atoms.len());
        for index in 0..self.atoms.len() {
            if keep[index] {
                remap[index] = next;
                next += 1;
                fold_source.push(index);
            }
        }
        self.fold_source = fold_source;
        for hydrogen in &mut folded {
            hydrogen.carrier = remap[hydrogen.carrier];
        }
        self.folded_h = folded;
        self.atoms = self
            .atoms
            .iter()
            .enumerate()
            .filter(|(index, _)| keep[*index])
            .map(|(_, atom)| atom.clone())
            .collect();
        self.positions = self
            .positions
            .iter()
            .enumerate()
            .filter(|(index, _)| keep[*index])
            .map(|(_, position)| *position)
            .collect();
        let old_bonds = std::mem::take(&mut self.bonds);
        let old_stereo = std::mem::take(&mut self.stereo_bonds);
        let mut new_stereo = std::collections::BTreeMap::new();
        let mut new_index = 0usize;
        for (bond_index, &(from, to, kind)) in old_bonds.iter().enumerate() {
            if !keep[from] || !keep[to] {
                continue;
            }
            if let Some(&stereo) = old_stereo.get(&bond_index) {
                new_stereo.insert(new_index, stereo);
            }
            self.bonds.push((remap[from], remap[to], kind));
            new_index += 1;
        }
        self.stereo_bonds = new_stereo;
        self.isotopic_h = self
            .isotopic_h
            .iter()
            .map(|(carrier, counts)| (remap[*carrier], *counts))
            .collect();
    }

    pub fn total_charge(&self) -> i32 {
        self.atoms.iter().map(|a| a.charge).sum()
    }

    /// Number of incident bonds per atom (heavy-atom degree).
    pub fn degrees(&self) -> Vec<u32> {
        let mut degrees = vec![0; self.atoms.len()];
        for &(from, to, _) in &self.bonds {
            degrees[from] += 1;
            degrees[to] += 1;
        }
        degrees
    }

    /// Bond-order sums per atom index.
    pub fn bond_order_sums(&self) -> Vec<f64> {
        let mut sums = vec![0.0; self.atoms.len()];
        for &(from, to, kind) in &self.bonds {
            let order = bond_order(kind);
            sums[from] += order;
            sums[to] += order;
        }
        sums
    }

    /// Implicit/explicit hydrogen count per atom: MDL H-count codes
    /// win, the read-time pin keeps its frozen count (the
    /// once-per-read valence-code derivation already ran in
    /// [`crate::canonical::metals::get_num_h`]), then the molfile
    /// valence code for UNPINNED atoms, otherwise the valence gap
    /// (the oracle does the same for code-0 atoms — a bare `O` line
    /// derives H2O). The valence code mirrors get_num_H's release
    /// branches (util.c:894-899) exactly: codes 1-14 pin the count at
    /// the bond-order gap `max(0, code − Σ)` (short-circuiting the
    /// charge/anion/cation pools and the metal-neighbor rule — a
    /// coded O⁻ keeps /q−1 while carrying the coded hydrogens), code
    /// 15 reads zero H on a bond-less atom and the 15-minus-bonds gap
    /// on a bonded one (the reference's literal first branch; a
    /// singly-bonded coded C records H14). The oracle's aromatic
    /// paths fold into the same sum: two aromatic bonds count 3 as
    /// here, and its odd-aromatic replacement-by-singles is the same
    /// integer the half-unit round lands on (3 aromatic would count
    /// 4 there, 4.5 rounding to the same integer here — unreachable
    /// in practice, the oracle rejects such atoms outright). The
    /// salt-annihilation pin shares the read-time pin's seat: a pin
    /// freezes the as-read state — the input-declared code has
    /// already had its say there.
    pub fn hydrogens(&self) -> Vec<u32> {
        let sums = self.bond_order_sums();
        self.atoms
            .iter()
            .zip(&sums)
            .map(|(atom, sum)| {
                if atom.h_count > 0 {
                    atom.h_count
                } else if atom.h_pinned {
                    // The pin is FINAL as read — the read-time
                    // derivation (metals::get_num_h) already applied
                    // the valence code once; re-reading the code here
                    // would resurrect hydrogens the metal-hydride
                    // extraction just moved away.
                    0
                } else if atom.valence_code != 0 {
                    if atom.valence_code == 15 && *sum == 0.0 {
                        0
                    } else {
                        (atom.valence_code as f64 - *sum).round().max(0.0) as u32
                    }
                } else if atom.charge < 0 {
                    match charged_valences(&atom.element, atom.charge) {
                        Some(set) => (valence_needed(&set, *sum) - sum).round().max(0.0) as u32,
                        None => 0,
                    }
                } else if atom.charge > 0 {
                    cation_valence_gap(&atom.element, *sum)
                } else {
                    valence_gap(&atom.element, *sum)
                }
            })
            .collect()
    }

    /// The Hill formula: C first, H second, the remaining elements
    /// alphabetically (the identifier's formula-layer convention).
    pub fn hill_formula(&self) -> String {
        let composition = self.composition();
        let mut carbon = 0u32;
        let mut hydrogen = 0u32;
        let mut rest: Vec<(String, u32)> = Vec::new();
        for (element, count) in composition {
            match element.as_str() {
                "C" => carbon = count,
                "H" => hydrogen = count,
                _ => rest.push((element, count)),
            }
        }
        rest.sort();
        let mut out = String::new();
        {
            let mut push = |element: &str, count: u32| {
                if count == 0 {
                    return;
                }
                out.push_str(element);
                if count > 1 {
                    out.push_str(&count.to_string());
                }
            };
            push("C", carbon);
            if carbon > 0 {
                push("H", hydrogen);
            }
            for (element, count) in &rest {
                push(element, *count);
            }
            if carbon == 0 {
                push("H", hydrogen);
            }
        }
        out
    }

    /// Element → count, with the hydrogens from [`Self::hydrogens`].
    pub fn composition(&self) -> Vec<(String, u32)> {
        use std::collections::BTreeMap;
        let mut map: BTreeMap<String, u32> = BTreeMap::new();
        for (atom, hydrogens) in self.atoms.iter().zip(self.hydrogens()) {
            *map.entry(atom.element.clone()).or_insert(0) += 1;
            if hydrogens > 0 {
                *map.entry("H".to_string()).or_insert(0) += hydrogens;
            }
        }
        map.into_iter().collect()
    }

    pub fn element(&self, index: usize) -> Result<&str> {
        self.atoms.get(index).map_or_else(
            || err(format!("atom index {index} out of range")),
            |a| Ok(a.element.as_str()),
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn structure(atoms: Vec<AtomRecord>, bonds: Vec<(usize, usize, u32)>) -> Structure {
        Structure {
            atoms,
            bonds,
            ..Default::default()
        }
    }

    fn atom(element: &str) -> AtomRecord {
        AtomRecord {
            element: element.to_string(),
            h_count: 0,
            h_pinned: false,
            valence_code: 0,
            isotope: 0,
            charge: 0,
        }
    }

    #[test]
    fn bare_oxygen_composes_water_the_way_the_oracle_does() {
        // A code-0 atom infers H from the valence gap: O with no
        // bonds -> 2 H (recorded identity/breadth water is H2O).
        let s = structure(vec![atom("O")], vec![]);
        assert_eq!(s.composition(), vec![("H".into(), 2), ("O".into(), 1)]);
    }

    #[test]
    fn mdl_hcount_codes_win_over_the_valence_gap() {
        // Ammonium: code 5 -> 4 explicit H (recorded as H3N only
        // after the proton standardization).
        let mut n = atom("N");
        n.h_count = 4;
        n.charge = 1;
        let s = structure(vec![n], vec![]);
        assert_eq!(s.composition(), vec![("H".into(), 4), ("N".into(), 1)]);
    }

    #[test]
    fn anionic_heteroatoms_take_no_implicit_hydrogen() {
        // Acetate: the anionic O carries no H; the mobile H enters via
        // the /p standardization, not here.
        let mut o_anion = atom("O");
        o_anion.charge = -1;
        let s = structure(
            vec![atom("C"), atom("C"), atom("O"), o_anion],
            vec![(0, 1, 1), (1, 2, 2), (1, 3, 1)],
        );
        let composition = s.composition();
        assert_eq!(
            composition,
            vec![("C".into(), 2), ("H".into(), 3), ("O".into(), 2)],
            "acetate composition is C2H3O2 before standardization"
        );
    }

    #[test]
    fn aromatic_bonds_count_one_point_five() {
        // Benzene: each C sees 1.5 + 1.5 = 3.0 -> one valence gap -> 1 H.
        let atoms = (0..6).map(|_| atom("C")).collect();
        let bonds = (0..6).map(|i| (i, (i + 1) % 6, 4)).collect();
        let s = structure(atoms, bonds);
        let composition = s.composition();
        assert_eq!(composition, vec![("C".into(), 6), ("H".into(), 6)]);
    }
}
