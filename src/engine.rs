//! The engine façade: parses a molfile and runs the registered
//! layers. Closed for modification, open for extension — new layers
//! join the registry in `layers::default_layers` without this file
//! changing.

use crate::error::{err, Result};
use crate::graph::Structure;
use crate::layers::{default_layers, standardization, LayerEmitter, MANDATORY_KINDS};
use crate::molfile;
use crate::options::Options;

/// The reference's normally-allowed input size: the total atom count
/// over which the identifier speaks the beta version
/// (ichisize.h:51 NORMALLY_ALLOWED_INP_MAX_ATOMS; the reader's
/// default cap needs -LargeMolecules to lift, while the WRITER marks
/// every structure beyond the bound `1B` regardless of options,
/// ichiprt1.c:1684-1688).
const NORMALLY_ALLOWED_INP_MAX_ATOMS: usize = 1024;

pub struct Engine {
    structure: Structure,
    /// The submitted structure exactly as parsed — explicit hydrogens
    /// and input charges intact. The AuxInfo reversibility block
    /// echoes this, not the normalized form.
    original: Structure,
    /// The net proton shift the (DE)PROTONATION standardization and
    /// the hard group-H removal applied — the `/p` layer's value on
    /// the pinned path (zero when the layers read the heuristics).
    proton_shift: i32,
    /// The generation options this engine runs under — the stereo
    /// layers consult them at emit, the hydrogen perception obeys
    /// `do_not_add_h`, and the assembler reads the version prefix.
    options: Options,
    /// The Fixed-H analysis under `options.fixed_h`: the pre-taut
    /// snapshot's canonical numbering, H deltas, formula and charge
    /// (the /f layer and the aux /F: block read it).
    fixed_h: Option<crate::canonical::fixedh::FixedH>,
    layers: Vec<Box<dyn LayerEmitter>>,
    /// Disconnected sibling components, each a fully-piped Engine of
    /// its own. Empty on the single-component path — today's shape,
    /// bit-for-bit. The identifier and the aux assemble over the
    /// siblings per the reference's component sort (ichimake.c
    /// CompINChI2) when this is non-empty.
    siblings: Vec<Engine>,
    /// The salt disconnection (the reference's
    /// TG_FLAG_DISCONNECT_SALTS_DONE) ran on this structure.
    salt_disconnected: bool,
    /// The coordination-metal disconnection (the reference's
    /// TG_FLAG_DISCONNECT_COORD_DONE) ran on this structure — the /r
    /// RecMet layer speaks ONLY when this is set; a salt-only
    /// disconnection never reconnects.
    metal_disconnected: bool,
    /// The RECONNECTED identifier's engine (options.rec_met, built
    /// over the salt-disconnected but metal-BONDED copy — the
    /// reference's prep_inp_data[1], runichi3.c:673-683).
    reconnected: Option<Box<Engine>>,
    /// The whole-structure polymer treatment (the reader's units plus
    /// the derived state): the /z layer and the aux /Z: echo read it.
    /// `None` when the input carries no polymer data.
    polymer: Option<crate::layers::polymer::PolymerLayer>,
    /// The auxiliary line of the UNEDITED structure under the modern
    /// treatment — appended after `/U/` so the submitted structure
    /// stays recoverable (runichi.c 2107-2122).
    noedits_aux: Option<String>,
}

impl Engine {
    /// Parses the V2000 molfile subset, normalizes the bonded ion
    /// pairs (terminal N⁺–O⁻), folds explicit hydrogen atoms onto
    /// their carriers, and equips the default layer registry — the
    /// standard identifier path.
    pub fn from_molfile(input: &str) -> Result<Self> {
        Self::with_options(input, Options::default())
    }

    /// [`Engine::from_molfile`] under generation `options` — the
    /// reference's option flags (see [`Options`]). The default options
    /// reproduce the standard identifier bit-for-bit.
    pub fn with_options(input: &str, options: Options) -> Result<Self> {
        // The read follows the option set the way the reference's does
        // (mol_fmt1.c arms its property-line loop on treat_polymers):
        // the default read skips the whole V2000 Sgroup family
        // (superatom abbreviations included — plain atoms + bonds,
        // "Ignore polymer data"); the -Polymers reads parse it, where
        // the superatom types fail the read with the accumulated line
        // texts. The V3000 SGROUP blocks stay discarded under both
        // (the reference's V3000 reader never converts them).
        let original = if options.polymers == crate::options::PolymersMode::No {
            molfile::parse(input)?
        } else {
            molfile::parse_with_polymers(input)?
        };
        Self::from_read(original, options)
    }

    /// Reads a day-1 SMILES string and derives the identity — the
    /// local SMILES ingest edge (the `smiles.parg` contract). The
    /// pipeline after the read is the molfile path's, shared verbatim;
    /// the input carries no polymer frame, so the polymer treatment
    /// sees none.
    pub fn from_smiles(input: &str) -> Result<Self> {
        Self::from_read(crate::smiles::read(input)?, Options::default())
    }

    /// The pipeline over a READ structure: everything
    /// [`Self::with_options`] does after the molfile parse — the
    /// whole-structure preprocessing, the transforms, the component
    /// split, the assembly. [`Self::from_smiles`] shares it verbatim.
    pub(crate) fn from_read(original: Structure, options: Options) -> Result<Self> {
        // The whole-structure preprocessing (the reference's read +
        // The whole-structure preprocessing (the reference's read +
        // PreprocessOneStructure, runichi3.c:540-720): the ion-pair
        // normalization and the explicit-H fold run over the WHOLE
        // structure (they never cross components), then the drawn-H
        // pinning of DoNotAddH, the hydrogen materialization, the
        // salt disconnection, the RecMet copy, the coordination
        // disconnection — and only THEN the components split and
        // pipe. The transforms must precede the split: a
        // coordination center is ONE submitted component whose
        // disconnection CREATES the components (cisplatin: Pt(NH3)2
        // Cl2 reads whole, emits five).
        let mut base = original.clone();
        // The polymer treatment (the reference's
        // ValidateAndPreparePolymerAndPseudoatoms, run over the
        // submitted atoms before the normalization): validation, the
        // v1.05 cyclization, the v1.06 frame shift.
        let polymer = polymer_treat(&mut base, &original, &options)?;
        // The aux echo (and the reversibility block) speak the STORED
        // structure — the post-treatment atoms, before the
        // normalization (the reference's OrigAtData_StoreNativeInput).
        let echo_structure = if polymer.is_some() {
            base.clone()
        } else {
            original.clone()
        };
        let noedits_aux = match (&polymer, options.polymers) {
            (Some(_), crate::options::PolymersMode::Modern) if original.polymer.is_some() => {
                let mut unedited = original.clone();
                let unedited_options = crate::options::Options {
                    frame_shift: crate::options::FrameShift::None,
                    ..options.clone()
                };
                // The unedited echo re-runs the pipeline under the
                // same options minus the edits — the DoNotAddH pin
                // rides along (the oracle's /U/ appendix repeats the
                // CRV deficiency digits the pin produces).
                if unedited_options.do_not_add_h {
                    for atom in &mut unedited.atoms {
                        atom.h_pinned = true;
                    }
                }
                let unedited_polymer = polymer_treat(&mut unedited, &original, &unedited_options)?;
                let engine = Self::from_prepared(
                    unedited.clone(),
                    unedited,
                    unedited_options,
                    false,
                    false,
                    None,
                    unedited_polymer,
                    None,
                )?;
                Some(engine.aux_string()?)
            }
            _ => None,
        };
        standardization::normalize_internal_salts(&mut base);
        base.fold_explicit_hydrogens();
        if options.do_not_add_h {
            // DoNotAddH: only drawn hydrogens exist — every atom is
            // pinned at its post-fold count (the folded explicit H
            // atoms; the implicit derivation never runs because the
            // read never added any H and pinning holds the gap
            // derivations off), so the transforms materialize
            // nothing.
            for atom in &mut base.atoms {
                atom.h_pinned = true;
            }
        } else {
            // The read-time materialization: the reference's num_H
            // was fixed at read time and the disconnect never
            // re-derives it — the ammine ligand the reader gave its
            // two hydrogens keeps them as a bare NH2(-) component,
            // the bare =O stays a bare O.
            crate::canonical::metals::materialize_hydrogens(&mut base);
        }
        let salt_disconnected = crate::canonical::metals::disconnect_salts(&mut base);
        let metal_pending = crate::canonical::metals::may_disconnect_metals(&base);
        // The RECONNECTED copy (runichi3.c:673-683): the
        // salt-disconnected but metal-BONDED structure, piped
        // separately for the /r layer.
        let reconnected = if options.rec_met && metal_pending {
            let rec_base = base.clone();
            let rec_salt = salt_disconnected;
            Some(Box::new(Self::from_prepared(
                rec_base.clone(),
                rec_base,
                options.clone(),
                rec_salt,
                false,
                None,
                None,
                None,
            )?))
        } else {
            None
        };
        let metal_disconnected = crate::canonical::metals::disconnect_metals(&mut base);
        Self::from_prepared(
            base,
            echo_structure,
            options,
            salt_disconnected,
            metal_disconnected,
            reconnected,
            polymer,
            noedits_aux,
        )
    }

    /// The assembly over a PREPARED whole structure: the transforms
    /// have run, the components split and pipe independently (the
    /// reference's GetOneComponent, runichi.c:1307), each a full
    /// single-component Engine whose fold_source speaks the
    /// submitted numbering. The assembly sorts by the reference's
    /// component comparator and joins the layers with the component
    /// separator.
    #[allow(clippy::too_many_arguments)]
    fn from_prepared(
        mut base: Structure,
        original: Structure,
        options: Options,
        salt_disconnected: bool,
        metal_disconnected: bool,
        reconnected: Option<Box<Engine>>,
        polymer: Option<crate::layers::polymer::PolymerLayer>,
        noedits_aux: Option<String>,
    ) -> Result<Self> {
        // An isolated positively charged hydrogen atom is a free
        // PROTON (the reference's ATT_PROTON): it never reaches the
        // formula — each leaves the atom list and rides the /p
        // balance (a lone H+ prints bare `/p+1`; the Ti chelate's four
        // print `/p+4`).
        let free_protons = base.lift_free_protons();
        let fragments = base.split_components();
        if fragments.len() > 1 {
            let siblings = fragments
                .into_iter()
                .map(|fragment| Self::from_original(fragment, options.clone()))
                .collect::<Result<Vec<_>>>()?;
            return Ok(Engine {
                structure: Structure::default(),
                original,
                proton_shift: free_protons as i32,
                options,
                fixed_h: None,
                layers: Vec::new(),
                siblings,
                salt_disconnected,
                metal_disconnected,
                reconnected,
                polymer,
                noedits_aux,
            });
        }
        let mut engine = Self::from_original(base, options)?;
        engine.original = original;
        engine.salt_disconnected = salt_disconnected;
        engine.metal_disconnected = metal_disconnected;
        engine.reconnected = reconnected;
        engine.polymer = polymer;
        engine.noedits_aux = noedits_aux;
        Ok(engine)
    }

    /// The single-component pipeline: everything [`Engine::with_options`]
    /// does after the parse and the whole-structure preprocessing,
    /// over one (already-prepared) structure.
    fn from_original(original: Structure, options: Options) -> Result<Self> {
        let mut structure = original.clone();
        // The whole-structure pass already normalized and folded; the
        // re-runs here are idempotent no-ops (no H atoms, no live
        // ion pairs survive them).
        standardization::normalize_internal_salts(&mut structure);
        structure.fold_explicit_hydrogens();
        // The Fixed-H SNAPSHOT (ichimake.c:3904): the preprocessed
        // structure copied BEFORE the taut pass — the (DE)PROTONATION
        // and the hard group-H removal never touch it.
        let snapshot = options.fixed_h.then(|| structure.clone());
        // The experimental tautomer extensions stamp onto the
        // pipeline's structure state (the reference's taut flags ride
        // bTautFlags into the perception, ichiparm.c 1988–2005); the
        // snapshot above stays a pre-taut artifact — the enlarged
        // groups the flags admit are downstream knowledge both
        // readings share.
        structure.taut_ext = options.taut_ext();
        // The (DE)PROTONATION normalization: charged structures read
        // as their conjugate form before any layer runs; the pinned
        // H/charge state is final. The reader's free protons (the
        // isolated H+ atoms it lifted) open the balance — they surface
        // as /p unless a component's conjugate-form pass nets them out
        // (acetate + H+ reads as neutral acetic acid).
        let mut proton_shift = structure.free_protons as i32;
        if let Some(std) = crate::canonical::protons::standardize(&structure) {
            // The pass's added protons draw from the free pool the
            // reader lifted: the two contributions NET (acetate's
            // conjugate pass adds the very H+ that was lifted).
            proton_shift += std.removed_protons as i32 - std.added_protons as i32;
            structure.protons_hard_moved = std.hard_moved;
            for (atom, h) in structure.atoms.iter_mut().zip(&std.h) {
                atom.h_count = *h;
                atom.h_pinned = true;
            }
            for (atom, charge) in structure.atoms.iter_mut().zip(&std.charge) {
                atom.charge = *charge;
            }
            // The hard removal's π alternation: the bond orders the
            // route moved ride with the proton (the reference keeps
            // them — BNS_EF_SAVE_ALL), and the tautomer machinery
            // reads the new orders from here on. The ride also leaves
            // its mobility MARKS (the reference's ALT12NS /
            // ALTERN|TRIPLE bond types): the salt-role sets read
            // those, not the plain orders.
            let mut ride_marks = vec![0u8; structure.bonds.len()];
            for (a, b, order, mark) in &std.bonds {
                for (index, bond) in structure.bonds.iter_mut().enumerate() {
                    let (from, to) = (bond.0, bond.1);
                    if (from == *a && to == *b) || (from == *b && to == *a) {
                        bond.2 = *order;
                        ride_marks[index] = *mark;
                    }
                }
            }
            structure.ride_marks = ride_marks;
        }
        let group_removals = remove_group_protons(&mut structure);
        proton_shift += group_removals;
        // The group-H removal is the 5.2b hard pass's group route; a
        // successful removal sets the same normalization flag.
        if group_removals > 0 {
            structure.protons_hard_moved = true;
        }
        // SUCF resolves per structure (the reference's on-the-fly mode
        // mutation, runichi2.c:538–552): the molfile chiral flag set
        // forces ABSOLUTE — the chiral-flag mode stays and the stereo
        // type reads /s1 with the /m standing; the flag clear forces
        // RELATIVE — the reference sets REQ_MODE_RELATIVE_STEREO
        // (clearing the racemic bit), so the relative reshape plus the
        // InChI=1/ prefix apply.
        let mut options = options;
        if options.chiral_flag_stereo && !structure.chiral_flag {
            options = options.with_relative_stereo();
        }
        // The Fixed-H analysis (ichican2.c 6246-6400): deltas,
        // CanonGraph07 numbering seeded by (nSymmRankBase, NumHfixed),
        // the snapshot's formula and charge.
        let fixed_h = match &snapshot {
            Some(snapshot) => {
                let centers = fixed_h_centers(&structure, &options);
                let main_inverted = fixed_h_main_inverted(&structure, &options);
                Some(crate::canonical::fixedh::analyze(
                    snapshot,
                    &structure,
                    &centers,
                    main_inverted,
                )?)
            }
            None => None,
        };
        Ok(Engine {
            structure,
            original,
            proton_shift,
            options: options.clone(),
            fixed_h: fixed_h.clone(),
            layers: default_layers(&options, proton_shift, fixed_h),
            siblings: Vec::new(),
            salt_disconnected: false,
            metal_disconnected: false,
            reconnected: None,
            polymer: None,
            noedits_aux: None,
        })
    }

    /// The generation options this engine runs under.
    pub fn options(&self) -> &Options {
        &self.options
    }

    /// The normalized structure — diagnostics for the triage tools.
    pub fn structure(&self) -> &Structure {
        &self.structure
    }

    /// The net proton shift the standardization applied (the `/p`
    /// layer's pinned-path value).
    pub fn proton_shift(&self) -> i32 {
        self.proton_shift
    }

    /// The derived segments, tagged by layer kind — everything the
    /// registered layers emit. Milestones add layers; the gates match
    /// tagged segments against the oracle's recording by kind.
    pub fn segments(&self) -> Result<Vec<(Option<char>, String)>> {
        let mut out = Vec::new();
        for layer in &self.layers {
            if let Some(segment) = layer.emit(&self.structure)? {
                out.push((layer.segment_kind(), segment));
            }
        }
        Ok(out)
    }

    /// Assembles the full InChI string, segments sorted by declared
    /// layer order. Errors until the registered layers cover the
    /// mandatory kinds (formula + connection): a partial layer set
    /// must never present itself as an identifier.
    pub fn inchi_string(&self) -> Result<String> {
        if !self.siblings.is_empty() {
            let assembled = self.assemble_identifier()?;
            return Ok(self.hidden(&assembled));
        }
        let registered: Vec<Option<char>> = self.layers.iter().map(|l| l.segment_kind()).collect();
        for mandatory in &MANDATORY_KINDS {
            if !registered.contains(mandatory) {
                return err(format!(
                    "inchi_string: mandatory layer kind {:?} not registered yet — \
                     the engine's layer set is milestone-partial",
                    mandatory
                        .map(|c| c.to_string())
                        .unwrap_or_else(|| "formula".to_string())
                ));
            }
        }

        let mut sorted: Vec<&Box<dyn LayerEmitter>> = self.layers.iter().collect();
        sorted.sort_by_key(|layer| layer.order());
        // The version prefix: the beta flavor wins over every option
        // when the structure crosses the large-molecule bound (the
        // reference emits `1B` before consulting the standard flag,
        // ichiprt1.c:3149-3158), the options' standard flag otherwise —
        // the non-std modes (SRel/SRac/SUCF/SUU/SLUUD) read `InChI=1/`
        // (the reference's bStdFormat), everything else `InChI=1S/`.
        let mut out = String::from(self.version_prefix());
        let mut appended = false;
        let mut appended_z = false;
        for layer in sorted {
            // The /z segment splices in by declared order (between /p
            // and /b) even though it is not a registered layer.
            if layer.order() > crate::layers::order::Z && !appended_z {
                if let Some(segment) = self.emit_z(&self.structure)? {
                    out.push('/');
                    out.push_str(&segment);
                    appended = true;
                }
                appended_z = true;
            }
            if let Some(segment) = layer.emit(&self.structure)? {
                // An EMPTY segment (the formula layer over a structure
                // with no atoms — the bare free-proton input) carries
                // nothing: the next layer's `/` lands straight on the
                // version prefix (`InChI=1S/p+1`, the oracle's shape).
                if segment.is_empty() {
                    continue;
                }
                if appended {
                    out.push('/');
                }
                out.push_str(&segment);
                appended = true;
            }
        }
        if !appended_z {
            if let Some(segment) = self.emit_z(&self.structure)? {
                out.push('/');
                out.push_str(&segment);
            }
        }
        Ok(self.hidden(&out))
    }

    /// The legacy Zz-hide post-edit over an assembled identifier line
    /// (`EditINCHI_HidePolymerZz`); the text untouched otherwise.
    fn hidden(&self, text: &str) -> String {
        match &self.polymer {
            Some(layer) if self.options.polymers == crate::options::PolymersMode::Legacy => {
                crate::layers::polymer::hide_polymer_zz(text, "", layer.star_count()).0
            }
            _ => text.to_string(),
        }
    }

    /// The aux line's share of the hide post-edit: the gate reads the
    /// identifier's /z presence (the caller knows it stands).
    fn hidden_aux(&self, text: &str) -> String {
        match &self.polymer {
            Some(layer) if self.options.polymers == crate::options::PolymersMode::Legacy => {
                crate::layers::polymer::hide_aux_line(text, layer.star_count())
            }
            _ => text.to_string(),
        }
    }

    /// The `/z` segment over this engine's polymer treatment.
    fn emit_z(&self, working: &Structure) -> Result<Option<String>> {
        match &self.polymer {
            Some(layer) => layer.emit(working),
            None => Ok(None),
        }
    }

    /// The InChIKey over the assembled identifier — the truncated
    /// SHA-256 key, computed natively (see [`crate::key`]).
    pub fn inchikey(&self) -> Result<String> {
        crate::key::inchikey(&self.inchi_string()?)
    }

    /// The total atom count across every component — the reference's
    /// nAtomsAllComp, the emitted structures' atoms summed over the
    /// component list (ichiprt1.c:1422-1424).
    fn total_atoms(&self) -> usize {
        if self.siblings.is_empty() {
            self.structure.atoms.len()
        } else {
            self.siblings
                .iter()
                .map(|sibling| sibling.structure.atoms.len())
                .sum()
        }
    }

    /// The version prefix the assembled identifier speaks: the beta
    /// flavor wins over every option when the total atom count crosses
    /// the large-molecule bound, the options' standard flag otherwise
    /// (see [`Engine::inchi_string`]).
    fn version_prefix(&self) -> &'static str {
        if self.total_atoms() > NORMALLY_ALLOWED_INP_MAX_ATOMS || self.polymer.is_some() {
            "InChI=1B/"
        } else if self.options.is_standard() {
            "InChI=1S/"
        } else {
            "InChI=1/"
        }
    }

    /// The `-RecMet` output line: the main (disconnected) identifier
    /// under the non-standard prefix, followed — ONLY when the
    /// standard pass actually disconnected a coordination metal — by
    /// `/r` and the reconnected identifier's layers (the reference's
    /// two-part line, FAQ 7.3: the pipeline runs twice, disconnected
    /// then over the original bonds). A salt-only disconnection never
    /// reconnects (TECHMAN 6.1), so the line is then the bare
    /// identifier.
    pub fn recmet_string(&self) -> Result<String> {
        let main = self.inchi_string()?;
        match &self.reconnected {
            None => Ok(main),
            Some(reconnected) => {
                let identifier = reconnected.inchi_string()?;
                let layers = identifier
                    .strip_prefix("InChI=1S/")
                    .or_else(|| identifier.strip_prefix("InChI=1B/"))
                    .or_else(|| identifier.strip_prefix("InChI=1/"))
                    .unwrap_or(&identifier);
                Ok(format!("{main}/r{layers}"))
            }
        }
    }

    /// The key output the reference CLI prints for the assembled
    /// identifier under the options' key flags (ichimain.c:1334–1412):
    /// `InChIKey=<key>`, each requested extension on its own
    /// `XHash1=`/`XHash2=` line (newline-joined); under `MergeHash` the
    /// single `InChIHash=<key>-<xtra1>-<xtra2>` line with a bare dash
    /// for an absent extension. Without the flags this is the bare
    /// `InChIKey=` line. The identifier itself never changes — see
    /// [`Options`].
    pub fn inchikey_output(&self) -> Result<String> {
        let (key, xtra1, xtra2) = crate::key::key_extensions(&self.inchi_string()?)?;
        let xtra1 = self.options.xhash1.then_some(xtra1);
        let xtra2 = self.options.xhash2.then_some(xtra2);
        Ok(if self.options.merge_hash {
            crate::key::merged_line(&key, xtra1.as_deref(), xtra2.as_deref())
        } else {
            let mut out = format!("InChIKey={key}");
            if let Some(x1) = &xtra1 {
                out.push_str("\nXHash1=");
                out.push_str(x1);
            }
            if let Some(x2) = &xtra2 {
                out.push_str("\nXHash2=");
                out.push_str(x2);
            }
            out
        })
    }

    /// The multi-component identifier: the siblings' identifiers
    /// sorted by the reference's component comparator (ichimake.c
    /// CompINChI2 — Hill formula WITHOUT terminal H, prefix-goes-last,
    /// then more atoms first, greater periodic numbers first), then
    /// assembled: dot-joined formulas, `;`-joined per-component layer
    /// segments, identical adjacent components multiplied `n*`, and
    /// the /p layer one NET segment (the sum of the components'
    /// shifts). The version prefix reads `1S` only when every
    /// component is standard. Under [`Options::fixed_h`] each
    /// sibling's own `/f` block is stripped from the main line and
    /// re-assembled as ONE multi-component `/f` block — the list
    /// writers' conventions (ichiprt1.c
    /// OutputINCHI_FixedHLayerWithSublayers over ichiprt3.c's
    /// str_HillFormula2 / str_FixedH_atoms / str_Charge2): the fixed
    /// formulas dot-joined with bare-count multipliers, the fixed-H
    /// deltas and the charge fields `;`-joined per component with the
    /// `n*` and bare-count run marks, and NO `/p` (the protons segment
    /// is mobile-H only).
    fn assemble_identifier(&self) -> Result<String> {
        // Each sibling identifier splits into (kind, segment) pairs —
        // the formula carries no letter, the layers do. The assembly
        // joins BY KIND (components carry different layer sets; the
        // sodium's /q must not swallow the acid's /p), the /p excluded
        // from the per-component join and emitted once as the NET
        // shift. The sibling's /f block (everything from its `f`
        // segment on — the fixed formula, its /h /q sub-segments and
        // the FI block) is lifted out: no main layer begins with `f`.
        let mut parts: Vec<Vec<(char, String)>> = Vec::new();
        for sibling in &self.siblings {
            let id = sibling.inchi_string()?;
            let body = id
                .strip_prefix("InChI=1S/")
                .or_else(|| id.strip_prefix("InChI=1B/"))
                .or_else(|| id.strip_prefix("InChI=1/"))
                .expect("a sibling identifier carries a version prefix");
            let segments: Vec<(char, String)> = body
                .split('/')
                .enumerate()
                .map(|(index, segment)| {
                    (
                        if index == 0 {
                            '\0'
                        } else {
                            segment.chars().next().unwrap_or('\0')
                        },
                        segment.to_string(),
                    )
                })
                .collect();
            // The sibling's /f block (everything from its `f` segment
            // on — the fixed formula, its /h /q sub-segments and the FI
            // block) is lifted out of the main line: no main layer
            // begins with `f`.
            let fixed_start = segments
                .iter()
                .position(|(kind, _)| *kind == 'f')
                .unwrap_or(segments.len());
            parts.push(segments[..fixed_start].to_vec());
        }
        let components = self.fixed_components()?;
        let mut order: Vec<usize> = (0..parts.len()).collect();
        order.sort_by(|&a, &b| compare_components(&self.siblings[a], &self.siblings[b]));
        // Identical adjacent FORMULAS group under a multiplier (the
        // reference's formula prefix counts components with the same
        // Hill formula — the two oxygens of the permanganate
        // recording write `2O` though one is neutral and one −1, the
        // charges speaking through their individual /q slots).
        let mut groups: Vec<Vec<usize>> = Vec::new();
        for &index in &order {
            match groups.last_mut() {
                Some(members) if parts[members[0]][0].1 == parts[index][0].1 => {
                    members.push(index);
                }
                _ => groups.push(vec![index]),
            }
        }
        // Identical components — the same constitution under the same
        // formula, a contiguous run after the constitutional sort —
        // order by their stereo fields DESCENDING over the parity
        // BITS: a stereo-bearing component precedes its stereo-free
        // twin, a class whose center differs from its first (`+`,
        // bit 1) precedes the same-handed class (`-`, bit 0), and
        // within a class the m1 twin precedes its m0 twin (the
        // breadth18 recording's four enantiomeric twins order
        // [1,4,2,3] over their file order [1,2,3,4]; the breadth16
        // racemate rows put the defined twin before the blind one).
        for members in &mut groups {
            let mut run_start = 0;
            for position in 1..=members.len() {
                let same_run = position < members.len()
                    && compare_components(
                        &self.siblings[members[run_start]],
                        &self.siblings[members[position]],
                    ) == std::cmp::Ordering::Equal;
                if !same_run {
                    let run = &mut members[run_start..position];
                    run.sort_by(|&a, &b| {
                        let key = |member: usize| {
                            let field = |kind: char| {
                                parts[member]
                                    .iter()
                                    .find(|(k, _)| *k == kind)
                                    .map(|(_, v)| v[1..].to_string())
                                    .unwrap_or_default()
                            };
                            let centers = field('t');
                            let bits: String = centers
                                .chars()
                                .filter(|c| !c.is_ascii_digit())
                                .map(|c| match c {
                                    '+' => '1',
                                    '-' => '0',
                                    _ => '2',
                                })
                                .collect();
                            (!centers.is_empty(), bits, field('m'))
                        };
                        key(b).cmp(&key(a))
                    });
                    run_start = position;
                }
            }
        }
        // The top-level prefix speaks the whole component list — the
        // beta flavor when the SUM crosses the bound, even when each
        // component stays under it (the reference's nAtomsAllComp).
        let mut out = String::from(self.version_prefix());
        let formulas: Vec<String> = groups
            .iter()
            .map(|members| {
                let formula = parts[members[0]][0].1.clone();
                // The formula multiplier is a bare count (the
                // recording's `K.Mn.2H2O.2O`); the asterisk belongs to
                // the layer segments only.
                if members.len() > 1 {
                    format!("{}{}", members.len(), formula)
                } else {
                    formula
                }
            })
            .collect();
        out.push_str(&formulas.join("."));
        // The layer kinds in the reference's order (formula, c, h, q,
        // p, z, b, t, m, s, i). Each member of a group speaks its own
        // segment; the join merges consecutive equal non-empty
        // segments (`2*+1`) and keeps empty segments as bare slots.
        let kinds = ['c', 'h', 'q'];
        for kind in kinds {
            let mut present = false;
            let mut fields: Vec<String> = Vec::new();
            for members in &groups {
                for &member in members {
                    let segment = parts[member]
                        .iter()
                        .find(|(k, _)| *k == kind)
                        .map(|(_, v)| v[1..].to_string())
                        .unwrap_or_default();
                    present = present || !segment.is_empty();
                    fields.push(segment);
                }
            }
            if present {
                out.push('/');
                out.push_str(kind.to_string().as_str());
                out.push_str(&merge_runs(fields).join(";"));
            }
        }
        // The net proton shift: one segment, the sum of the
        // components' shifts plus the reader's free protons, omitted
        // when nothing moved (the reference's /p rides after /q,
        // before /z).
        let net: i32 =
            self.proton_shift + self.siblings.iter().map(|s| s.proton_shift).sum::<i32>();
        if net != 0 {
            let sign = if net > 0 { '+' } else { '-' };
            out.push('/');
            out.push_str(&format!("p{sign}{}", net.abs()));
        }
        // The polymer /z: one whole-structure segment over the
        // combined canonical numbering (units never cross components;
        // the numbers continue across them).
        if let Some(layer) = &self.polymer {
            let structures: Vec<&Structure> = order
                .iter()
                .map(|&index| &self.siblings[index].structure)
                .collect();
            let numbering = crate::layers::polymer::PolymerLayer::combined_numbering(&structures);
            if let Some(segment) = layer.emit_segment(&numbering)? {
                out.push('/');
                out.push_str(&segment);
            }
        }
        // The remaining kinds after the polymer layer. The /t /b /i
        // slots ride the components' `;` list with the empties kept
        // (a trailing `;` for a component without the layer, the
        // recordings' `t2-;`), the /m concatenates each component's
        // inversion bit DIRECTLY — no separators, a `.` for a
        // component without stereo, trailing dots kept (the
        // lactate-salt recordings' `m0.`, `m0..`, `m10.`) — and the
        // /s prints once, the components without a type dropping out
        // (`s1`).
        let kinds = ['b', 't', 'm', 's', 'i'];
        for kind in kinds {
            let mut present = false;
            let mut fields: Vec<String> = Vec::new();
            for members in &groups {
                for &member in members {
                    let segment = parts[member]
                        .iter()
                        .find(|(k, _)| *k == kind)
                        .map(|(_, v)| v[1..].to_string())
                        .unwrap_or_default();
                    present = present || !segment.is_empty();
                    fields.push(segment);
                }
            }
            if present {
                out.push('/');
                out.push_str(kind.to_string().as_str());
                let text = match kind {
                    'm' => fields
                        .iter()
                        .map(|field| {
                            if field.is_empty() {
                                "."
                            } else {
                                field.as_str()
                            }
                        })
                        .collect::<Vec<_>>()
                        .join(""),
                    's' => {
                        // The /s type: every component sharing the type
                        // prints it once (the reference's `s1` for the
                        // identical lactate pair); differing types stay
                        // `;`-joined, empties dropped.
                        let non_empty: Vec<String> = fields
                            .iter()
                            .filter(|field| !field.is_empty())
                            .cloned()
                            .collect();
                        if non_empty.windows(2).all(|pair| pair[0] == pair[1]) {
                            non_empty.first().cloned().unwrap_or_default()
                        } else {
                            non_empty.join(";")
                        }
                    }
                    _ => merge_runs(fields).join(";"),
                };
                out.push_str(&text);
            }
        }
        // The fixed-H block: one /f over all components, in the same
        // sorted order, present when any component's /f is active.
        if components.iter().any(|component| component.active) {
            out.push('/');
            out.push_str(&assemble_fixedh_block(&order, &components));
        }
        Ok(out)
    }

    /// The multi-component AuxInfo: the per-component canonical fields
    /// `;`-joined over the sorted component order, the echo
    /// (`/rA /rB /rC`) whole-structure over the submitted input. Under
    /// the fixed-H mode the aux second pass (`/F:` plus its `/E:` and
    /// `/it:` repetition fields) rides when the identifier's /f carried
    /// non-isotopic content — ichiprt1.c's `repeat_INChI_Aux_output`
    /// with AL_FIXH tags.
    fn assemble_aux(&self) -> Result<String> {
        let mut order: Vec<usize> = (0..self.siblings.len()).collect();
        order.sort_by(|&a, &b| compare_components(&self.siblings[a], &self.siblings[b]));
        let mut field_aux: Vec<Vec<(String, String)>> = Vec::new();
        for &index in &order {
            let aux = self.siblings[index].aux_string()?;
            field_aux.push(split_aux_fields(&aux));
        }
        let norm: i32 = field_aux
            .iter()
            .filter_map(|fields| {
                fields
                    .iter()
                    .find(|(tag, _)| tag.is_empty())
                    .and_then(|(_, v)| v.split('/').nth(1))
                    .and_then(|v| v.parse::<i32>().ok())
            })
            .max()
            .unwrap_or(0);
        // CRV joins the per-component fields like the rest (the
        // cisplatin recording: `/CRV:;;2*1-1;` — the ClH components'
        // normalized charges read empty, the NH2⁻ ones merge
        // `2*1-1`, the bare Pt⁴⁺ speaking through the identifier's
        // /q only), with the layer segments' multiplier semantics:
        // consecutive equal non-empty fields collapse to `n*field`,
        // an empty field stays one bare slot.
        let canonical_tags = ["N:", "E:", "gE:", "it:", "iN:"];
        let mut out = format!("AuxInfo=1/{norm}");
        for tag in canonical_tags {
            let mut present = false;
            let mut fields: Vec<String> = Vec::new();
            for aux in &field_aux {
                let value = aux
                    .iter()
                    .find(|(t, _)| t == tag)
                    .map(|(_, v)| v.clone())
                    .unwrap_or_default();
                present = present || !value.is_empty();
                fields.push(value);
            }
            if present {
                out.push('/');
                out.push_str(tag);
                out.push_str(&merge_runs(fields).join(";"));
            }
        }
        // The /F: second pass (ichiprt1.c's AL_FIXH run): one field per
        // component over the sorted order — the fixed numbering (`m`
        // when it repeats the main one) and the fixed equivalence
        // (`m`/classes/empty), then the inverted-stereo mark. The
        // second pass rides only when the identifier's /f carried
        // NON-isotopic content (bNonTautNonIsoIdentifierNotEmpty); an
        // FI-only /f block (the d2o recording) leaves it out.
        let components = self.fixed_components()?;
        if components.iter().any(|component| component.non_iso_content) {
            let mut numberings = Vec::new();
            let mut equivalents = Vec::new();
            let mut inversions = Vec::new();
            for (position, &index) in order.iter().enumerate() {
                let sibling = &self.siblings[index];
                let main = |tag: &str| {
                    field_aux[position]
                        .iter()
                        .find(|(t, _)| t == tag)
                        .map(|(_, v)| v.clone())
                        .unwrap_or_default()
                };
                let fields = match &sibling.fixed_h {
                    Some(fixed) => crate::auxinfo::fixed_pass_fields(
                        &sibling.structure,
                        fixed,
                        &main("N:"),
                        &main("E:"),
                    ),
                    None => crate::auxinfo::FixedHPassFields {
                        numbering: String::new(),
                        equ: String::new(),
                        inverted: false,
                    },
                };
                numberings.push(fields.numbering);
                equivalents.push(fields.equ);
                inversions.push(if fields.inverted { "m" } else { "" }.to_string());
            }
            out.push_str("/F:");
            out.push_str(&merge_repetitions(numberings).join(";"));
            if equivalents.iter().any(|field| !field.is_empty()) {
                out.push_str("/E:");
                out.push_str(&merge_repetitions(equivalents).join(";"));
            }
            if inversions.iter().any(|field| !field.is_empty()) {
                out.push_str("/it:");
                out.push_str(&merge_repetitions(inversions).join(";"));
            }
        }
        let mut present = false;
        let mut fields: Vec<String> = Vec::new();
        for aux in &field_aux {
            let value = aux
                .iter()
                .find(|(t, _)| t == "CRV:")
                .map(|(_, v)| v.clone())
                .unwrap_or_default();
            present = present || !value.is_empty();
            fields.push(value);
        }
        if present {
            out.push_str("/CRV:");
            out.push_str(&merge_runs(fields).join(";"));
        }
        out.push_str(&crate::auxinfo::reversibility_block(
            &self.original,
            &self.options,
        ));
        Ok(out)
    }

    /// Each sibling's slice of the `/f` block (sibling order — index
    /// through the assembly's sorted `order`).
    fn fixed_components(&self) -> Result<Vec<crate::layers::fixedh::FixedHComponent>> {
        self.siblings
            .iter()
            .map(|sibling| match &sibling.fixed_h {
                Some(fixed) => {
                    let layer = crate::layers::fixedh::FixedHLayer::new(
                        fixed.clone(),
                        sibling.options.clone(),
                    );
                    layer.component(&sibling.structure)
                }
                None => Ok(crate::layers::fixedh::FixedHComponent {
                    formula: String::new(),
                    formula_differs: false,
                    h_text: None,
                    atoms: 0,
                    q_field: String::new(),
                    q_differs: false,
                    active: false,
                    non_iso_content: false,
                }),
            })
            .collect()
    }

    /// The AuxInfo line beside the identifier: canonical numbering,
    /// equivalence classes, charges, and the echo of the submitted
    /// structure (see [`crate::aux`]). The options ride along — SNon
    /// clears the inverted-stereo block; the Fixed-H analysis appends
    /// the `/F:` repetition block when the identifier's /f carried
    /// non-isotopic content. Under [`Options::rec_met`] a coordination
    /// disconnect appends the reference's embedded `/R:` block — the
    /// SHORT aux of the RECONNECTED pass (its canonical fields, the
    /// reversibility echo never repeating).
    pub fn aux_string(&self) -> Result<String> {
        let base = if !self.siblings.is_empty() {
            self.assemble_aux()?
        } else {
            let fixed_block = self
                .fixed_h
                .as_ref()
                .map(|fixed| {
                    crate::layers::fixedh::FixedHLayer::new(fixed.clone(), self.options.clone())
                        .non_iso_content(&self.structure)
                        .unwrap_or(false)
                })
                .unwrap_or(false);
            crate::auxinfo::aux_info(
                &self.original,
                &self.structure,
                self.proton_shift,
                &self.options,
                self.fixed_h.as_ref(),
                fixed_block,
            )?
        };
        // The polymer aux: the /Z: unit echo, then — under the modern
        // treatment — the /U/ appendix carrying the unedited
        // structure's aux (runichi.c 2107-2122).
        let mut base = base;
        if let Some(layer) = &self.polymer {
            if layer.aux_has_units() {
                base.push_str("/Z:");
                base.push_str(&layer.aux_z_block());
            }
            if let Some(noedits) = &self.noedits_aux {
                let body = noedits.strip_prefix("AuxInfo=").unwrap_or(noedits);
                base.push_str("/U/");
                base.push_str(body);
            }
        }
        let base = self.hidden_aux(&base);
        match (&self.reconnected, self.options.rec_met) {
            (Some(reconnected), true) => {
                let aux = reconnected.aux_string()?;
                // The body keeps its own leading slash: `/R:` rides
                // against `/0/N:...` exactly as the main line rides
                // against `AuxInfo=1`.
                let body = aux.strip_prefix("AuxInfo=1").unwrap_or(&aux);
                // The short-aux form: the canonical fields only — the
                // reversibility echo never repeats under /R:.
                let body = body.split("/rA:").next().unwrap_or(body);
                Ok(format!("{base}/R:{body}"))
            }
            _ => Ok(base),
        }
    }
}

/// The wedge-defined stereo centers over the working structure — the
/// Fixed-H stereo refinement's input (the main pass's center inputs).
fn fixed_h_centers(working: &Structure, options: &Options) -> Vec<(usize, Vec<usize>, u32)> {
    let counts = standardization::adjusted_hydrogens(working);
    let ranks = crate::layers::hydrogen::canonical_ranks_for(working);
    let (adjacency, invariants) = crate::canonical::graph_of(working);
    let mask = crate::canonical::tautomer::endpoint_mask(working, &counts);
    let groups = crate::canonical::main_canon_groups(working, &counts);
    let ligand_symmetry = crate::canonical::canonical_ranks_and_symmetry(
        &adjacency,
        &invariants,
        &crate::canonical::tautomer::without_mobile_h(&counts, &mask),
        &groups,
    )
    .1;
    crate::canonical::stereo::center_inputs(
        working,
        &counts,
        &ranks,
        &ligand_symmetry,
        options.stereo_at_zz,
        // The FixedH refinement's centers stay wedge-defined — the
        // double-bond descriptors serve the aux numbering only.
        false,
    )
}

/// Whether the main aux verdict adopted its inverted pass (the aux
/// `/it:im` condition) — the /F: `it:m` marker mirrors it.
fn fixed_h_main_inverted(working: &Structure, options: &Options) -> bool {
    if options.no_stereo {
        return false;
    }
    let counts = standardization::adjusted_hydrogens(working);
    let ranks = crate::layers::hydrogen::canonical_ranks_for(working);
    let tautomeric = crate::canonical::tautomer::mobile_groups(working, &counts, &ranks)
        .iter()
        .any(|group| group.count > group.charge);
    crate::canonical::stereo::informed_verdict(
        working,
        &counts,
        &ranks,
        tautomeric,
        options.stereo_at_zz,
        options.do_not_add_h,
    )
    .map(|verdict| verdict.sign != 0 && crate::canonical::stereo::inverted_marker(&verdict))
    .unwrap_or(false)
}

/// The hard group-H removal (the reference's HardRemoveAcidicProtons,
/// TECHMAN 5.2b): a cationic structure whose registered mobile-H
/// group still holds a removable proton sheds it onto the group's
/// acidic oxygen as a fixed −1 — the cation stays put, the pinned
/// total reads neutral, and the shift surfaces as `/p+1` with no `/q`
/// and no mobile group. Each removal is gated by the reference's
/// REM_PROTON route test over the two virtual group stars (the
/// H-donor star and the acidic =O/N-O star): only a proton whose
/// donor-to-acceptor skeleton route the balanced search can cover
/// leaves the structure.
fn remove_group_protons(structure: &mut Structure) -> i32 {
    let mut removals = 0;
    loop {
        // The quota: one removal per unit of positive charge — the
        // reference's COUNTED total (ATTOT_TOT_CHARGE), so a cation
        // the charge-type classifier declined (a quaternary N(+)
        // beside a DoNotAddH unusual-valence neighbor) never opens
        // it. The +2 family lands when the charged super-group merge
        // follows.
        let total = crate::canonical::protons::counted_charge_total(structure) as i32 + removals;
        if total <= 0 {
            break;
        }
        // The fixed cation the shift leaves behind: an N/P(+) with no
        // hydrogen of its own (the quaternary centers included).
        let plus = structure.atoms.iter().position(|atom| {
            atom.charge == 1
                && atom.h_count == 0
                && matches!(
                    crate::canonical::protons::el_number(&atom.element),
                    Some(7 | 15)
                )
        });
        let Some(plus) = plus else {
            break;
        };
        // The derived hydrogen counts (implicit H never shows in
        // `h_count`), the canonical ranks and the registered mobile
        // groups over them.
        let hydrogens = structure.hydrogens();
        let ranks = crate::layers::hydrogen::canonical_ranks_for(structure);
        let groups = crate::canonical::tautomer::mobile_groups(structure, &hydrogens, &ranks);
        let mut membership: Vec<Option<usize>> = vec![None; structure.atoms.len()];
        for (index, group) in groups.iter().enumerate() {
            for &rank in &group.ranks {
                if let Some(atom) = ranks.iter().position(|&r| r == rank) {
                    membership[atom] = Some(index);
                }
            }
        }
        // The holder: the group member still carrying its hydrogen.
        let Some(holder) = (0..structure.atoms.len())
            .find(|&atom| membership[atom].is_some() && hydrogens[atom] > 0)
        else {
            break;
        };
        // The acceptor: the group's double-bonded, hydrogen-free
        // member — where the moved proton turns into a fixed charge.
        let sums = structure.bond_order_sums();
        let degrees = structure.degrees();
        let members: Vec<usize> = groups[membership[holder].unwrap()]
            .ranks
            .iter()
            .filter_map(|&rank| ranks.iter().position(|&r| r == rank))
            .collect();
        let acceptor = members
            .iter()
            .copied()
            .find(|&atom| hydrogens[atom] == 0 && sums[atom] > degrees[atom] as f64)
            .unwrap_or(holder);
        let _ = plus;
        // The route: donor star vs acidic star over the whole
        // structure — no route, no removal.
        let route = rem_proton_route_for(structure, holder, acceptor);
        if std::env::var_os("INCHI_TRACE_PROTON").is_some() {
            eprintln!("GROUP-REM plus={plus} holder={holder} acceptor={acceptor} route={route}");
        }
        if !route {
            break;
        }
        // Apply: freeze the derived counts (the ±1 heuristics must not
        // re-read the half-moved state), then move the proton.
        if !structure.atoms.iter().all(|atom| atom.h_pinned) {
            for (atom, h) in structure.atoms.iter_mut().zip(&hydrogens) {
                atom.h_count = *h;
                atom.h_pinned = true;
            }
        }
        structure.atoms[holder].h_count = hydrogens[holder] - 1;
        structure.atoms[acceptor].charge -= 1;
        removals += 1;
    }
    removals
}

/// The REM_PROTON route test over a fresh network for this pass: one
/// t-group star over the H-donor heteroatoms, one over the acidic
/// =O/N-O oxygens, both as the reference builds them for the hard
/// removal (AR_HARD classes, neutral-valence gate, member-edge
/// capacity raises).
fn rem_proton_route_for(structure: &Structure, holder: usize, acceptor: usize) -> bool {
    let mut context = crate::canonical::protons::ProtonContext::new(structure);
    context.load_forbidden(structure);
    let (donors, acids) = crate::canonical::protons::hard_removal_stars(&context);
    let mut net = crate::canonical::protons::build_acid_route_network(&context, &donors, &acids);
    crate::canonical::bns::rem_proton_route_moved(&mut net, holder, acceptor).route
}

/// The multi-component layer and aux-field join semantics: identical
/// consecutive NON-EMPTY fields collapse to one `n*field` slot (the
/// decahydrate recording's `2*+1`, the cisplatin aux's `2*1-1`); an
/// empty field is one bare slot and never multiplies.
fn merge_runs(fields: Vec<String>) -> Vec<String> {
    let mut runs: Vec<(usize, String)> = Vec::new();
    for segment in fields {
        match runs.last_mut() {
            Some((count, last)) if !segment.is_empty() && *last == segment => {
                *count += 1;
            }
            _ => runs.push((1, segment)),
        }
    }
    runs.into_iter()
        .map(|(count, segment)| {
            if count > 1 {
                format!("{count}*{segment}")
            } else {
                segment
            }
        })
        .collect()
}

/// The mixed repetition-field join (ichiprt3.c str_Charge2's second
/// pass and str_AuxEqu): consecutive equal `m` marks collapse to a
/// BARE count (`2m`, the decahydrate's `13m`), consecutive equal value
/// fields collapse to the starred `n*value` (`2*-1`), and an empty
/// field stays one bare slot; the two mark styles never cross-merge
/// (the permanganate recording: `2m;2*-1;;m`).
fn merge_repetitions(fields: Vec<String>) -> Vec<String> {
    enum Class {
        Empty,
        Mark,
        Value,
    }
    let mut runs: Vec<(Class, usize, String)> = Vec::new();
    for field in fields {
        let class = if field.is_empty() {
            Class::Empty
        } else if field == "m" {
            Class::Mark
        } else {
            Class::Value
        };
        let mergeable = !matches!(class, Class::Empty);
        match runs.last_mut() {
            Some((last_class, count, last)) if mergeable => match (&*last_class, &class) {
                (Class::Mark, Class::Mark) | (Class::Value, Class::Value) if *last == field => {
                    *count += 1;
                }
                _ => runs.push((class, 1, field)),
            },
            _ => runs.push((class, 1, field)),
        }
    }
    runs.into_iter()
        .map(|(class, count, field)| match class {
            Class::Empty => field,
            Class::Mark if count > 1 => format!("{count}{field}"),
            Class::Value if count > 1 => format!("{count}*{field}"),
            _ => field,
        })
        .collect()
}

/// The multi-component `/f` block over the sorted components
/// (ichiprt1.c OutputINCHI_FixedHLayerWithSublayers over ichiprt3.c's
/// str_HillFormula2 / str_FixedH_atoms / str_Charge2): the fixed
/// formulas dot-joined with bare-count multipliers (retracted to the
/// bare `f` when every component's fixed formula equals its mobile
/// one), the fixed-H deltas and the charge fields `;`-joined per
/// component, and NO `/p` (the protons segment is mobile-H only,
/// strutil.h DIFS_p). The corpus witnesses formula, /h and /q; the
/// fixed stereo and FI sub-segments have no multi recording yet.
fn assemble_fixedh_block(
    order: &[usize],
    components: &[crate::layers::fixedh::FixedHComponent],
) -> String {
    let mut out = String::from("f");
    // The formula segment: every component's fixed formula prints
    // whenever the segment fills (a single differing component fills
    // it — the barium recording's `/fBa.2Cl.2H2O` keeps the waters'
    // unchanged H2O), consecutive equals under a bare count.
    if order.iter().any(|&index| components[index].formula_differs) {
        let mut groups: Vec<(usize, String)> = Vec::new();
        for &index in order {
            let formula = components[index].formula.clone();
            match groups.last_mut() {
                Some((count, last)) if *last == formula => *count += 1,
                _ => groups.push((1, formula)),
            }
        }
        let formulas: Vec<String> = groups
            .into_iter()
            .map(|(count, formula)| {
                if count > 1 {
                    format!("{count}{formula}")
                } else {
                    formula
                }
            })
            .collect();
        out.push_str(&formulas.join("."));
    }
    // The fixed-H deltas (IL_HFIX): one field per component, the empty
    // slot bare; consecutive equal NON-EMPTY deltas of equal-length
    // components multiply with the star (str_FixedH_atoms' eq2prev —
    // the memcmp runs over equal-length nNum_H_fixed arrays; the alum
    // recording's `2*1H`). The whole segment retracts when every
    // component's deltas are empty.
    if order
        .iter()
        .any(|&index| components[index].h_text.is_some())
    {
        out.push_str("/h");
        let mut runs: Vec<(usize, String, usize)> = Vec::new();
        for &index in order {
            let component = &components[index];
            let text = component.h_text.clone().unwrap_or_default();
            match runs.last_mut() {
                Some((count, last, atoms))
                    if !text.is_empty() && *last == text && *atoms == component.atoms =>
                {
                    *count += 1;
                }
                _ => runs.push((1, text, component.atoms)),
            }
        }
        let fields: Vec<String> = runs
            .into_iter()
            .map(|(count, text, _)| {
                if count > 1 {
                    format!("{count}*{text}")
                } else {
                    text
                }
            })
            .collect();
        out.push_str(&fields.join(";"));
    }
    // The charges (IL_CHRG under the fixed-H tag): one field per
    // component — empty (zero fixed charge), the `m` repetition mark
    // (the fixed charge equals the nonzero mobile one), or the signed
    // total — joined with the mixed repetition marks. The segment
    // fills when any component carries a NEQ or IS_EMPTY charge bit;
    // an all-marks charge (every component repeating its nonzero
    // mobile charge) omits (CompINChILayers' EQL2PRECED carries no
    // FILL bit).
    if order.iter().any(|&index| components[index].q_differs) {
        out.push_str("/q");
        let fields: Vec<String> = order
            .iter()
            .map(|&index| components[index].q_field.clone())
            .collect();
        out.push_str(&merge_repetitions(fields).join(";"));
    }
    out
}

/// The reference's component comparator (ichimake.c CompINChI2): the
/// Hill formulas WITHOUT terminal H compare ELEMENT-BY-ELEMENT
/// (ichimake.c:272 CompareHillFormulasNoH) — the bare H terms skip
/// out (their totals feed the later H comparison), each element name
/// lexicographic and each count INVERSE (more atoms of that element
/// first: C4H10N before C2H5) — then more atoms first, then greater
/// periodic numbers first, then longer connection tables first, then
/// fewer total H first.
fn compare_components(a: &Engine, b: &Engine) -> std::cmp::Ordering {
    use std::cmp::Ordering;
    // The Hill formula parsed into (element, count) terms, bare H
    // terms dropped (CompareHillFormulasNoH's num_H accumulation).
    let terms = |formula: &str| -> Vec<(String, u32)> {
        let mut out = Vec::new();
        let mut rest = formula;
        while !rest.is_empty() {
            let bytes = rest.as_bytes();
            let mut end = 1;
            if end < bytes.len() && bytes[end].is_ascii_lowercase() {
                end += 1;
            }
            while end < bytes.len() && bytes[end].is_ascii_digit() {
                end += 1;
            }
            let term = &rest[..end];
            let name = term.trim_end_matches(|c: char| c.is_ascii_digit());
            let count: u32 = term[name.len()..].parse().unwrap_or(1);
            if name != "H" {
                out.push((name.to_string(), count));
            }
            rest = &rest[end..];
        }
        out
    };
    let (ta, tb) = (
        terms(&a.structure.hill_formula()),
        terms(&b.structure.hill_formula()),
    );
    // Element name lexicographic, count inverse (ichimake.c 338-345),
    // with GetElementAndCount's carbon trick (ichimake.c 188-192): a
    // BARE "C" reads as "A" — less than any element — so
    // carbon-containing components sort first.
    fn key(element: &str) -> &str {
        if element == "C" {
            "A"
        } else {
            element
        }
    }
    for index in 0..ta.len().min(tb.len()) {
        let (element_a, count_a) = &ta[index];
        let (element_b, count_b) = &tb[index];
        if key(element_a) != key(element_b) {
            return key(element_a).cmp(key(element_b));
        }
        if count_a != count_b {
            return count_b.cmp(count_a);
        }
    }
    // The termination rule (CompareHillFormulasNoH's "string
    // termination > any character"): a formula whose terms ran out
    // while the other's continue sorts LAST. The bare-hydride
    // component's Hill is nothing but a dropped H term — it exhausts
    // at once and lands after the metal (the metal-hydride rows' Pt
    // before the hydride H).
    let ordering = tb.len().cmp(&ta.len());
    if ordering != Ordering::Equal {
        return ordering;
    }
    // More HEAVY atoms first — the reference's nNumberOfAtoms
    // excludes terminal H (ichimake.c: "compare number of atoms
    // (excluding terminal H)"); the hydrogens have their own step
    // below. The earlier terminal-H-counting shortcut ordered the
    // breadth20-13 nucleotides by their H difference a step early.
    let ordering = b.structure.atoms.len().cmp(&a.structure.atoms.len());
    if ordering != Ordering::Equal {
        return ordering;
    }
    // Greater periodic numbers first, in CANONICAL order per
    // component (ichimake.c: the reference compares `nAtom[i]` per
    // canonical rank, not the sorted multiset — near-identical
    // constitutions whose Hill terms agree are ordered by their
    // skeletons, the breadth20-13 nucleotides).
    let canonical_elements = |s: &Engine| -> Option<Vec<u32>> {
        if s.structure.atoms.len() < 2 {
            return None;
        }
        let (adjacency, invariants) = crate::canonical::graph_of(&s.structure);
        let counts = crate::layers::standardization::adjusted_hydrogens(&s.structure);
        let mask = crate::canonical::tautomer::endpoint_mask(&s.structure, &counts);
        let groups = crate::canonical::main_canon_groups(&s.structure, &counts);
        let ranks = crate::canonical::canonical_ranks(
            &adjacency,
            &invariants,
            &crate::canonical::tautomer::without_mobile_h(&counts, &mask),
            &groups,
        );
        let mut by_rank = vec![0u32; ranks.len()];
        for (index, &rank) in ranks.iter().enumerate() {
            let element = crate::canonical::protons::el_number(&s.structure.atoms[index].element)
                .unwrap_or(0) as u32;
            let slot = (rank - 1) as usize;
            by_rank[slot] = element;
        }
        Some(by_rank)
    };
    if let (Some(elements_a), Some(elements_b)) = (canonical_elements(a), canonical_elements(b)) {
        let ordering = elements_b.cmp(&elements_a);
        if ordering != Ordering::Equal {
            return ordering;
        }
        // The connection tables: longer first, then greater entries
        // first (CompINChI2's lenConnTable/nConnTable steps) — the
        // table's compare encodes the reference's negation.
        let table = |s: &Engine| -> crate::canonical::table::ConnectionTable {
            let (adjacency, invariants) = crate::canonical::graph_of(&s.structure);
            let counts = crate::layers::standardization::adjusted_hydrogens(&s.structure);
            let mask = crate::canonical::tautomer::endpoint_mask(&s.structure, &counts);
            let groups = crate::canonical::main_canon_groups(&s.structure, &counts);
            crate::canonical::canonical_table(
                &adjacency,
                &invariants,
                &crate::canonical::tautomer::without_mobile_h(&counts, &mask),
                &groups,
            )
        };
        let ordering = table(a).compare(&table(b));
        if ordering != Ordering::Equal {
            return ordering;
        }
    }
    // MORE total H first — the reference's `num_H2 - num_H1` under
    // its descending-sort convention (ichimake.c: "compare total
    // number of H (inverse: H3 < H2)" reads the sort's point of view:
    // the H-rich component is the greater, sorting first). The
    // permanganate recording's waters before its bare O ride this
    // step; so do the butane/butene probes (the H-rich first).
    let hydrogens = |s: &Engine| -> u32 { s.structure.hydrogens().iter().sum() };
    let ordering = hydrogens(b).cmp(&hydrogens(a));
    if ordering != Ordering::Equal {
        return ordering;
    }
    // Charges last: uncharged first, then ascending charges
    // (ichimake.c 2020-2033 — the permanganate recording's neutral O
    // sorts before the −1 one).
    let (charge_a, charge_b) = (a.structure.total_charge(), b.structure.total_charge());
    if charge_a != 0 && charge_b != 0 {
        return charge_a.cmp(&charge_b);
    }
    (charge_a != 0).cmp(&(charge_b != 0))
}

/// Splits an AuxInfo line into its `/tag:` fields; the empty tag is
/// the `AuxInfo=1/<norm>` header.
fn split_aux_fields(aux: &str) -> Vec<(String, String)> {
    let body = aux.strip_prefix("AuxInfo=").unwrap_or(aux);
    let mut fields = Vec::new();
    let mut parts = body.split('/').peekable();
    if let Some(header) = parts.next() {
        fields.push((String::new(), header.to_string()));
    }
    for part in parts {
        match part.split_once(':') {
            Some((tag, value)) => fields.push((format!("{tag}:"), value.to_string())),
            None => {
                if let Some(last) = fields.last_mut() {
                    last.1.push('/');
                    last.1.push_str(part);
                }
            }
        }
    }
    fields
}

/// The polymer treatment driver over the parsed structure (the
/// reference's ValidateAndPreparePolymerAndPseudoatoms plus the
/// modern frame-shift pre-pass): validates, applies the v1.05
/// cyclization or the v1.06 senior-bond rotation to `base`, and
/// returns the `/z` layer speaking the treated state. `None` when the
/// input carries nothing polymeric.
fn polymer_treat(
    base: &mut Structure,
    submitted: &Structure,
    options: &Options,
) -> Result<Option<crate::layers::polymer::PolymerLayer>> {
    use crate::canonical::polymer as treatment;
    use crate::options::PolymersMode;
    if submitted.polymer.is_none() && treatment::star_atoms(submitted).is_empty() {
        return Ok(None);
    }
    let mut poly = submitted.polymer.clone().unwrap_or_default();
    let mut treated = match treatment::validate(
        submitted,
        options.polymers != PolymersMode::No,
        options.npzz,
    ) {
        Ok(treated) => treated,
        Err(error) => {
            // The fold flow validates the unedited input first; its
            // failure speaks the fold prefix (the units-only and
            // mixed-caps FoldCRU recordings).
            if options.fold_cru && options.polymers == PolymersMode::Modern {
                return crate::error::err(format!(
                    "CRU folding and frame shift analysis failed; {}",
                    error.message()
                ));
            }
            return Err(error);
        }
    };
    match options.polymers {
        PolymersMode::No => {}
        PolymersMode::Modern => {
            if treated.has_units() && options.fold_cru {
                // The fold attempt: CRUs with in-unit repeats prepare
                // fold edits and the edit application always fails
                // downstream (the oracle's FoldCRU contract); CRUs
                // without a repeating pattern fall through and the
                // identifier speaks unedited.
                if treatment::cru_folding_fails(submitted, &poly, &treated) {
                    return crate::error::err(
                        "CRU folding failed; Frame shift analysis failed; Number of crossing bonds in polymer unit is not 0 or 2",
                    );
                }
            }
            if treated.has_units() && treated.pzz.len() >= 2 && options.frame_shift_edits() {
                // The interim (105+) pass: cyclize a working copy,
                // collect its backbones, derive the senior-bond
                // rotation, apply it to `base`. The interim runs under
                // the SAME option set (the reference re-enters the
                // whole pipeline for it, runichi.c:2311 — the taut
                // flags included), so its canonical numbering speaks
                // the tautomer registration the flags admit: a
                // registration the submitted graph's cyclized form
                // ranks differently is a senior bond the derivation
                // never sees.
                let mut interim = submitted.clone();
                interim.taut_ext = options.taut_ext();
                let mut interim_treated = treated.clone();
                treatment::cyclize_units(&mut interim, &mut interim_treated);
                treatment::fill_backbones(&interim, &poly, &mut interim_treated);
                let interim_ranks = crate::layers::hydrogen::canonical_ranks_for(&interim);
                let edited = crate::layers::polymer::apply_frame_shift(
                    base,
                    &mut treated,
                    &interim,
                    &interim_treated,
                    &interim_ranks,
                );
                if edited {
                    for index in 0..poly.units.len() {
                        crate::layers::polymer::rewire_unit_blist(
                            &mut poly.units[index],
                            &treated.units[index],
                        );
                    }
                }
            }
        }
        PolymersMode::Legacy => {
            if treated.has_units() && options.frame_shift_edits() {
                treatment::cyclize_units(base, &mut treated);
                treatment::fill_backbones(base, &poly, &mut treated);
            }
        }
    }
    if !treated.has_units() && treated.zy.is_empty() {
        return Ok(None);
    }
    // The layer speaks the treated structure (the frame shift may
    // have rewired its bonds; atom indices are stable).
    Ok(Some(crate::layers::polymer::PolymerLayer::new(
        base.clone(),
        poly,
        treated,
        options.clone(),
    )))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::graph::Structure;
    use crate::layers::order;

    const WATER: &str = "water\n  AsciiChem\n\n  1  0  0  0  0  0  0  0  0  0999 V2000\n   12.0000   12.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0  0\nM  END\n";

    struct FixedSegment {
        order: u8,
        kind: Option<char>,
        text: &'static str,
    }

    impl LayerEmitter for FixedSegment {
        fn name(&self) -> &'static str {
            "fixed"
        }

        fn order(&self) -> u8 {
            self.order
        }

        fn segment_kind(&self) -> Option<char> {
            self.kind
        }

        fn emit(&self, _structure: &Structure) -> Result<Option<String>> {
            Ok(Some(self.text.to_string()))
        }
    }

    #[test]
    fn a_milestone_partial_layer_set_refuses_to_assemble_an_inchi() {
        // No connection layer registered: the set is milestone-partial
        // and must not present a prefix as an InChI.
        let engine = Engine {
            structure: crate::parse_molfile(WATER).expect("parses"),
            original: Structure::default(),
            proton_shift: 0,
            options: Options::default(),
            fixed_h: None,
            siblings: Vec::new(),
            layers: vec![Box::new(FixedSegment {
                order: order::FORMULA,
                kind: None,
                text: "H2O",
            })],
            salt_disconnected: false,
            metal_disconnected: false,
            reconnected: None,
            polymer: None,
            noedits_aux: None,
        };
        let error = engine.inchi_string().unwrap_err();
        assert!(error.message().contains("mandatory layer kind"));
    }

    #[test]
    fn water_assembles_from_the_registered_layers() {
        let engine = Engine::from_molfile(WATER).expect("parses");
        assert_eq!(engine.inchi_string().unwrap(), "InChI=1S/H2O/h1H2");
    }

    /// A linear n-carbon alkane chain as a V3000 molfile (the V2000
    /// counts line caps at 999 atoms; large molecules arrive as V3000).
    fn alkane_chain(carbons: usize) -> String {
        let mut out = format!(
            "chain\n  generator\n\n  0  0  0  0  0  0  0  0  0  0999 V3000\n\
             M  V30 BEGIN CTAB\nM  V30 COUNTS {carbons} {bonds} 0 0 0\nM  V30 BEGIN ATOM\n",
            bonds = carbons.saturating_sub(1)
        );
        for k in 0..carbons {
            out.push_str(&format!(
                "M  V30 {} C {} {} 0 0\n",
                k + 1,
                k * 12,
                if k % 2 == 0 { 12 } else { 20 }
            ));
        }
        out.push_str("M  V30 END ATOM\n");
        if carbons > 1 {
            out.push_str("M  V30 BEGIN BOND\n");
            for k in 0..carbons - 1 {
                out.push_str(&format!("M  V30 {} 1 {} {}\n", k + 1, k + 1, k + 2));
            }
            out.push_str("M  V30 END BOND\n");
        }
        out.push_str("M  V30 END CTAB\nM  END\n");
        out
    }

    #[test]
    fn structures_past_the_large_molecule_bound_speak_the_beta_version() {
        // 1025 atoms: one past NORMALLY_ALLOWED_INP_MAX_ATOMS — the
        // reference writes InChI=1B regardless of the standard flag
        // (ichiprt1.c:1684-1688), the layers unchanged.
        let engine = Engine::from_molfile(&alkane_chain(1025)).expect("parses");
        let inchi = engine.inchi_string().expect("identifier");
        assert!(
            inchi.starts_with("InChI=1B/C1025H2052/"),
            "beta prefix missing: {}",
            &inchi[..40.min(inchi.len())]
        );
        let key = engine.inchikey().expect("key");
        assert!(key.ends_with("-UHFFFAOYBA-N"), "beta key flag: {key}");
    }

    #[test]
    fn the_bound_structure_stays_standard() {
        // Exactly 1024 atoms: not past the bound (the reference's
        // comparison is strictly greater), the standard flavor stands.
        let engine = Engine::from_molfile(&alkane_chain(1024)).expect("parses");
        let inchi = engine.inchi_string().expect("identifier");
        assert!(
            inchi.starts_with("InChI=1S/C1024H2050/"),
            "standard prefix missing: {}",
            &inchi[..40.min(inchi.len())]
        );
    }

    #[test]
    fn the_beta_bound_reads_the_component_sum() {
        // Two components of 513 atoms each: each stays under the
        // bound, the sum (1026) crosses it — the reference's
        // nAtomsAllComp is the SUM over the component list
        // (ichiprt1.c:1422-1424).
        let mut molfile = String::from(
            "dimer\n  generator\n\n  0  0  0  0  0  0  0  0  0  0999 V3000\n\
             M  V30 BEGIN CTAB\nM  V30 COUNTS 1026 1024 0 0 0\nM  V30 BEGIN ATOM\n",
        );
        for component in 0..2 {
            for k in 0..513 {
                let index = component * 513 + k + 1;
                molfile.push_str(&format!(
                    "M  V30 {index} C {} {} 0 0\n",
                    k * 12,
                    12 + component * 200
                ));
            }
        }
        molfile.push_str("M  V30 END ATOM\nM  V30 BEGIN BOND\n");
        for component in 0..2 {
            for k in 0..512 {
                let base = component * 513;
                molfile.push_str(&format!(
                    "M  V30 {} 1 {} {}\n",
                    component * 512 + k + 1,
                    base + k + 1,
                    base + k + 2
                ));
            }
        }
        molfile.push_str("M  V30 END BOND\nM  V30 END CTAB\nM  END\n");
        let engine = Engine::from_molfile(&molfile).expect("parses");
        let inchi = engine.inchi_string().expect("identifier");
        assert!(
            inchi.starts_with("InChI=1B/2C513H1028"),
            "component-sum beta prefix missing: {}",
            &inchi[..40.min(inchi.len())]
        );
    }

    #[test]
    fn the_key_output_mirrors_the_oracle_cli_lines() {
        // ichimain.c: -Key prints InChIKey=; each XHash flag adds its
        // line; -MergeHash collapses everything onto one InChIHash=
        // line with a bare dash for an absent extension. The oracle's
        // recorded water output (clean 1.07.5 binary).
        let x1 = "e014f429aafac730dc565eecf4ec4d2c4263e05c04ae2ef6";
        let x2 = "80fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855";
        let engine = Engine::from_molfile(WATER).expect("parses");
        assert_eq!(
            engine.inchikey_output().unwrap(),
            "InChIKey=XLYOFNOQVPJJNP-UHFFFAOYSA-N"
        );
        let engine = Engine::with_options(WATER, Options::default().with_xhash1().with_xhash2())
            .expect("parses");
        assert_eq!(
            engine.inchikey_output().unwrap(),
            format!("InChIKey=XLYOFNOQVPJJNP-UHFFFAOYSA-N\nXHash1={x1}\nXHash2={x2}")
        );
        let engine =
            Engine::with_options(WATER, Options::default().with_xhash1().with_merge_hash())
                .expect("parses");
        assert_eq!(
            engine.inchikey_output().unwrap(),
            format!("InChIHash=XLYOFNOQVPJJNP-UHFFFAOYSA-N-{x1}-")
        );
    }

    const H2: &str = "h2\n  chemomer\n\n  2  1  0  0  0  0  0  0  0  0999 V2000\n    1.0000    1.0000    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0  0\n    2.0000    1.0000    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0  0\n  1  2  1  0  0  0  0  0  0  0  0\nM  END\n";

    const LONE_H: &str = "h\n  chemomer\n\n  1  0  0  0  0  0  0  0  0  0999 V2000\n    1.0000    1.0000    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0  0\nM  END\n";

    const HYDRIDE: &str = "h-\n  chemomer\n\n  1  0  0  0  0  0  0  0  0  0999 V2000\n    1.0000    1.0000    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0  0\nM  CHG  1   1  -1\nM  END\n";

    #[test]
    fn molecular_hydrogen_coalesces_to_the_oracle_identifier() {
        // The oracle reads H-H as one atom carrying one implicit H
        // (InChI=1S/H2/h1H); the old fold removed BOTH hydrogens and
        // underflowed the empty partition.
        let engine = Engine::from_molfile(H2).expect("parses");
        assert_eq!(engine.inchi_string().unwrap(), "InChI=1S/H2/h1H");
        assert_eq!(
            engine.aux_string().unwrap(),
            "AuxInfo=1/0/N:1/rA:2nHH/rB:s1;/rC:1,1,0;2,1,0;"
        );
    }

    #[test]
    fn a_lone_uncharged_hydrogen_reads_as_h2() {
        // The valence gap supplies its implicit partner.
        let engine = Engine::from_molfile(LONE_H).expect("parses");
        assert_eq!(engine.inchi_string().unwrap(), "InChI=1S/H2/h1H");
    }

    #[test]
    fn hydride_stays_a_bare_charged_atom() {
        let engine = Engine::from_molfile(HYDRIDE).expect("parses");
        assert_eq!(engine.inchi_string().unwrap(), "InChI=1S/H/q-1");
    }

    #[test]
    fn assembly_follows_declared_layer_order_not_registry_order() {
        // Registry scrambled on purpose; the assembler must sort by
        // `order()` and join only the segments that emit.
        let engine = Engine {
            structure: Structure::default(),
            original: Structure::default(),
            proton_shift: 0,
            options: Options::default(),
            fixed_h: None,
            siblings: Vec::new(),
            layers: vec![
                Box::new(FixedSegment {
                    order: order::P,
                    kind: Some('p'),
                    text: "p+1",
                }),
                Box::new(FixedSegment {
                    order: order::CONNECTION,
                    kind: Some('c'),
                    text: "c1-2",
                }),
                Box::new(FixedSegment {
                    order: order::FORMULA,
                    kind: None,
                    text: "H2O",
                }),
            ],
            salt_disconnected: false,
            metal_disconnected: false,
            reconnected: None,
            polymer: None,
            noedits_aux: None,
        };
        assert_eq!(engine.inchi_string().unwrap(), "InChI=1S/H2O/c1-2/p+1");
    }

    #[test]
    fn the_repetition_join_speaks_both_mark_styles() {
        // The permanganate /f /q recording: two equal marks, two equal
        // values, a bare empty slot, then a lone mark — the styles
        // never cross-merge.
        let fields = vec!["m", "m", "-1", "-1", "", "m"]
            .into_iter()
            .map(str::to_owned)
            .collect();
        assert_eq!(merge_repetitions(fields).join(";"), "2m;2*-1;;m");
        // The decahydrate: thirteen equal marks collapse to the bare
        // count (AuxInfo /F:13m).
        let fields: Vec<String> = std::iter::repeat_n("m".to_string(), 13).collect();
        assert_eq!(merge_repetitions(fields).join(";"), "13m");
        // Equal-value runs take the starred form; unequal neighbours
        // never merge even in the same class.
        let fields = vec!["+1", "+1", "+2", ""]
            .into_iter()
            .map(str::to_owned)
            .collect();
        assert_eq!(merge_repetitions(fields).join(";"), "2*+1;+2;");
    }

    #[test]
    fn the_plain_run_join_keeps_its_own_semantics() {
        // merge_runs (the mobile layers and CRV) multiplies equal
        // NON-EMPTY values with the star and keeps empty slots bare —
        // no `m` special-casing.
        let fields = vec!["(1,2)", "(1,2)", "", "s"]
            .into_iter()
            .map(str::to_owned)
            .collect();
        assert_eq!(merge_runs(fields).join(";"), "2*(1,2);;s");
    }
}
