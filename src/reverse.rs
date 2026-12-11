//! InChI-string → structure reconstruction: the reverse direction of
//! the identity pipeline.
//!
//! The wire grammars mirror the reference reader (INCHI_BASE/src/
//! ichiread.c, dev-time reading only — never vendored):
//! [`ParseSegmentFormula`] (ichiread.c:9810) for the Hill-order atom
//! list, [`ParseSegmentConnections`] (ichiread.c:9084) for the /c
//! branch-stack walk, [`ParseSegmentMobileH`] (ichiread.c:8230) for
//! the /h fixed counts and `(Hn,atoms)` t-groups,
//! [`ParseSegmentCharge`] (ichiread.c:8032), [`ParseSegmentProtons`]
//! (ichiread.c:7426), [`ParseSegmentIsoAtoms`] (ichiread.c:5806),
//! [`ParseSegmentIsoExchgH`] (ichiread.c:5541) for /q /p /i, and the
//! stereo segments [`ParseSegmentSp2`] (ichiread.c:6866, /b),
//! [`ParseSegmentSp3`] (ichiread.c:6600, /t), [`ParseSegmentSp3m`]
//! (ichiread.c:6378, /m) and [`ParseSegmentSp3s`] (ichiread.c:6235,
//! /s).
//!
//! What the reference leaves to its BNS structure restore
//! (ichirvr1..7.c, the deliberately lossy mobile-H/charge placement)
//! this module reconstructs by observable rule — explicit H counts,
//! charges and a valence-feasible Kekulé assignment — and the gate
//! (tests/gate.rs) pins those choices against the oracle's own
//! recorded reconstruction: our forward of our reconstruction must
//! equal the oracle's re-forward of the oracle's reconstruction.
//!
//! Stereo reconstruction diverges from the reference's 0D-parity
//! path (ichirvr2.c `RestoreAtomConnectionsSetStereo`): the reference
//! stores parity descriptors on the restored structure and loses them
//! in its own SDfile serialization, while this module synthesizes the
//! 2D serialization the engine's own perception reads — drawn
//! coordinates plus wedge/crossed bond codes, chosen per center and
//! per double bond against the same perception functions the forward
//! runs ([`crate::canonical::stereo`], [`crate::canonical::
//! bond_stereo`]). The reference's parity inversion on rebuild
//! (ichirvr2.c `bInvertedParity`, keyed on nCompInv2Abs) has no
//! counterpart here: the /m digit is the perceived first center's
//! parity bit, and the wedge direction is fitted to it directly.

use crate::error::{err, Result};
use crate::graph::{AtomRecord, Structure};

const CONTEXT: &str = "reverse";

/// The standard isotope masses the /i layer's ±deltas shift from —
/// the same table the isotope layer emits against.
fn standard_mass(element: &str) -> Option<u16> {
    Some(match element {
        "H" => 1,
        "B" => 11,
        "C" => 12,
        "N" => 14,
        "O" => 16,
        "F" => 19,
        "P" => 31,
        "S" => 32,
        "Cl" => 35,
        "Br" => 79,
        "I" => 127,
        "Se" => 80,
        "Te" => 128,
        "Si" => 28,
        _ => return None,
    })
}

use crate::graph::{charged_valences, valence_admits, valence_needed};

/// A parsed `(Hn,atoms)` mobile-H group (ichiread.c's t-group record).
#[derive(Debug, Clone)]
struct MobileGroup {
    hydrogens: u32,
    endpoints: Vec<usize>,
}

/// A parsed /i entry: per-atom mass delta and/or isotopic-H counts.
#[derive(Debug, Clone, Default)]
struct IsoEntry {
    atom: usize,
    delta: Option<i32>,
    deuteriums: u32,
    tritiums: u32,
}

/// A parsed /t entry: the canonical atom (0-based) and its mark —
/// `-`/`+` defined relative parity, `u`/`?` unknown (ichiread.c's
/// parity_type "-+u?" → 1..4).
#[derive(Debug, Clone)]
struct StereoCenter {
    atom: usize,
    mark: char,
}

/// A parsed /b entry: the double bond's canonical endpoints (0-based,
/// stored high-low as the layer requires) and the mark.
#[derive(Debug, Clone)]
struct StereoBond {
    high: usize,
    low: usize,
    mark: char,
}

/// The parsed layers of one single-component standard InChI.
#[derive(Debug, Clone, Default)]
struct Layers {
    /// Heavy elements in Hill order, expanded per atom (canonical
    /// numbering 1..n; H is implicit and never numbered).
    elements: Vec<String>,
    formula_hydrogens: u32,
    bonds: Vec<(usize, usize)>,
    /// Fixed /h counts per canonical atom (0-based index here).
    fixed_h: Vec<u32>,
    groups: Vec<MobileGroup>,
    charge: i32,
    protons: i32,
    isotopes: Vec<IsoEntry>,
    /// The /i segment's exchangeable-H counts (the `hD2` form after
    /// an empty /i): (deuteriums, tritiums).
    exchanged: (u32, u32),
    /// /t entries (ascending canonical atoms).
    stereo_centers: Vec<StereoCenter>,
    /// /b entries (high-low canonical endpoint pairs, ascending).
    stereo_bonds: Vec<StereoBond>,
    /// /m inversion digit (0 or 1) for the single component.
    inversion: Option<u32>,
    /// /s stereo-type digit; only 1 (absolute) reconstructs — the
    /// engine's standard pipeline emits no other type.
    stereo_type: Option<u32>,
}

impl Layers {
    /// Whether any stereo layer was parsed.
    fn has_stereo(&self) -> bool {
        !self.stereo_centers.is_empty()
            || !self.stereo_bonds.is_empty()
            || self.inversion.is_some()
            || self.stereo_type.is_some()
    }
}

/// Reconstructs a molecular [`Structure`] from a standard InChI
/// string — the reverse direction of the identity pipeline. Scope:
/// single-component standard InChIs with formula / /c / /h (fixed and
/// mobile groups) / /q / /p / /i layers and the stereo layers /b /t
/// /m /s (absolute stereo, /s1); compressed (abc) layers, Fixed-H
/// (`/f`) layers, multi-component strings, relative/racemic types
/// (/s2 /s3) and stereo combined with the isotopic layers are
/// refused with a named error.
pub fn structure_from_inchi(inchi: &str) -> Result<Structure> {
    let layers = parse_layers(inchi)?;
    reconstruct(layers)
}

/// One parsed layer segment: its shape name (the grammar's layer
/// alphabet that matched) with the capture node, or the raw segment
/// text when no layer alphabet matched — the engine classifies those
/// by their first byte, the way the reference's segment dispatch did.
enum Segment<'a> {
    Tokens(&'static str, parsanol::portable::ast::AstNode),
    Raw(&'a str),
}

impl<'a> Segment<'a> {
    /// The segment's verbatim text (its raw text, or the capture's
    /// input span) — the error messages quote it whole.
    fn text(&self, capture: &crate::parg::Capture<'a>) -> &'a str {
        match self {
            Segment::Tokens(_, node) => capture.text(node),
            Segment::Raw(text) => text,
        }
    }

    /// The layer's head byte ('c', 'h', ...).
    fn head(&self, capture: &crate::parg::Capture<'a>) -> u8 {
        self.text(capture)
            .as_bytes()
            .first()
            .copied()
            .unwrap_or(b'\0')
    }

    /// The body after the head letter.
    fn body(&self, capture: &crate::parg::Capture<'a>) -> &'a str {
        let text = self.text(capture);
        text.get(1..).unwrap_or("")
    }
}

/// Classifies a segment no layer alphabet matched. The reference's
/// per-layer walkers checked the out-of-slice markers (`;` component
/// separators, `*` multipliers, abc compression) before the token
/// walk, and this ordering is reproduced here byte-for-byte.
fn classify_raw(
    kind: u8,
    segment: &Segment,
    capture: &crate::parg::Capture,
) -> crate::error::Error {
    let segment_text = segment.text(capture);
    let body = segment.body(capture);
    let multi = || body.contains(';') || body.contains('*');
    let compressed = || body.bytes().any(|b| b.is_ascii_uppercase());
    crate::error::Error::new(match kind {
        b'c' if body.contains(';') => {
            format!("{CONTEXT}: multi-component /c layer is out of the reverse slice")
        }
        b'c' if body.contains('*') => {
            format!("{CONTEXT}: component-multiplied /c layer is out of the reverse slice")
        }
        b'c' if compressed() => {
            format!("{CONTEXT}: compressed (abc) /c layer is out of the reverse slice")
        }
        b'c' => format!("{CONTEXT}: unexpected character in /c {segment_text:?}"),
        b'h' if multi() => {
            format!("{CONTEXT}: multi-component /h layer is out of the reverse slice")
        }
        b'h' => format!("{CONTEXT}: expected atom number in /h {segment_text:?}"),
        b'q' if multi() => {
            format!("{CONTEXT}: multi-component /q layer is out of the reverse slice")
        }
        b'q' => format!("{CONTEXT}: expected +/- value in {segment_text:?}"),
        b'p' if body.contains(';') => {
            format!("{CONTEXT}: multi-component /p layer is out of the reverse slice")
        }
        b'p' => format!("{CONTEXT}: expected +/- value in {segment_text:?}"),
        b'i' if multi() => {
            format!("{CONTEXT}: multi-component /i layer is out of the reverse slice")
        }
        b'i' => format!("{CONTEXT}: expected atom number in /i {segment_text:?}"),
        b'b' | b't' | b'm' | b's' if multi() || compressed() => format!(
            "{CONTEXT}: multi-component or multiplied stereo segment {segment_text:?} is out of the reverse slice"
        ),
        b'b' | b't' | b'm' | b's' if compressed() => format!(
            "{CONTEXT}: compressed (abc) stereo segment {segment_text:?} is out of the reverse slice"
        ),
        b'b' if body.is_empty() => format!("{CONTEXT}: empty /b layer in {segment_text:?}"),
        b't' if body.is_empty() => format!("{CONTEXT}: empty /t layer in {segment_text:?}"),
        b'm' => format!(
            "{CONTEXT}: unsupported /m layer {segment_text:?} (per-component dots and other forms are out of the reverse slice)"
        ),
        b's' => format!("{CONTEXT}: unsupported /s layer {segment_text:?}"),
        _ => format!("{CONTEXT}: unrecognized layer segment {segment_text:?}"),
    })
}

/// Parses the identifier into its layers: the grammar segments the
/// body into its layer token streams (each shape name names the
/// layer), and this walk applies the reference's semantic checks —
/// ichiread.c's segment dispatch over the '/'-separated body.
fn parse_layers(inchi: &str) -> Result<Layers> {
    crate::parg::with_inchi_capture(inchi, |capture| {
        let string = capture
            .child(capture.root(), "inchi_string")
            .ok_or_else(|| crate::error::Error::new(format!("{CONTEXT}: inchi capture missing")))?;
        // The prefix up to the first slash must speak the standard
        // flavor.
        let prefix = capture
            .array_child(&string, "prefix")
            .map(|node| capture.text(&node))
            .unwrap_or("");
        if prefix != "InChI=1S" {
            return err(format!(
                "{CONTEXT}: not a standard InChI (InChI=1S/) string: {inchi:?}"
            ));
        }

        let mut segments: Vec<Segment> = Vec::new();
        if let Some(first) = capture.array_child(&string, "first_seg") {
            segments.push(segment_of(&capture, &first));
        }
        if let Some(segs) = capture.array_child(&string, "segs") {
            for unit in capture.array_items(&segs).iter() {
                if capture.is_empty_marker(unit) {
                    continue;
                }
                if let Some(seg) = capture.deep_child(unit, "seg") {
                    segments.push(segment_of(&capture, &seg));
                }
            }
        }
        if segments.is_empty() {
            return err(format!("{CONTEXT}: empty identifier body"));
        }

        let mut layers = Layers::default();
        parse_formula(&segments[0], &capture, &mut layers)?;

        let mut seen_isotope = false;
        for segment in &segments[1..] {
            let head = segment.head(&capture);
            match (segment, head) {
                (Segment::Tokens("c_seg", node), _) => {
                    parse_connections(node.clone(), &capture, &mut layers)?
                }
                (Segment::Tokens("h_seg", node), _) if !seen_isotope => {
                    parse_hydrogen(node.clone(), &capture, &mut layers)?
                }
                (Segment::Tokens("q_seg", node), _) => {
                    parse_charge(node.clone(), &capture, &mut layers)?
                }
                (Segment::Tokens("p_seg", node), _) => {
                    parse_protons(node.clone(), &capture, &mut layers)?
                }
                (Segment::Tokens("i_seg", node), _) => {
                    seen_isotope = true;
                    parse_isotope(node.clone(), &capture, &mut layers)?;
                }
                // The isotopic-layer exchangeable-H record: `hD2` after
                // an (empty) /i segment (ParseSegmentIsoExchgH).
                (Segment::Tokens("exh_seg", node), _) if seen_isotope => {
                    parse_exchanged_hydrogen(node.clone(), &capture, &mut layers)?
                }
                (Segment::Tokens("b_seg", node), _) => {
                    parse_stereo_bonds(node.clone(), &capture, &mut layers)?
                }
                (Segment::Tokens("t_seg", node), _) => {
                    parse_stereo_centers(node.clone(), &capture, &mut layers)?
                }
                (Segment::Tokens("m_seg", node), _) => {
                    parse_inversion(node.clone(), &capture, &mut layers)?
                }
                (Segment::Tokens("s_seg", node), _) => {
                    parse_stereo_type(node.clone(), &capture, &mut layers)?
                }
                (_, b'f') => {
                    return err(format!(
                        "{CONTEXT}: Fixed-H layer (/f) is out of the reverse slice: {inchi:?}"
                    ));
                }
                // An /h-shaped segment after the /i layer is the
                // exchangeable-H record: the fixed-H alphabet never
                // matches a T/D run (and vice versa), so a shape in
                // the wrong dispatch state is the reference's read
                // error.
                (Segment::Tokens("h_seg", _), _) => {
                    return err(format!(
                        "{CONTEXT}: unexpected exchangeable-H marker in {:?}",
                        segment.text(&capture)
                    ));
                }
                (Segment::Tokens("exh_seg", _), _) => {
                    return err(format!(
                        "{CONTEXT}: unexpected exchangeable-H marker in {:?}",
                        segment.text(&capture)
                    ));
                }
                (Segment::Raw(_), _) => return Err(classify_raw(head, segment, &capture)),
                (Segment::Tokens(_, _), _) => {
                    return err(format!(
                        "{CONTEXT}: unrecognized layer segment {:?} in {inchi:?}",
                        segment.text(&capture)
                    ));
                }
            }
        }
        Ok(layers)
    })
}

/// One segment's shape: the single-key capture (`{c_seg: ...}`) names
/// the layer alphabet; the unshaped fallback carries the raw text.
fn segment_of<'a>(
    capture: &crate::parg::Capture<'a>,
    seg: &parsanol::portable::ast::AstNode,
) -> Segment<'a> {
    let mut inner = seg.clone();
    if let Some((name, value)) = capture.unwrap_single(&inner) {
        if is_shape(&name) {
            return Segment::Tokens(leak_kind(&name), value);
        }
        inner = value;
    }
    if let Some((name, value)) = capture.find_shape(&inner, 0) {
        return Segment::Tokens(leak_kind(&name), value);
    }
    Segment::Raw(capture.text(seg))
}

/// Whether a capture name names a layer shape (the grammar's fixed
/// set) or the raw fallback.
fn is_shape(name: &str) -> bool {
    name.ends_with("_seg") || name == "raw"
}

/// The shape names are the fixed grammar set.
fn leak_kind(name: &str) -> &'static str {
    match name {
        "formula_seg" => "formula_seg",
        "c_seg" => "c_seg",
        "exh_seg" => "exh_seg",
        "h_seg" => "h_seg",
        "q_seg" => "q_seg",
        "p_seg" => "p_seg",
        "i_seg" => "i_seg",
        "b_seg" => "b_seg",
        "t_seg" => "t_seg",
        "m_seg" => "m_seg",
        "s_seg" => "s_seg",
        "f_seg" => "f_seg",
        "raw" => "raw",
        _ => "raw",
    }
}

/// Formula layer → heavy element list (canonical numbering) plus the
/// formula H count. The reference numbers heavy atoms only, in the
/// formula's Hill order, ignoring H entirely (ichiread.c:10129-10169);
/// an H-only formula is the single-atom bridge case (ichiread.c:10171).
fn parse_formula(
    segment: &Segment,
    capture: &crate::parg::Capture,
    layers: &mut Layers,
) -> Result<()> {
    let Segment::Tokens("formula_seg", node) = segment else {
        let segment_text = segment.text(capture);
        if segment_text.contains('.') {
            return err(format!(
                "{CONTEXT}: multi-component formula {segment_text:?} is out of the reverse slice"
            ));
        }
        return err(format!(
            "{CONTEXT}: malformed formula layer {segment_text:?}"
        ));
    };
    let segment_text = segment.text(capture);
    let mut hydrogens = 0u32;
    let Some(elements) = capture.deep_child(node, "elements") else {
        return Ok(());
    };
    for unit in capture.reps(&elements, "element") {
        let upper = capture
            .deep_child(&unit, "upper")
            .map(|n| capture.text(&n))
            .unwrap_or("");
        let lower = capture
            .deep_child(&unit, "lower")
            .map(|n| capture.text(&n))
            .unwrap_or("");
        let symbol = format!("{upper}{lower}");
        let count = capture
            .deep_child(&unit, "cnt")
            .map(|n| capture.text(&n))
            .unwrap_or("1")
            .parse()
            .map_err(|_| {
                crate::error::Error::new(format!(
                    "{CONTEXT}: malformed count in formula {segment_text:?}"
                ))
            })?;
        if count == 0 {
            return err(format!("{CONTEXT}: zero count in formula {segment_text:?}"));
        }
        if symbol == "H" {
            hydrogens += count;
        } else {
            if standard_mass(&symbol).is_none() {
                return err(format!(
                    "{CONTEXT}: element {symbol:?} is outside the reverse slice's table"
                ));
            }
            for _ in 0..count {
                layers.elements.push(symbol.clone());
            }
        }
    }
    layers.formula_hydrogens = hydrogens;
    if layers.elements.is_empty() && hydrogens > 0 {
        // H-only formula: the hydrogen becomes atom 1 (the reference's
        // EL_NUMBER_H single-atom fill).
        layers.elements.push("H".to_string());
    }
    Ok(())
}

/// /c layer → undirected bonds. The reference's stack walk
/// (ichiread.c:9502-9617): the first number seeds the chain; `-`
/// chains from the current atom; `(` opens a branch off it whose first
/// number bonds back to the opener; `,` bonds another branch member to
/// the same opener; `)` pops one level, bonds the next number to the
/// popped base and continues the chain from that number.
fn parse_connections(
    node: parsanol::portable::ast::AstNode,
    capture: &crate::parg::Capture,
    layers: &mut Layers,
) -> Result<()> {
    let segment = capture.text(&node);
    let mut stack: Vec<usize> = Vec::new();
    #[derive(Debug, PartialEq, Clone, Copy)]
    enum State {
        Start,
        Number,
        Open,
        Close,
        Comma,
        Dash,
    }
    let mut state = State::Start;
    let mut highest = 0usize;
    let atom = |node: &parsanol::portable::ast::AstNode| -> Result<usize> {
        capture.text(node).parse().map_err(|_| {
            crate::error::Error::new(format!("{CONTEXT}: bad atom number in /c {segment:?}"))
        })
    };
    let first = capture.deep_child(&node, "first");
    let pairs = capture
        .deep_child(&node, "pairs")
        .map(|pairs| capture.iterations(&pairs))
        .unwrap_or_default();
    // (the walk below drives over the token stream)
    let mut tokens: Vec<(Option<char>, usize)> = Vec::new();
    if let Some(first) = first {
        tokens.push((None, atom(&first)?));
    }
    for unit in &pairs {
        let sep = capture
            .deep_child(unit, "sep")
            .map(|n| capture.text(&n))
            .unwrap_or("")
            .as_bytes()
            .first()
            .copied()
            .map(|b| b as char);
        let num = capture.deep_child(unit, "num").ok_or_else(|| {
            crate::error::Error::new(format!("{CONTEXT}: bad atom number in /c {segment:?}"))
        })?;
        tokens.push((sep, atom(&num)?));
    }
    for (separator, atom) in tokens {
        // The separator transitions the branch state; the paired
        // number then lands per that state (the reference's char walk
        // processes each character in the same pass).
        if let Some(sep) = separator {
            if state != State::Number {
                return err(format!("{CONTEXT}: misplaced separator in /c {segment:?}"));
            }
            state = match sep {
                '(' => State::Open,
                ')' => State::Close,
                ',' => State::Comma,
                _ => State::Dash,
            };
        }
        if atom == 0 || atom > layers.elements.len() + 1 {
            return err(format!(
                "{CONTEXT}: /c atom {atom} out of range 1..={} in {segment:?}",
                layers.elements.len()
            ));
        }
        highest = highest.max(atom);
        match state {
            State::Start => {
                stack.push(atom);
                state = State::Number;
            }
            State::Open => {
                let base = *stack.last().ok_or_else(|| {
                    crate::error::Error::new(format!(
                        "{CONTEXT}: branch without base in /c {segment:?}"
                    ))
                })?;
                layers.bonds.push((base - 1, atom - 1));
                stack.push(atom);
                state = State::Number;
            }
            State::Close => {
                if stack.len() < 2 {
                    return err(format!("{CONTEXT}: unbalanced ')' in /c {segment:?}"));
                }
                stack.pop();
                let base = *stack.last().ok_or_else(|| {
                    crate::error::Error::new(format!(
                        "{CONTEXT}: pop without base in /c {segment:?}"
                    ))
                })?;
                layers.bonds.push((base - 1, atom - 1));
                *stack.last_mut().expect("depth") = atom;
                state = State::Number;
            }
            State::Comma => {
                if stack.len() < 2 {
                    return err(format!("{CONTEXT}: ',' outside a branch in /c {segment:?}"));
                }
                let base = stack[stack.len() - 2];
                layers.bonds.push((base - 1, atom - 1));
                *stack.last_mut().expect("depth") = atom;
                state = State::Number;
            }
            State::Dash => {
                let base = *stack.last().ok_or_else(|| {
                    crate::error::Error::new(format!(
                        "{CONTEXT}: chain without base in /c {segment:?}"
                    ))
                })?;
                layers.bonds.push((base - 1, atom - 1));
                *stack.last_mut().expect("depth") = atom;
                state = State::Number;
            }
            State::Number => {
                return err(format!(
                    "{CONTEXT}: adjacent atom numbers in /c {segment:?}"
                ));
            }
        }
    }
    if highest > layers.elements.len() {
        // Bridging hydrogens: atoms the /c layer numbers beyond the
        // formula's heavy count are hydrogen (ichiread.c:9412-9433).
        while layers.elements.len() < highest {
            layers.elements.push("H".to_string());
        }
    }
    // Duplicate bonds are the reference's syntax error
    // (FIX_GAF_2020_25726: "same nbr twice").
    let mut seen = std::collections::BTreeSet::new();
    for &(from, to) in &layers.bonds {
        let key = (from.min(to), from.max(to));
        if !seen.insert(key) {
            return err(format!(
                "{CONTEXT}: duplicate bond {from}-{to} in /c {segment:?}"
            ));
        }
    }
    Ok(())
}

/// /h layer → fixed per-atom H counts and mobile groups. The immobile
/// prefix lists `<atoms>H<count>` tokens (ranges allowed); everything
/// from the first `(` is the `(H<count>,atoms...)` group sequence
/// (ichiread.c:8568-8641 immobile, 8848-8990 groups).
fn parse_hydrogen(
    node: parsanol::portable::ast::AstNode,
    capture: &crate::parg::Capture,
    layers: &mut Layers,
) -> Result<()> {
    let segment = capture.text(&node);
    let n = layers.elements.len();
    layers.fixed_h = vec![0; n];

    // The immobile tokens: the first, then its comma-joined rest.
    // Each token's atom list is itself comma-joined (the reference's
    // list items, each a number with an optional range).
    let mut tokens: Vec<parsanol::portable::ast::AstNode> = Vec::new();
    if let Some(token) = capture.deep_child(&node, "token") {
        tokens.push(token);
    }
    if let Some(rest) = capture.deep_child(&node, "rest") {
        tokens.extend(capture.reps(&rest, "token"));
    }
    let mut placed: Vec<usize> = Vec::new();
    for token in &tokens {
        let marker = capture
            .deep_child(token, "marker")
            .map(|n| capture.text(&n))
            .unwrap_or("H")
            .as_bytes()
            .first()
            .copied()
            .unwrap_or(b'H');
        if marker == b'h' {
            return err(format!(
                "{CONTEXT}: negative /h counts are FixedH-layer territory: {segment:?}"
            ));
        }
        let count: u32 = capture
            .deep_child(token, "cnt")
            .map(|n| capture.text(&n))
            .unwrap_or("1")
            .parse()
            .map_err(|_| {
                crate::error::Error::new(format!("{CONTEXT}: bad H count in /h {segment:?}"))
            })?;
        if count > i32::MAX as u32 {
            return err(format!("{CONTEXT}: absurd H count in /h {segment:?}"));
        }
        // The atom list: a leading number, then ,/- joined numbers —
        // a '-' ends the current item with a range top, a ',' closes
        // the item and opens the next (the reference's atom list).
        let Some(h_list) = capture.deep_child(token, "list") else {
            continue;
        };
        let Some(first_node) = capture.deep_child(&h_list, "first") else {
            continue;
        };
        let first: usize = capture.text(&first_node).parse().map_err(|_| {
            crate::error::Error::new(format!("{CONTEXT}: bad atom in /h {segment:?}"))
        })?;
        let mut items: Vec<(usize, Option<usize>)> = vec![(first, None)];
        let Some(pairs) = capture.deep_child(&h_list, "pairs") else {
            continue;
        };
        for unit in capture.iterations(&pairs) {
            let sep = capture
                .deep_child(&unit, "sep")
                .map(|n| capture.text(&n))
                .unwrap_or("")
                .as_bytes()
                .first()
                .copied()
                .unwrap_or(b',');
            let num: usize = capture
                .deep_child(&unit, "num")
                .map(|n| capture.text(&n))
                .unwrap_or("")
                .parse()
                .map_err(|_| {
                    crate::error::Error::new(format!("{CONTEXT}: bad atom in /h {segment:?}"))
                })?;
            match sep {
                b'-' => {
                    let last = items.last_mut().expect("seeded");
                    last.1 = Some(num);
                }
                _ => items.push((num, None)),
            }
        }
        for (first, last) in items {
            let last = last.unwrap_or(first);
            if first == 0 || last < first || last > n {
                return err(format!(
                    "{CONTEXT}: /h atom range {first}-{last} out of 1..{n} in {segment:?}"
                ));
            }
            for atom in first..=last {
                layers.fixed_h[atom - 1] = count;
                placed.push(atom);
            }
        }
    }

    // The mobile groups: "(H<count>,a,b,...)".
    let groups = capture
        .deep_child(&node, "h_groups")
        .map(|g| capture.reps(&g, "h_group"))
        .unwrap_or_default();
    for group in groups {
        let hydrogens: u32 = capture
            .deep_child(&group, "hcnt")
            .map(|n| capture.text(&n))
            .unwrap_or("1")
            .parse()
            .map_err(|_| {
                crate::error::Error::new(format!("{CONTEXT}: bad group H count in /h {segment:?}"))
            })?;
        if capture.deep_child(&group, "minus").is_some() {
            return err(format!(
                "{CONTEXT}: minus-in-group is FixedH territory: {segment:?}"
            ));
        }
        let Some(endpoints) = capture.deep_child(&group, "h_endpoints") else {
            return err(format!(
                "{CONTEXT}: expected endpoint atom in /h {segment:?}"
            ));
        };
        let mut atoms: Vec<usize> = Vec::new();
        let first: usize = capture
            .deep_child(&endpoints, "first")
            .map(|n| capture.text(&n))
            .unwrap_or("")
            .parse()
            .map_err(|_| {
                crate::error::Error::new(format!("{CONTEXT}: bad endpoint in /h {segment:?}"))
            })?;
        atoms.push(first);
        if let Some(rest) = capture.deep_child(&endpoints, "rest") {
            for unit in capture.reps(&rest, "more") {
                let atom: usize = capture.text(&unit).parse().map_err(|_| {
                    crate::error::Error::new(format!("{CONTEXT}: bad endpoint in /h {segment:?}"))
                })?;
                atoms.push(atom);
            }
        }
        for atom in &atoms {
            if *atom == 0 || *atom > n {
                return err(format!(
                    "{CONTEXT}: endpoint {atom} out of 1..{n} in /h {segment:?}"
                ));
            }
        }
        layers.groups.push(MobileGroup {
            hydrogens,
            endpoints: atoms.into_iter().map(|a| a - 1).collect(),
        });
    }
    Ok(())
}

/// /q layer → component total charge (ichiread.c:8096-8130).
fn parse_charge(
    node: parsanol::portable::ast::AstNode,
    capture: &crate::parg::Capture,
    layers: &mut Layers,
) -> Result<()> {
    let segment = capture.text(&node);
    layers.charge = signed_pair(node, capture, segment)?;
    Ok(())
}

/// /p layer → proton shift (ichiread.c:7450-7465: a single ±N).
fn parse_protons(
    node: parsanol::portable::ast::AstNode,
    capture: &crate::parg::Capture,
    layers: &mut Layers,
) -> Result<()> {
    let segment = capture.text(&node);
    let value = signed_pair(node, capture, segment)?;
    if value == 0 {
        return err(format!("{CONTEXT}: /p 0 is not a valid proton shift"));
    }
    layers.protons = value;
    Ok(())
}

/// The sign/magnitude pair both /q and /p carry.
fn signed_pair(
    node: parsanol::portable::ast::AstNode,
    capture: &crate::parg::Capture,
    segment: &str,
) -> Result<i32> {
    let sign: i32 = match capture
        .deep_child(&node, "sign")
        .map(|n| capture.text(&n))
        .unwrap_or("")
        .as_bytes()
        .first()
    {
        Some(b'+') => 1,
        Some(b'-') => -1,
        _ => return err(format!("{CONTEXT}: expected +/- value in {segment:?}")),
    };
    let magnitude: i32 = capture
        .deep_child(&node, "digits")
        .map(|n| capture.text(&n))
        .unwrap_or("")
        .parse()
        .map_err(|_| {
            crate::error::Error::new(format!("{CONTEXT}: value out of range in {segment:?}"))
        })?;
    Ok(sign * magnitude)
}

/// /i layer → per-atom isotope entries (ichiread.c:6073-6177: entries
/// `atom[±delta][T[n]][D[n]][H[n]]`, comma separated). An empty body
/// records "no atom isotopes"; a following `h`-segment then carries
/// the exchangeable-H counts.
fn parse_isotope(
    node: parsanol::portable::ast::AstNode,
    capture: &crate::parg::Capture,
    layers: &mut Layers,
) -> Result<()> {
    let segment = capture.text(&node);
    if capture.deep_child(&node, "empty_form").is_some()
        && capture.deep_child(&node, "entries").is_none()
    {
        return Ok(());
    }
    let Some(entries) = capture.deep_child(&node, "entries") else {
        // The bare `_` and the truly empty body both read as "no atom
        // isotopes".
        return Ok(());
    };
    let mut entries_flat: Vec<parsanol::portable::ast::AstNode> = Vec::new();
    if let Some(entry) = capture.deep_child(&entries, "entry") {
        entries_flat.push(entry);
    }
    if let Some(rest) = capture.deep_child(&entries, "rest") {
        entries_flat.extend(capture.reps(&rest, "entry"));
    }
    for unit in entries_flat.iter() {
        // A trailing comma yields no optional entry node: the
        // reference's split walks into the empty token and demands an
        // atom number.
        let entry = unit;
        let atom: usize = capture
            .deep_child(entry, "atom")
            .map(|n| capture.text(&n))
            .unwrap_or("")
            .parse()
            .map_err(|_| {
                crate::error::Error::new(format!("{CONTEXT}: bad atom in /i {segment:?}"))
            })?;
        if atom == 0 || atom > layers.elements.len() {
            return err(format!(
                "{CONTEXT}: /i atom {atom} out of 1..{} in {segment:?}",
                layers.elements.len()
            ));
        }
        let mut iso = IsoEntry {
            atom: atom - 1,
            ..Default::default()
        };
        if let Some(delta) = capture.deep_child(entry, "delta") {
            let sign: i32 = match capture
                .deep_child(&delta, "sign")
                .map(|n| capture.text(&n))
                .unwrap_or("")
                .as_bytes()
                .first()
            {
                Some(b'+') => 1,
                _ => -1,
            };
            let magnitude: i32 = capture
                .deep_child(&delta, "digits")
                .map(|n| capture.text(&n))
                .unwrap_or("")
                .parse()
                .map_err(|_| {
                    crate::error::Error::new(format!("{CONTEXT}: bad delta in /i {segment:?}"))
                })?;
            iso.delta = Some(sign * magnitude);
        }
        if let Some(markers) = capture.deep_child(entry, "markers") {
            for unit in capture.iter_items(&markers, "mark") {
                let Some(marker) = capture.deep_child(&unit, "mark") else {
                    continue;
                };
                let count: u32 = capture
                    .deep_child(&marker, "cnt")
                    .map(|n| capture.text(&n))
                    .unwrap_or("1")
                    .parse()
                    .map_err(|_| {
                        crate::error::Error::new(format!(
                            "{CONTEXT}: bad isotope count in /i {segment:?}"
                        ))
                    })?;
                match capture
                    .deep_child(&marker, "marker")
                    .map(|n| capture.text(&n))
                    .unwrap_or("")
                    .as_bytes()
                    .first()
                {
                    Some(b'T') => iso.tritiums += count,
                    _ => iso.deuteriums += count,
                }
            }
        }
        if iso.delta.is_none() && iso.deuteriums == 0 && iso.tritiums == 0 {
            return err(format!("{CONTEXT}: empty /i entry in {segment:?}"));
        }
        layers.isotopes.push(iso);
    }
    Ok(())
}

/// The exchangeable-H record after an (empty) /i: `hT2D1`-style
/// counts of exchanged hydrogens (ichiread.c:5589-5609).
fn parse_exchanged_hydrogen(
    node: parsanol::portable::ast::AstNode,
    capture: &crate::parg::Capture,
    layers: &mut Layers,
) -> Result<()> {
    let segment = capture.text(&node);
    let mut deuteriums = 0u32;
    let mut tritiums = 0u32;
    let marks = capture
        .deep_child(&node, "exh")
        .map(|exh| capture.reps(&exh, "mark"))
        .unwrap_or_default();
    for mark in marks {
        let count: u32 = capture
            .deep_child(&mark, "cnt")
            .map(|n| capture.text(&n))
            .unwrap_or("1")
            .parse()
            .map_err(|_| {
                crate::error::Error::new(format!("{CONTEXT}: bad count in {segment:?}"))
            })?;
        match capture
            .deep_child(&mark, "marker")
            .map(|n| capture.text(&n))
            .unwrap_or("")
            .as_bytes()
            .first()
        {
            Some(b'T') => tritiums += count,
            _ => deuteriums += count,
        }
    }
    layers.exchanged = (deuteriums, tritiums);
    Ok(())
}

/// The parity marks the stereo layers speak (ichiread.c's
/// parity_type): `-` odd, `+` even, `u`/`?` unknown/undefined.
fn is_parity_mark(byte: u8) -> bool {
    matches!(byte, b'-' | b'+' | b'u' | b'?')
}

/// /t layer → stereocenter entries `at1p,at2p,...` (ParseSegmentSp3 +
/// SegmentSp3StoreStereoCenters: strictly ascending canonical atoms,
/// one parity mark each).
fn parse_stereo_centers(
    node: parsanol::portable::ast::AstNode,
    capture: &crate::parg::Capture,
    layers: &mut Layers,
) -> Result<()> {
    let segment = capture.text(&node);
    let n = layers.elements.len();
    let mut entries: Vec<parsanol::portable::ast::AstNode> = Vec::new();
    if let Some(entry) = capture.deep_child(&node, "entry") {
        entries.push(entry);
    }
    if let Some(rest) = capture.deep_child(&node, "rest") {
        entries.extend(capture.reps(&rest, "entry"));
    }
    if entries.is_empty() {
        return err(format!("{CONTEXT}: empty /t layer in {segment:?}"));
    }
    for entry in entries {
        let atom: usize = capture
            .deep_child(&entry, "atom")
            .map(|n| capture.text(&n))
            .unwrap_or("")
            .parse()
            .map_err(|_| {
                crate::error::Error::new(format!("{CONTEXT}: bad atom number in /t {segment:?}"))
            })?;
        if atom == 0 || atom > n {
            return err(format!(
                "{CONTEXT}: /t atom {atom} out of 1..{n} in {segment:?}"
            ));
        }
        let mark = capture
            .deep_child(&entry, "mark")
            .map(|n| capture.text(&n))
            .unwrap_or("")
            .as_bytes()
            .first()
            .copied()
            .unwrap_or(b' ');
        if !is_parity_mark(mark) {
            return err(format!(
                "{CONTEXT}: unknown parity mark {:?} in /t {segment:?}",
                mark as char
            ));
        }
        if let Some(previous) = layers.stereo_centers.last() {
            if previous.atom >= atom - 1 {
                return err(format!(
                    "{CONTEXT}: /t atoms not strictly ascending in {segment:?}"
                ));
            }
        }
        layers.stereo_centers.push(StereoCenter {
            atom: atom - 1,
            mark: mark as char,
        });
    }
    Ok(())
}

/// /m layer → the inversion digit: `0` even (nCompInv2Abs = +1), `1`
/// odd (nCompInv2Abs = −1) — ParseSegmentSp3m's single-component form.
fn parse_inversion(
    node: parsanol::portable::ast::AstNode,
    capture: &crate::parg::Capture,
    layers: &mut Layers,
) -> Result<()> {
    let digit = capture
        .deep_child(&node, "digit")
        .map(|n| capture.text(&n))
        .unwrap_or("");
    match digit {
        "0" => layers.inversion = Some(0),
        "1" => layers.inversion = Some(1),
        _ => {
            return err(format!(
                "{CONTEXT}: unsupported /m layer {:?} (per-component dots and other forms are out of the reverse slice)",
                capture.text(&node)
            ));
        }
    }
    Ok(())
}

/// /s layer → the stereo-type digit (ParseSegmentSp3s: 1 absolute,
/// 2 relative, 3 racemic). Only the absolute type reconstructs — the
/// engine's standard pipeline speaks no other.
fn parse_stereo_type(
    node: parsanol::portable::ast::AstNode,
    capture: &crate::parg::Capture,
    layers: &mut Layers,
) -> Result<()> {
    let digit = capture
        .deep_child(&node, "digit")
        .map(|n| capture.text(&n))
        .unwrap_or("");
    match digit {
        "1" => layers.stereo_type = Some(1),
        "2" | "3" => {
            return err(format!(
                "{CONTEXT}: relative/racemic {:?} is out of the reverse slice (the standard pipeline emits /s1 only)",
                capture.text(&node)
            ));
        }
        _ => {
            return err(format!(
                "{CONTEXT}: unsupported /s layer {:?}",
                capture.text(&node)
            ));
        }
    }
    Ok(())
}

/// /b layer → double-bond stereo entries `atHi-atLo p` (ParseSegmentSp2:
/// the high canonical number first, hi > lo, pairs strictly ascending,
/// one parity mark each).
fn parse_stereo_bonds(
    node: parsanol::portable::ast::AstNode,
    capture: &crate::parg::Capture,
    layers: &mut Layers,
) -> Result<()> {
    let segment = capture.text(&node);
    let n = layers.elements.len();
    let mut entries: Vec<parsanol::portable::ast::AstNode> = Vec::new();
    if let Some(entry) = capture.deep_child(&node, "entry") {
        entries.push(entry);
    }
    if let Some(rest) = capture.deep_child(&node, "rest") {
        entries.extend(capture.reps(&rest, "entry"));
    }
    if entries.is_empty() {
        return err(format!("{CONTEXT}: empty /b layer in {segment:?}"));
    }
    for entry in entries {
        let high: usize = capture
            .deep_child(&entry, "hi")
            .map(|n| capture.text(&n))
            .unwrap_or("")
            .parse()
            .map_err(|_| {
                crate::error::Error::new(format!("{CONTEXT}: bad atom number in /b {segment:?}"))
            })?;
        let low: usize = capture
            .deep_child(&entry, "lo")
            .map(|n| capture.text(&n))
            .unwrap_or("")
            .parse()
            .map_err(|_| {
                crate::error::Error::new(format!("{CONTEXT}: bad atom number in /b {segment:?}"))
            })?;
        let mark = capture
            .deep_child(&entry, "mark")
            .map(|n| capture.text(&n))
            .unwrap_or("")
            .as_bytes()
            .first()
            .copied()
            .unwrap_or(b' ');
        if !is_parity_mark(mark) {
            return err(format!(
                "{CONTEXT}: unknown parity mark {:?} in /b {segment:?}",
                mark as char
            ));
        }
        if high <= low || low == 0 || high > n {
            return err(format!(
                "{CONTEXT}: /b pair {high}-{low} out of range or unordered (hi > lo, 1..{n}) in {segment:?}"
            ));
        }
        if let Some(previous) = layers.stereo_bonds.last() {
            if (previous.high, previous.low) >= (high - 1, low - 1) {
                return err(format!(
                    "{CONTEXT}: /b pairs not strictly ascending in {segment:?}"
                ));
            }
        }
        layers.stereo_bonds.push(StereoBond {
            high: high - 1,
            low: low - 1,
            mark: mark as char,
        });
    }
    Ok(())
}

/// A single atom's reconstruction state during assembly.
#[derive(Debug, Clone)]
struct AtomState {
    element: String,
    charge: i32,
    hydrogens: u32,
}

impl AtomState {
    fn allowed(&self) -> Result<Vec<f64>> {
        charged_valences(&self.element, self.charge).ok_or_else(|| {
            crate::error::Error::new(format!(
                "{CONTEXT}: no valence set for {self:?} (element outside the reverse slice)"
            ))
        })
    }

    /// Whether the atom's current state (the caller's probe already
    /// carries any added hydrogen) is an admitted valence.
    fn can_absorb(&self, sum: f64) -> bool {
        match self.allowed() {
            Ok(range) => valence_admits(&range, sum + self.hydrogens as f64),
            Err(_) => false,
        }
    }

    /// Whether one more bond order can still reach an admitted
    /// valence — intermediate steps may pass through unadmitted
    /// states (neutral N walks 3 → 4 → 5 to reach nitrate's N(V));
    /// the final admits-check in `kekulize` disciplines the result.
    fn can_take_order(&self, sum: f64) -> bool {
        match self.allowed() {
            Ok(range) => {
                let used = sum + self.hydrogens as f64;
                *range.last().expect("non-empty set") >= used + 1.0 - 1e-6
            }
            Err(_) => false,
        }
    }
}

/// Assembles the structure from the parsed layers: fixed H, mobile-H
/// placement, the /p proton shift, /q charge placement, isotopes, and
/// the Kekulé assignment over the /c skeleton.
fn reconstruct(layers: Layers) -> Result<Structure> {
    let mut layers = layers;
    let n = layers.elements.len();
    if n == 0 {
        return err(format!("{CONTEXT}: identifier has no atoms"));
    }
    // The stereo targets, captured before the /p pass consumes the
    // mobile groups.
    let has_stereo = layers.has_stereo();
    let stereo_centers = std::mem::take(&mut layers.stereo_centers);
    let stereo_bond_targets = std::mem::take(&mut layers.stereo_bonds);
    let inversion = layers.inversion;
    let stereo_type = layers.stereo_type;
    let mut atoms: Vec<AtomState> = layers
        .elements
        .iter()
        .map(|element| AtomState {
            element: element.clone(),
            charge: 0,
            hydrogens: 0,
        })
        .collect();
    for (index, count) in layers.fixed_h.iter().enumerate() {
        atoms[index].hydrogens = *count;
    }

    // The /p proton shift: protons leave (p<0) from the mobile pools
    // first, then from fixed-H heteroatoms; they arrive (p>0) on the
    // first atoms with valence room, spreading across carriers. Each
    // moved proton charges its site ±1 (the reference's
    // AddProtonAndIsoHBalanceToMobHStruct observable behavior).
    let mut groups = layers.groups;
    let mut depleted = vec![0usize; groups.len()];
    if layers.protons < 0 {
        for _ in 0..(-layers.protons) {
            // Removals rotate across the group's last endpoints (the
            // oracle's carbonate: -1 on each of the last two O).
            let pool = groups
                .iter_mut()
                .enumerate()
                .find(|(_, group)| group.hydrogens > 0);
            if let Some((group_index, group)) = pool {
                group.hydrogens -= 1;
                let taken = depleted[group_index];
                let site_index = group
                    .endpoints
                    .len()
                    .saturating_sub(1 + taken.min(group.endpoints.len() - 1));
                let site = group.endpoints[site_index];
                atoms[site].charge -= 1;
                depleted[group_index] = taken + 1;
            } else {
                let site = atoms
                    .iter()
                    .position(|atom| atom.hydrogens > 0)
                    .ok_or_else(|| {
                        crate::error::Error::new(format!(
                            "{CONTEXT}: /p{} has no proton to remove",
                            layers.protons
                        ))
                    })?;
                atoms[site].hydrogens -= 1;
                atoms[site].charge -= 1;
            }
        }
    } else if layers.protons > 0 {
        for _ in 0..layers.protons {
            let bond_sums = bond_sums_of(&layers.bonds, n);
            let mut candidates: Vec<usize> = Vec::new();
            for group in &groups {
                for &endpoint in &group.endpoints {
                    if !candidates.contains(&endpoint) {
                        candidates.push(endpoint);
                    }
                }
            }
            for index in 0..n {
                if !candidates.contains(&index) {
                    candidates.push(index);
                }
            }
            let site = candidates
                .into_iter()
                .filter(|&index| {
                    let mut probe = atoms[index].clone();
                    probe.hydrogens += 1;
                    probe.charge += 1;
                    probe.can_absorb(bond_sums[index])
                })
                .min_by_key(|&index| (atoms[index].hydrogens, index));
            let site = site.ok_or_else(|| {
                crate::error::Error::new(format!(
                    "{CONTEXT}: /p+{} has no atom with valence room",
                    layers.protons
                ))
            })?;
            atoms[site].hydrogens += 1;
            atoms[site].charge += 1;
        }
    }

    // The /q charge rides the first atom whose charged assignment is
    // valence-feasible (the reference's charge-point choice: nitrate's
    // first O, the quaternary N) — charges spread across uncharged
    // atoms first, one unit per step, feasibility proven by an actual
    // Kekulé attempt.
    let mut charge_left = layers.charge;
    if charge_left != 0 {
        let step = if charge_left > 0 { 1 } else { -1 };
        while charge_left != 0 {
            let mut placed = false;
            for prefer_uncharged in [true, false] {
                for index in 0..n {
                    if prefer_uncharged && atoms[index].charge != 0 {
                        continue;
                    }
                    let mut probe = atoms[index].clone();
                    probe.charge += step;
                    if charged_valences(&probe.element, probe.charge).is_none() {
                        continue;
                    }
                    let mut trial = atoms.clone();
                    trial[index].charge += step;
                    if kekulize(&layers.bonds, &trial).is_ok() {
                        atoms[index].charge += step;
                        charge_left -= step;
                        placed = true;
                        break;
                    }
                }
                if placed {
                    break;
                }
            }
            if !placed {
                return err(format!(
                    "{CONTEXT}: /q{} has no atom whose charge yields a valence-feasible assignment",
                    layers.charge
                ));
            }
        }
    }

    // Mobile-H placement: the pool spreads across the group's
    // endpoints round-robin, each endpoint taking hydrogens up to its
    // capacity — the smallest admitted valence minus its bond orders
    // (the BNS's observable hydroxylation pattern: hydroxyls take one
    // H, amide nitrogens two).
    let bond_sums = bond_sums_of(&layers.bonds, n);
    for group in &groups {
        let mut pool = group.hydrogens;
        let mut capacity = vec![0u32; group.endpoints.len()];
        for (slot, &endpoint) in group.endpoints.iter().enumerate() {
            let range = atoms[endpoint].allowed()?;
            let bonds = bond_sums[endpoint];
            // Smallest admitted count c >= 0 with bonds + c admitted.
            let mut c = 0u32;
            while c < 8 && !valence_admits(&range, bonds + f64::from(c)) {
                c += 1;
            }
            capacity[slot] = if valence_admits(&range, bonds + f64::from(c)) {
                c
            } else {
                0
            };
        }
        loop {
            let mut placed = false;
            for (slot, &endpoint) in group.endpoints.iter().enumerate() {
                if pool == 0 {
                    break;
                }
                if atoms[endpoint].hydrogens < capacity[slot] {
                    atoms[endpoint].hydrogens += 1;
                    pool -= 1;
                    placed = true;
                }
            }
            if pool == 0 {
                break;
            }
            if !placed {
                return err(format!(
                    "{CONTEXT}: mobile group has {} H left with no endpoint room",
                    pool
                ));
            }
        }
    }

    // Isotopes: atom-numbered mass deltas become absolute mass
    // numbers; entry D/T counts and the exchangeable-H record fold
    // onto H-bearing carriers in canonical order (the /h layer is
    // isotope-blind, so the counts ride the plain hydrogens).
    let mut isotopic_h: std::collections::BTreeMap<usize, (u32, u32)> = Default::default();
    let exchange = layers.exchanged;
    for entry in &layers.isotopes {
        let atom = &atoms[entry.atom];
        if let Some(delta) = entry.delta {
            let base = standard_mass(&atom.element).ok_or_else(|| {
                crate::error::Error::new(format!(
                    "{CONTEXT}: no standard mass for element {:?}",
                    atom.element
                ))
            })?;
            let mass = base as i32 + delta;
            if mass <= 0 {
                return err(format!(
                    "{CONTEXT}: isotope delta {} leaves a non-positive mass",
                    delta
                ));
            }
        }
        if entry.deuteriums > 0 || entry.tritiums > 0 {
            fold_isotopic_h(
                &mut atoms,
                &mut isotopic_h,
                entry.atom,
                entry.deuteriums,
                entry.tritiums,
            )?;
        }
    }
    if exchange.0 > 0 || exchange.1 > 0 {
        let mut remaining_d = exchange.0;
        let mut remaining_t = exchange.1;
        for index in 0..n {
            if remaining_d > 0 && atoms[index].hydrogens > 0 {
                let d = remaining_d.min(atoms[index].hydrogens);
                fold_isotopic_h(&mut atoms, &mut isotopic_h, index, d, 0)?;
                remaining_d -= d;
            }
            if remaining_t > 0 && atoms[index].hydrogens > 0 {
                let t = remaining_t.min(atoms[index].hydrogens);
                fold_isotopic_h(&mut atoms, &mut isotopic_h, index, 0, t)?;
                remaining_t -= t;
            }
        }
        if remaining_d > 0 || remaining_t > 0 {
            return err(format!(
                "{CONTEXT}: exchangeable H left over ({} D, {} T) with no carriers",
                remaining_d, remaining_t
            ));
        }
    }

    // Bond orders: single everywhere, then raise orders while any
    // atom sits under its charged valence — matching the deficient
    // atoms pairwise over existing bonds (the observable Kekulé
    // rule), one raise at a time. When the neutral assignment is
    // infeasible and the identifier carries no charge layers, the
    // reference's internal-salt read applies: one charge pair (+1 on
    // the over-bonded heteroatom, −1 on an acceptor) restores
    // feasibility (N-methylisatogen's N⁺/O⁻, the betaines).
    let orders = match kekulize(&layers.bonds, &atoms) {
        Ok(orders) => orders,
        Err(neutral_error) => {
            let neutral = atoms.iter().all(|atom| atom.charge == 0);
            if !neutral {
                return Err(neutral_error);
            }
            let repaired = zwitterion_pair(&layers.bonds, &atoms).ok_or_else(|| {
                crate::error::Error::new(format!(
                    "{CONTEXT}: no valence-feasible bond assignment exists for the /c skeleton"
                ))
            })?;
            atoms = repaired;
            kekulize(&layers.bonds, &atoms)?
        }
    };

    // Formula consistency: the placed hydrogens (plus D/T) must
    // account for the formula's H count. The reference tolerates the
    // bridging-H slack, so only a deficit errors.
    // The formula layer counts the pre-/p formula: placed = formula + p.
    // The placed hydrogens already include the isotopic ones (the /h
    // layer is isotope-blind; the fold keeps h_count the full count).
    let placed_h: u32 = atoms.iter().map(|a| a.hydrogens).sum::<u32>();
    let expected = layers.formula_hydrogens as i64 + layers.protons as i64;
    if placed_h as i64 != expected {
        return err(format!(
            "{CONTEXT}: placed {} H but formula layer claims {} (+/p {})",
            placed_h, layers.formula_hydrogens, layers.protons
        ));
    }

    let records = atoms
        .into_iter()
        .enumerate()
        .map(|(index, atom)| {
            let isotope = layers
                .isotopes
                .iter()
                .find(|entry| entry.atom == index && entry.delta.is_some())
                .and_then(|entry| {
                    standard_mass(&layers.elements[index])
                        .map(|base| (base as i32 + entry.delta.unwrap()) as u16)
                })
                .unwrap_or(0);
            AtomRecord {
                element: atom.element,
                h_count: atom.hydrogens,
                charge: atom.charge,
                // Reverse reconstruction builds from the identifier's
                // own layers — no molfile valence code exists there.
                valence_code: 0,
                h_pinned: false,
                isotope,
            }
        })
        .collect();
    let bonds = layers
        .bonds
        .iter()
        .cloned()
        .zip(orders)
        .map(|((from, to), order)| (from, to, order))
        .collect();
    let carries_isotopes =
        !layers.isotopes.is_empty() || layers.exchanged != (0, 0) || !isotopic_h.is_empty();
    let mut structure = Structure {
        atoms: records,
        bonds,
        stereo_bonds: Default::default(),
        positions: Vec::new(),
        isotopic_h,
        folded_h: Vec::new(),
        protons_hard_moved: false,
        free_protons: 0,
        ride_marks: Vec::new(),
        taut_ext: Default::default(),
        fold_source: Vec::new(),
        chiral_flag: false,
        polymer: None,
        smiles_parities: Default::default(),
        bond_directions: Default::default(),
    };
    if has_stereo {
        synthesize_stereo(
            &mut structure,
            &stereo_centers,
            &stereo_bond_targets,
            inversion,
            stereo_type,
            carries_isotopes,
        )?;
    }
    Ok(structure)
}

/// The stereo segments the engine's forward would perceive from
/// `structure` — the exact functions the standard-pipeline layers run
/// ([`crate::layers::stereo`] under default emission), so synthesis
/// candidates are judged by the same code the gate's re-forward runs.
fn perceived_stereo(structure: &Structure) -> Vec<(char, String)> {
    let counts = crate::layers::standardization::adjusted_hydrogens(structure);
    let (adjacency, invariants) = crate::canonical::graph_of(structure);
    let mask = crate::canonical::tautomer::endpoint_mask(structure, &counts);
    let no_taut = crate::canonical::tautomer::without_mobile_h(&counts, &mask);
    let symmetry = crate::canonical::base_symmetry(&adjacency, &invariants);
    let groups = crate::canonical::main_canon_groups(structure, &counts);
    let ligand_symmetry =
        crate::canonical::canonical_ranks_and_symmetry(&adjacency, &invariants, &no_taut, &groups)
            .1;
    let ranks = crate::canonical::canonical_ranks(&adjacency, &invariants, &no_taut, &groups);
    let mut out = crate::canonical::bond_stereo::segments(
        structure,
        &counts,
        &ranks,
        &ligand_symmetry,
        crate::canonical::stereo::Emission::default(),
    );
    out.extend(crate::canonical::stereo::segments(
        structure,
        &counts,
        &ranks,
        &symmetry,
        &ligand_symmetry,
        crate::canonical::stereo::Emission::default(),
    ));
    out
}

/// The drawn layout the stereo synthesis reads: atom `i` at
/// `(i, i^2 / 8)` — parabola points are never three-collinear, so no
/// ligand-side product degenerates and every wedge lift lands
/// off-plane (the /8 keeps the molfile's 10-column coordinates in
/// range for large graphs).
fn synthesis_positions(atoms: usize) -> Vec<(f64, f64)> {
    (0..atoms)
        .map(|index| {
            let x = index as f64 + 1.0;
            (x, x * x / 8.0)
        })
        .collect()
}

/// Ranks the forward's stereo layer reads for this structure, with
/// the canonical-number → atom map the identifier's entries resolve
/// through. The reconstruction numbers its atoms by the identifier's
/// canonical order, but the engine's own canonicalization may pick a
/// different labeling of an automorphic molecule (tartaric acid's
/// symmetric halves): the /c text cannot see the swap, the stereo
/// layers can, so every target resolves through this map and the fit
/// is judged on the perceived text, never on indices.
fn synthesis_ranks(
    structure: &Structure,
) -> Result<(Vec<u32>, std::collections::BTreeMap<u32, usize>)> {
    let counts = crate::layers::standardization::adjusted_hydrogens(structure);
    let (adjacency, invariants) = crate::canonical::graph_of(structure);
    let mask = crate::canonical::tautomer::endpoint_mask(structure, &counts);
    let no_taut = crate::canonical::tautomer::without_mobile_h(&counts, &mask);
    let groups = crate::canonical::main_canon_groups(structure, &counts);
    let ranks = crate::canonical::canonical_ranks(&adjacency, &invariants, &no_taut, &groups);
    let mut atom_of: std::collections::BTreeMap<u32, usize> = Default::default();
    for (atom, &rank) in ranks.iter().enumerate() {
        if atom_of.insert(rank, atom).is_some() {
            return err(format!(
                "{CONTEXT}: the canonical ranks are not a permutation — stereo synthesis cannot resolve the identifier's numbering"
            ));
        }
    }
    Ok((ranks, atom_of))
}

/// Synthesizes the drawn stereo the engine's perception reads back
/// into the parsed /b /t /m /s layers: a parabola layout, per-target
/// ligand reflections for the double-bond signs, and per-center wedge
/// directions fitted against [`perceived_stereo`]. Every step is
/// verified by the forward's own functions; an unrealizable target is
/// a named error, never a guess.
#[allow(clippy::too_many_arguments)]
fn synthesize_stereo(
    structure: &mut Structure,
    centers: &[StereoCenter],
    bond_targets: &[StereoBond],
    inversion: Option<u32>,
    stereo_type: Option<u32>,
    carries_isotopes: bool,
) -> Result<()> {
    if carries_isotopes {
        return err(format!(
            "{CONTEXT}: stereo combined with the isotopic layers is out of the reverse slice"
        ));
    }
    if inversion.is_some() != stereo_type.is_some() {
        return err(format!(
            "{CONTEXT}: /m without /s (or the converse) is not a standard identifier shape"
        ));
    }
    let (ranks, atom_of) = synthesis_ranks(structure)?;

    // Drawn positions first — both the double-bond signs and the
    // wedge parities read them.
    structure.positions = synthesis_positions(structure.atoms.len());

    // /b: for each target in the layer's order, fit the sign. The
    // sign flips exactly when one reference ligand crosses the
    // double-bond line, so a single reflection per mismatched bond
    // suffices; a ligand shared between two targets would be caught
    // by the final verification.
    let mut bond_ends: Vec<(usize, usize)> = Vec::new();
    for target in bond_targets {
        let canonical = (target.high as u32 + 1, target.low as u32 + 1);
        let (Some(&high), Some(&low)) = (atom_of.get(&canonical.0), atom_of.get(&canonical.1))
        else {
            return err(format!(
                "{CONTEXT}: /b endpoint {}-{} names no atom of the reconstruction",
                canonical.0, canonical.1
            ));
        };
        let Some(bond_index) = structure.bonds.iter().position(|&(from, to, kind)| {
            kind == 2 && ((from == high && to == low) || (from == low && to == high))
        }) else {
            return err(format!(
                "{CONTEXT}: /b target {}-{} did not land on a reconstructed double bond",
                canonical.0, canonical.1
            ));
        };
        bond_ends.push((high, low));
        if target.mark == '?' || target.mark == 'u' {
            // The crossed serialization of an unknown parity: the
            // "either" code reads back as `?` in the perception.
            structure.stereo_bonds.insert(bond_index, 4);
            continue;
        }
        fit_bond_sign(
            structure,
            &ranks,
            high,
            low,
            canonical.0,
            canonical.1,
            target.mark,
        )?;
    }

    // /t: one wedge per center, direction fitted per center against
    // the perception (flipping a wedge's drawn side flips that
    // center's parity bit; one of the two directions always realizes
    // the target unless the geometry degenerated). The first defined
    // center's own mark is normalized `-` either way, so for it the
    // binding constraint is the /m digit.
    let first_defined = centers
        .iter()
        .position(|center| center.mark == '-' || center.mark == '+');
    let mut used_bonds: std::collections::BTreeSet<usize> =
        structure.stereo_bonds.keys().copied().collect();
    // Geometry a center's re-spread leaves alone: the /b targets' ends
    // and their ligands (the fitted signs read those directions), every
    // stereocenter, and whatever an earlier center's spread placed.
    let neighbors_of = |structure: &Structure, atom: usize| -> Vec<usize> {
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
    let mut locked: std::collections::BTreeSet<usize> = Default::default();
    for &(high, low) in &bond_ends {
        for end in [high, low] {
            locked.insert(end);
            locked.extend(neighbors_of(structure, end));
        }
    }
    for center in centers {
        if let Some(&atom) = atom_of.get(&(center.atom as u32 + 1)) {
            locked.insert(atom);
        }
    }
    for (index, center) in centers.iter().enumerate() {
        let Some(&atom) = atom_of.get(&(center.atom as u32 + 1)) else {
            return err(format!(
                "{CONTEXT}: /t center {} names no atom of the reconstruction",
                center.atom + 1
            ));
        };
        let heavy: Vec<usize> = neighbors_of(structure, atom)
            .into_iter()
            .filter(|&ligand| structure.atoms[ligand].element != "H")
            .collect();
        let Some(bond_index) = heavy.iter().position(|&ligand| {
            structure
                .bonds
                .iter()
                .enumerate()
                .any(|(position, &(from, to, _))| {
                    !used_bonds.contains(&position) && (from == atom && to == ligand || to == atom && from == ligand)
                })
                // A ligand the re-spread may move carries the wedge.
                && !locked.contains(&ligand)
        }).map(|slot| heavy[slot]).and_then(|ligand| {
            structure.bonds.iter().enumerate().position(|(position, &(from, to, _))| {
                !used_bonds.contains(&position) && (from == atom && to == ligand || to == atom && from == ligand)
            })
        }).or_else(|| {
            // The lifted ligand must be a heavy atom: the
            // reconstruction carries no explicit H to wedge.
            structure.bonds.iter().enumerate().position(|(position, &(from, to, _))| {
                !used_bonds.contains(&position)
                    && (from == atom || to == atom)
                    && structure.atoms[if from == atom { to } else { from }].element != "H"
            })
        }) else {
            return err(format!(
                "{CONTEXT}: no free heavy bond to wedge for center {}",
                center.atom + 1
            ));
        };
        // Orient the bond center-first: the perception reads the
        // wedge's first atom as the center and lifts the second.
        if structure.bonds[bond_index].0 != atom {
            let (from, to, kind) = structure.bonds[bond_index];
            structure.bonds[bond_index] = (to, from, kind);
        }
        used_bonds.insert(bond_index);
        if center.mark == '?' || center.mark == 'u' {
            structure.stereo_bonds.insert(bond_index, 4);
            continue;
        }
        let binding_m = first_defined == Some(index) && inversion.is_some();
        let mut fitted = fit_wedge(structure, bond_index, center, binding_m, inversion);
        // The parabola layout may leave a center's in-plane ligands
        // nearly parallel — a drawing no reader resolves. Spread the
        // free ligands around the center on well-separated directions
        // and fit again; a ligand no spread may move keeps its place.
        let movable: Vec<usize> = heavy
            .iter()
            .copied()
            .filter(|ligand| !locked.contains(ligand))
            .collect();
        for variant in 0..2 {
            if fitted || movable.is_empty() {
                break;
            }
            let (cx, cy) = structure.positions[atom];
            for (slot, &ligand) in heavy.iter().enumerate() {
                if !movable.contains(&ligand) {
                    continue;
                }
                let angles: &[f64] = match (heavy.len(), variant) {
                    (3, 0) => &[90.0, 210.0, 330.0],
                    (3, _) => &[30.0, 150.0, 270.0],
                    (_, 0) => &[45.0, 135.0, 225.0, 315.0],
                    (_, _) => &[0.0, 90.0, 180.0, 270.0],
                };
                let angle = angles[slot].to_radians();
                structure.positions[ligand] = (cx + angle.cos(), cy + angle.sin());
            }
            fitted = fit_wedge(structure, bond_index, center, binding_m, inversion);
        }
        if fitted {
            locked.extend(movable);
        } else {
            return err(format!(
                "{CONTEXT}: no wedge direction realizes the parity of center {}",
                center.atom + 1
            ));
        }
    }

    // Final verification: the perception must speak the parsed layers
    // verbatim — same entries, same marks, same /m /s shape.
    let mut expected: Vec<(char, String)> = Vec::new();
    if !bond_targets.is_empty() {
        let text: String = bond_targets
            .iter()
            .map(|bond| format!("{}-{}{}", bond.high + 1, bond.low + 1, bond.mark))
            .collect::<Vec<_>>()
            .join(",");
        expected.push(('b', format!("b{text}")));
    }
    if !centers.is_empty() {
        let text: String = centers
            .iter()
            .map(|center| format!("{}{}", center.atom + 1, center.mark))
            .collect::<Vec<_>>()
            .join(",");
        expected.push(('t', format!("t{text}")));
    }
    if let Some(digit) = inversion {
        expected.push(('m', format!("m{digit}")));
    }
    if let Some(digit) = stereo_type {
        expected.push(('s', format!("s{digit}")));
    }
    let perceived = perceived_stereo(structure);
    if perceived != expected {
        return err(format!(
            "{CONTEXT}: synthesized stereo perceives {perceived:?} but the identifier declares {expected:?}"
        ));
    }
    Ok(())
}

/// Fits one center's wedge direction against the perception: tries
/// both codes on `bond_index`, keeping the first whose perceived mark
/// equals the target (and, for the first defined center, whose /m digit
/// equals the identifier's). The first defined center's own mark is
/// normalized `-` either way, so for it the binding constraint is /m.
fn fit_wedge(
    structure: &mut Structure,
    bond_index: usize,
    center: &StereoCenter,
    binding_m: bool,
    inversion: Option<u32>,
) -> bool {
    for &code in &[1u8, 6u8] {
        structure.stereo_bonds.insert(bond_index, code);
        let perceived = perceived_stereo(structure);
        let mark_ok = perceived
            .iter()
            .find(|(kind, _)| *kind == 't')
            .is_some_and(|(_, text)| center_mark_of(text, center.atom + 1) == Some(center.mark));
        let m_ok = !binding_m
            || perceived
                .iter()
                .find(|(kind, _)| *kind == 'm')
                .is_some_and(|(_, text)| *text == format!("m{}", inversion.expect("checked")));
        if mark_ok && m_ok {
            return true;
        }
    }
    false
}

/// A perceived /t text's mark for one center (`t12-,13+` → mark of
/// atom 12).
fn center_mark_of(t_text: &str, atom: usize) -> Option<char> {
    let needle = format!("{atom}");
    for entry in t_text.strip_prefix('t')?.split(',') {
        let bytes = entry.as_bytes();
        if let Some(split) = bytes.iter().position(|b| !b.is_ascii_digit()) {
            if entry[..split] == needle {
                return entry[split..].chars().next();
            }
        }
    }
    None
}

/// Fits one double bond's drawn sign: when the perception's mark
/// disagrees with the target, the low endpoint's reference ligand (the
/// highest-ranked heavy neighbor — the ligand the sign is measured
/// against) reflects across the double-bond line, which flips its
/// side and with it the sign. `high`/`low` are the reconstruction's
/// atoms; `canonical_high`/`canonical_low` the identifier's numbers
/// the perceived text speaks.
fn fit_bond_sign(
    structure: &mut Structure,
    ranks: &[u32],
    high: usize,
    low: usize,
    canonical_high: u32,
    canonical_low: u32,
    wanted: char,
) -> Result<()> {
    let mark = |structure: &Structure| {
        perceived_stereo(structure)
            .into_iter()
            .find(|(kind, _)| *kind == 'b')
            .and_then(|(_, text)| bond_mark_of(&text, canonical_high, canonical_low))
    };
    if mark(structure) == Some(wanted) {
        return Ok(());
    }
    // The reference ligand of the low endpoint: the heavy neighbor
    // with the highest rank (the implicit H ranks 0 and never wins).
    let (a, b) = (high, low);
    let reference = (0..structure.atoms.len())
        .filter(|&candidate| {
            candidate != a
                && candidate != b
                && structure.bonds.iter().any(|&(from, to, _)| {
                    (from == candidate && to == b) || (to == candidate && from == b)
                })
        })
        .max_by_key(|&candidate| ranks[candidate]);
    let Some(ligand) = reference else {
        return err(format!(
            "{CONTEXT}: /b target {canonical_high}-{canonical_low} has no heavy reference ligand to place"
        ));
    };
    let (ax, ay) = structure.positions[a];
    let (bx, by) = structure.positions[b];
    let (dx, dy) = (bx - ax, by - ay);
    let length_squared = dx * dx + dy * dy;
    if length_squared < 1e-12 {
        return err(format!(
            "{CONTEXT}: degenerate double-bond layout for {canonical_high}-{canonical_low}"
        ));
    }
    let (px, py) = structure.positions[ligand];
    let t = ((px - ax) * dx + (py - ay) * dy) / length_squared;
    structure.positions[ligand] = (2.0 * (ax + t * dx) - px, 2.0 * (ay + t * dy) - py);
    if mark(structure) != Some(wanted) {
        return err(format!(
            "{CONTEXT}: reflection could not realize the /b mark of {canonical_high}-{canonical_low}"
        ));
    }
    Ok(())
}

/// A perceived /b text's mark for one bond (`b4-3+,5-2-` → mark of
/// 4-3).
fn bond_mark_of(b_text: &str, high: u32, low: u32) -> Option<char> {
    let needle = format!("{high}-{low}");
    for entry in b_text.strip_prefix('b')?.split(',') {
        let body = &entry[..entry.len() - 1];
        if body == needle {
            return entry.chars().last();
        }
    }
    None
}

/// Bond-order sums over the current orders.
fn ordered_sums(bonds: &[(usize, usize)], orders: &[u32], atoms: usize) -> Vec<f64> {
    let mut sums = vec![0.0; atoms];
    for (&(from, to), &order) in bonds.iter().zip(orders) {
        let order = f64::from(order);
        sums[from] += order;
        sums[to] += order;
    }
    sums
}

/// Plain single-bond sums (before order assignment).
fn bond_sums_of(bonds: &[(usize, usize)], atoms: usize) -> Vec<f64> {
    ordered_sums(bonds, &vec![1; bonds.len()], atoms)
}

/// Folds isotopic hydrogens onto a carrier's plain count.
fn fold_isotopic_h(
    atoms: &mut [AtomState],
    isotopic_h: &mut std::collections::BTreeMap<usize, (u32, u32)>,
    carrier: usize,
    deuteriums: u32,
    tritiums: u32,
) -> Result<()> {
    if atoms[carrier].hydrogens < deuteriums + tritiums {
        return err(format!(
            "{CONTEXT}: {} isotopic H exceed the carrier's plain count",
            deuteriums + tritiums
        ));
    }
    let slot = isotopic_h.entry(carrier).or_insert((0, 0));
    slot.0 += deuteriums;
    slot.1 += tritiums;
    Ok(())
}

/// The internal-salt repair: with no charge layers in the identifier
/// and the neutral assignment infeasible, try the charge pair — +1 on
/// a candidate cation (the over-bonded heteroatom first: the onium
/// series), −1 on a candidate anion (the under-valent heteroatom) —
/// committing the first pair whose charged assignment proves
/// valence-feasible. At net charge zero the charge positions do not
/// reach the identifier; feasibility is the only contract.
fn zwitterion_pair(bonds: &[(usize, usize)], atoms: &[AtomState]) -> Option<Vec<AtomState>> {
    let cation_priority = |element: &str| match element {
        "N" | "P" => 0,
        "O" | "S" | "Se" | "Te" => 1,
        "F" | "Cl" | "Br" | "I" => 2,
        _ => 3,
    };
    let mut cations: Vec<usize> = (0..atoms.len())
        .filter(|&index| {
            atoms[index].charge == 0 && charged_valences(&atoms[index].element, 1).is_some()
        })
        .collect();
    cations.sort_by_key(|&index| (cation_priority(&atoms[index].element), index));
    let mut anions: Vec<usize> = (0..atoms.len())
        .filter(|&index| {
            atoms[index].charge == 0 && charged_valences(&atoms[index].element, -1).is_some()
        })
        .collect();
    anions.sort_by_key(|&index| (cation_priority(&atoms[index].element), index));
    for &plus in &cations {
        for &minus in &anions {
            if plus == minus {
                continue;
            }
            let mut trial = atoms.to_vec();
            trial[plus].charge += 1;
            trial[minus].charge -= 1;
            if kekulize(bonds, &trial).is_ok() {
                return Some(trial);
            }
        }
    }
    None
}

/// The Kekulé assignment: raise bond orders while any atom is under
/// its charged valence floor, pairing deficient atoms over existing
/// bonds. A maximum matching pass covers rings (benzene needs a
/// perfect matching over its six deficient carbons); paired raises
/// then carry atoms needing two more orders (nitriles' C≡N).
fn kekulize(bonds: &[(usize, usize)], atoms: &[AtomState]) -> Result<Vec<u32>> {
    let mut orders = vec![1u32; bonds.len()];
    assign_orders(bonds, &mut orders, atoms)?;
    Ok(orders)
}

fn assign_orders(bonds: &[(usize, usize)], orders: &mut [u32], atoms: &[AtomState]) -> Result<()> {
    let mut sums = ordered_sums(bonds, orders, atoms.len());
    loop {
        // Deficiency: how much order each atom still needs to reach
        // its valence floor.
        let mut deficient: Vec<bool> = vec![false; atoms.len()];
        let mut any = false;
        for (index, atom) in atoms.iter().enumerate() {
            if is_short(atom, sums[index]) {
                deficient[index] = true;
                any = true;
            }
        }
        if !any {
            // Every atom must also sit at or under its charged
            // ceiling — a carbocation charged onto a tetravalent C
            // passes the floor check but overflows here.
            for (index, atom) in atoms.iter().enumerate() {
                if !valid_after(atom, sums[index]) {
                    return err(format!(
                        "{CONTEXT}: atom {} ({}) count {} + {} H lands outside its charged valence range",
                        index + 1, atom.element, sums[index], atom.hydrogens
                    ));
                }
            }
            return Ok(());
        }

        // Maximum matching over the deficient-atom subgraph: greedy
        // pairs first, then augmenting paths (rings need them — a
        // greedy raise on a six-ring strands the far side).
        let deficient_atoms: Vec<usize> = (0..atoms.len()).filter(|&i| deficient[i]).collect();
        let mut matched: std::collections::BTreeMap<usize, usize> = Default::default();
        for &atom in &deficient_atoms {
            if matched.contains_key(&atom) {
                continue;
            }
            for &(from, to) in bonds {
                let other = if from == atom && deficient[to] {
                    Some(to)
                } else if to == atom && deficient[from] {
                    Some(from)
                } else {
                    None
                };
                if let Some(other) = other {
                    if !matched.contains_key(&other) && other != atom {
                        matched.insert(atom, other);
                        matched.insert(other, atom);
                        break;
                    }
                }
            }
        }
        // Augmenting paths over alternating matched/unmatched bonds.
        for &root in &deficient_atoms {
            if matched.contains_key(&root) {
                continue;
            }
            let mut visited: Vec<usize> = vec![root];
            augment(root, bonds, &deficient, &mut matched, &mut visited);
        }

        // Raise the matched pairs and any remaining same-bond pair
        // (the triple-bond case: both endpoints still short after the
        // first raise re-evaluates).
        let mut raised = false;
        for (atom, other) in matched.iter() {
            if *atom < *other {
                if let Some(position) = bonds.iter().position(|&(from, to)| {
                    (from == *atom && to == *other) || (from == *other && to == *atom)
                }) {
                    if orders[position] < 3 {
                        orders[position] += 1;
                        sums[*atom] += 1.0;
                        sums[*other] += 1.0;
                        raised = true;
                    }
                }
            }
        }
        // Paired raises on a shared bond for leftover deficiencies
        // (both endpoints deficient on the same edge, e.g. C≡N's
        // second raise).
        for (position, &(from, to)) in bonds.iter().enumerate() {
            if orders[position] >= 3 {
                continue;
            }
            let short_from = is_short(&atoms[from], sums[from]);
            let short_to = is_short(&atoms[to], sums[to]);
            if short_from && short_to {
                orders[position] += 1;
                sums[from] += 1.0;
                sums[to] += 1.0;
                raised = true;
            }
        }
        // One-sided raises: a deficient atom raises its bond to a
        // partner that can absorb the order (sulfate's S=O from the
        // unhydroxylated O; nitrate's N=O2/N=O3), only where BOTH
        // endpoints stay inside their charged ranges.
        if !raised {
            for (position, &(from, to)) in bonds.iter().enumerate() {
                if orders[position] >= 3 {
                    continue;
                }
                let raise_helps = |short_side: usize, absorber: usize| -> bool {
                    is_short(&atoms[short_side], sums[short_side])
                        && atoms[absorber].can_take_order(sums[absorber])
                        // The raised side must land admitted (progress);
                        // the absorber may pass through an intermediate
                        // state (nitrate's N walks 3 → 4 → 5).
                        && valid_after(&atoms[short_side], sums[short_side] + 1.0)
                };
                if raise_helps(from, to) || raise_helps(to, from) {
                    orders[position] += 1;
                    sums[from] += 1.0;
                    sums[to] += 1.0;
                    raised = true;
                }
            }
        }
        if !raised {
            return err(format!(
                "{CONTEXT}: no valence-feasible bond assignment exists for the /c skeleton"
            ));
        }
    }
}

/// Whether `used` bond orders plus the atom's hydrogens stay inside
/// its charged valence range.
fn valid_after(atom: &AtomState, used: f64) -> bool {
    match atom.allowed() {
        Ok(range) => valence_admits(&range, used + atom.hydrogens as f64),
        Err(_) => false,
    }
}

/// Whether the atom sits under its charged valence (needs more order).
fn is_short(atom: &AtomState, sum: f64) -> bool {
    match atom.allowed() {
        Ok(range) => {
            let used = sum + atom.hydrogens as f64;
            !valence_admits(&range, used) && valence_needed(&range, used) > used + 1e-6
        }
        Err(_) => false,
    }
}

/// One augmenting-path attempt: walk alternating bonds from `root`
/// toward an unmatched deficient atom, flipping matches. Returns the
/// flip target when the path length allows (small molecules keep this
/// depth-first walk trivial).
fn augment(
    root: usize,
    bonds: &[(usize, usize)],
    deficient: &[bool],
    matched: &mut std::collections::BTreeMap<usize, usize>,
    visited: &mut Vec<usize>,
) -> bool {
    for &(from, to) in bonds {
        let next = if from == root {
            Some(to)
        } else if to == root {
            Some(from)
        } else {
            None
        };
        let Some(next) = next else { continue };
        if !deficient[next] || visited.contains(&next) {
            continue;
        }
        visited.push(next);
        let exposed = match matched.get(&next) {
            None => true,
            Some(&partner) => {
                partner != root && augment(partner, bonds, deficient, matched, visited)
            }
        };
        if exposed {
            // Flip along the walk: the reassignments overwrite the
            // previous partner mappings.
            matched.insert(root, next);
            matched.insert(next, root);
            return true;
        }
    }
    false
}

/// Renders a reconstructed structure as the V2000 molfile the engine
/// path reads (the same subset the corpus identity molfiles use).
/// Isotopic hydrogens render as explicit D/T atoms bonded to their
/// carrier (the corpus fixture convention) so the reader refolds them
/// into the carrier's count and isotope map identically.
pub fn structure_to_molfile(structure: &Structure) -> String {
    // Isotopic hydrogens leave the carrier's rendered count and come
    // back as explicit D/T atoms (isotope mass 2/3). The counts read
    // through the same derivation the engine applies (`hydrogens`): a
    // structure that came from a parse carries them in the valence
    // code, not in `h_count`.
    let mut plain_h: Vec<u32> = structure.hydrogens();
    let mut deuterium_atoms: Vec<(usize, u16)> = Vec::new();
    for (&carrier, &(d, t)) in &structure.isotopic_h {
        plain_h[carrier] = plain_h[carrier].saturating_sub(d + t);
        for _ in 0..d {
            deuterium_atoms.push((carrier, 2));
        }
        for _ in 0..t {
            deuterium_atoms.push((carrier, 3));
        }
    }
    let na = structure.atoms.len() + deuterium_atoms.len();
    let nb = structure.bonds.len() + deuterium_atoms.len();
    // Stereo-bearing reconstructions carry the synthesized drawn
    // positions; stereo-less ones keep the flat placeholder layout
    // (degenerate coordinates void the 2D perception, so a plain
    // double bond cannot invent a /b layer).
    let drawn = structure.positions.len() == structure.atoms.len();
    let coordinate = |index: usize| -> (f64, f64, f64) {
        if drawn {
            let (x, y) = structure.positions[index];
            (x, y, 0.0)
        } else {
            (12.0, 12.0, 0.0)
        }
    };
    // The bond-order sums the valence codes build on: both the
    // reference's reader and this one skip the V2000 H-count column
    // (MOL_FMT_QUERY is absent in the release build), so the valence
    // code is what carries an atom's hydrogen count — code = bond
    // order sum + H. An aromatic (kind 4) bond has no fixed order to
    // pin, so its atoms stay uncoded for the reader's valence rules.
    let mut bond_sum: Vec<i32> = vec![0; na];
    let mut codeable: Vec<bool> = vec![true; na];
    for &(from, to, kind) in &structure.bonds {
        match kind {
            1..=3 => {
                bond_sum[from] += kind as i32;
                bond_sum[to] += kind as i32;
            }
            _ => {
                codeable[from] = false;
                codeable[to] = false;
            }
        }
    }
    let valence_code = |index: usize, plain: u32| -> i32 {
        let total = bond_sum[index] + plain as i32;
        if codeable[index] && (1..=14).contains(&total) {
            total
        } else {
            0
        }
    };
    let mut out = String::from("reverse\n  chemomer-reverse\n\n");
    out.push_str(&format!(
        "{:3}{:3}  0  0  0  0  0  0  0  0999 V2000\n",
        na, nb
    ));
    for (index, (atom, &plain)) in structure.atoms.iter().zip(&plain_h).enumerate() {
        let code = valence_code(index, plain);
        let (x, y, z) = coordinate(index);
        out.push_str(&format!(
            "{:10.4}{:10.4}{:10.4} {:<3} 0  0  0  0  0{:>3}  0  0  0  0  0  0\n",
            x, y, z, atom.element, code
        ));
    }
    for position in 0..deuterium_atoms.len() {
        let (x, y, z) = coordinate(structure.atoms.len() + position);
        let code = valence_code(structure.atoms.len() + position, 0);
        out.push_str(&format!(
            "{:10.4}{:10.4}{:10.4} {:<3} 0  0  0  0  0{:>3}  0  0  0  0  0  0\n",
            x, y, z, "H", code
        ));
    }
    for (index, &(from, to, kind)) in structure.bonds.iter().enumerate() {
        // The stereo column rides the bond line (1 up-wedge, 4 either,
        // 6 down-wedge — the codes the reader maps to `stereo_bonds`).
        let stereo = structure.stereo_bonds.get(&index).copied().unwrap_or(0);
        out.push_str(&format!(
            "{:3}{:3}{:3}{:>3}  0  0  0  0  0  0\n",
            from + 1,
            to + 1,
            kind,
            stereo
        ));
    }
    for (position, (carrier, _mass)) in deuterium_atoms.iter().enumerate() {
        let atom_number = structure.atoms.len() + position + 1;
        out.push_str(&format!(
            "{:3}{:3}  1  0  0  0  0  0  0  0\n",
            carrier + 1,
            atom_number
        ));
    }
    let charged: Vec<(usize, i32)> = structure
        .atoms
        .iter()
        .enumerate()
        .filter(|(_, atom)| atom.charge != 0)
        .map(|(index, atom)| (index + 1, atom.charge))
        .collect();
    if !charged.is_empty() {
        out.push_str(&format!("M  CHG{:3}", charged.len()));
        for (index, charge) in &charged {
            out.push_str(&format!(" {:3}{:4}", index, charge));
        }
        out.push('\n');
    }
    let isotopic: Vec<(usize, u16)> = structure
        .atoms
        .iter()
        .enumerate()
        .filter(|(_, atom)| atom.isotope != 0)
        .map(|(index, atom)| (index + 1, atom.isotope))
        .collect();
    for (index, mass) in &isotopic {
        out.push_str(&format!("M  ISO  1{:4}{:4}\n", index, mass));
    }
    for (position, (_carrier, mass)) in deuterium_atoms.iter().enumerate() {
        let atom_number = structure.atoms.len() + position + 1;
        out.push_str(&format!("M  ISO  1{:4}{:4}\n", atom_number, mass));
    }
    out.push_str("M  END\n");
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Round-trips a reconstruction through the molfile render into
    /// the engine and returns the assembled identifier.
    fn forward(inchi: &str) -> String {
        let structure = structure_from_inchi(inchi).expect("reconstructs");
        let molfile = structure_to_molfile(&structure);
        let reparsed = crate::molfile::parse(&molfile).expect("re-reads");
        crate::Engine::from_molfile(&structure_to_molfile(&reparsed))
            .and_then(|engine| engine.inchi_string())
            .map_err(|error| format!("{error:?}"))
            .expect("forwards")
    }

    #[test]
    fn water_reconstructs_and_forwards_itself() {
        assert_eq!(forward("InChI=1S/H2O/h1H2"), "InChI=1S/H2O/h1H2");
    }

    #[test]
    fn methane_reconstructs_and_forwards_itself() {
        assert_eq!(forward("InChI=1S/CH4/h1H4"), "InChI=1S/CH4/h1H4");
    }

    #[test]
    fn ethanol_reconstructs_the_chain() {
        let structure = structure_from_inchi("InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3").expect("parses");
        assert_eq!(structure.atoms.len(), 3);
        assert_eq!(structure.atoms[2].element, "O");
        assert_eq!(structure.atoms[2].h_count, 1);
        assert_eq!(structure.bonds, vec![(0, 1, 1), (1, 2, 1)]);
        assert_eq!(
            forward("InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3"),
            "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3"
        );
    }

    #[test]
    fn pyrrole_kekule_keeps_nitrogen_hydrogen() {
        let structure = structure_from_inchi("InChI=1S/C4H5N/c1-2-4-5-3-1/h1-5H").expect("parses");
        assert_eq!(structure.atoms[4].element, "N");
        assert_eq!(structure.atoms[4].h_count, 1);
        // Every carbon carries exactly one H; two ring bonds doubled.
        let doubles = structure.bonds.iter().filter(|&&(_, _, k)| k == 2).count();
        assert_eq!(doubles, 2);
        assert_eq!(
            forward("InChI=1S/C4H5N/c1-2-4-5-3-1/h1-5H"),
            "InChI=1S/C4H5N/c1-2-4-5-3-1/h1-5H"
        );
    }

    #[test]
    fn naphthalene_paren_branches_and_fusion() {
        let inchi = "InChI=1S/C10H8/c1-2-6-10-8-4-3-7-9(10)5-1/h1-8H";
        let structure = structure_from_inchi(inchi).expect("parses");
        assert_eq!(structure.atoms.len(), 10);
        assert_eq!(structure.bonds.len(), 11);
        assert_eq!(forward(inchi), inchi);
    }

    #[test]
    fn acetic_acid_mobile_h_lands_and_forwards() {
        let inchi = "InChI=1S/C2H4O2/c1-2(3)4/h1H3,(H,3,4)";
        let structure = structure_from_inchi(inchi).expect("parses");
        // Mobile pool: one H over the two O; charge nowhere.
        assert_eq!(structure.total_charge(), 0);
        let h_total: u32 = structure.atoms.iter().map(|a| a.h_count).sum();
        assert_eq!(h_total, 4);
        assert_eq!(forward(inchi), inchi);
    }

    #[test]
    fn acetate_proton_removal_charges_the_site() {
        let inchi = "InChI=1S/C2H4O2/c1-2(3)4/h1H3,(H,3,4)/p-1";
        let structure = structure_from_inchi(inchi).expect("parses");
        assert_eq!(structure.total_charge(), -1);
        let h_total: u32 = structure.atoms.iter().map(|a| a.h_count).sum();
        assert_eq!(h_total, 3);
        assert_eq!(forward(inchi), inchi);
    }

    #[test]
    fn ammonium_proton_addition_gives_onium() {
        let inchi = "InChI=1S/H3N/h1H3/p+1";
        let structure = structure_from_inchi(inchi).expect("parses");
        assert_eq!(structure.atoms[0].h_count, 4);
        assert_eq!(structure.atoms[0].charge, 1);
        assert_eq!(forward(inchi), inchi);
    }

    #[test]
    fn hydroxide_removes_a_fixed_hydrogen() {
        let inchi = "InChI=1S/H2O/h1H2/p-1";
        let structure = structure_from_inchi(inchi).expect("parses");
        assert_eq!(structure.atoms[0].h_count, 1);
        assert_eq!(structure.atoms[0].charge, -1);
        assert_eq!(forward(inchi), inchi);
    }

    #[test]
    fn carbonate_dianion_spreads_the_charge() {
        let inchi = "InChI=1S/CH2O3/c2-1(3)4/h(H2,2,3,4)/p-2";
        let structure = structure_from_inchi(inchi).expect("parses");
        assert_eq!(structure.total_charge(), -2);
        let h_total: u32 = structure.atoms.iter().map(|a| a.h_count).sum();
        assert_eq!(h_total, 0);
        assert_eq!(forward(inchi), inchi);
    }

    #[test]
    fn sulfuric_acid_mobile_h3_over_four_oxygens() {
        let inchi = "InChI=1S/H4O4S/c1-5(2,3)4/h5H,(H3,1,2,3,4)";
        let structure = structure_from_inchi(inchi).expect("parses");
        assert_eq!(structure.atoms[4].element, "S");
        assert_eq!(structure.atoms[4].h_count, 1);
        let h_total: u32 = structure.atoms.iter().map(|a| a.h_count).sum();
        assert_eq!(h_total, 4);
        assert_eq!(forward(inchi), inchi);
    }

    #[test]
    fn nitrate_q_minus_one_lands_on_oxygen() {
        let inchi = "InChI=1S/NO3/c2-1(3)4/q-1";
        let structure = structure_from_inchi(inchi).expect("parses");
        assert_eq!(structure.total_charge(), -1);
        assert_eq!(forward(inchi), inchi);
    }

    #[test]
    fn c13_methane_isotope_delta() {
        let inchi = "InChI=1S/CH4/h1H4/i1+1";
        let structure = structure_from_inchi(inchi).expect("parses");
        assert_eq!(structure.atoms[0].isotope, 13);
        assert_eq!(forward(inchi), inchi);
    }

    #[test]
    fn d2o_exchanged_hydrogens_fold() {
        let inchi = "InChI=1S/H2O/h1H2/i/hD2";
        let structure = structure_from_inchi(inchi).expect("parses");
        assert_eq!(structure.isotopic_h.get(&0), Some(&(2, 0)));
        // The /h layer is isotope-blind: the carrier keeps the full
        // count (the engine's fold convention).
        assert_eq!(structure.atoms[0].h_count, 2);
        assert_eq!(forward(inchi), inchi);
    }

    #[test]
    fn tetrahexylammonium_q_plus_one_rides_nitrogen() {
        let inchi = "InChI=1S/C16H36N/c1-5-9-13-17(14-10-6-2,15-11-7-3)16-12-8-4/h5-16H2,1-4H3/q+1";
        let structure = structure_from_inchi(inchi).expect("parses");
        let charged: Vec<_> = structure
            .atoms
            .iter()
            .enumerate()
            .filter(|(_, a)| a.charge != 0)
            .collect();
        assert_eq!(charged.len(), 1);
        assert_eq!(charged[0].1.element, "N");
        assert_eq!(charged[0].1.charge, 1);
        assert_eq!(forward(inchi), inchi);
    }

    #[test]
    fn stereo_layers_reconstruct_and_reforward_themselves() {
        let inchi = "InChI=1S/C3H7NO2/c1-2(4)3(5)6/h2H,4H2,1H3,(H,5,6)/t2-/m1/s1";
        let structure = structure_from_inchi(inchi).expect("reconstructs");
        assert_eq!(structure.stereo_bonds.len(), 1, "one wedged center bond");
        assert_eq!(forward(inchi), inchi);
    }

    #[test]
    fn ez_double_bond_reconstructs_and_reforwards() {
        let inchi = "InChI=1S/C4H8/c1-3-4-2/h3-4H,1-2H3/b4-3+";
        let structure = structure_from_inchi(inchi).expect("reconstructs");
        assert_eq!(
            structure.positions.len(),
            structure.atoms.len(),
            "drawn layout present"
        );
        assert_eq!(forward(inchi), inchi);
    }

    #[test]
    fn multi_component_formula_refused() {
        let error =
            structure_from_inchi("InChI=1S/CH4.H2O/c;1-2/h;1H2").expect_err("multi refused");
        assert!(error.message().contains("multi-component"));
    }

    #[test]
    fn non_standard_prefix_refused() {
        let error = structure_from_inchi("InChI=1/C2H6O/c1-2-3/h3H,2H2,1H3")
            .expect_err("non-standard refused");
        assert!(error.message().contains("not a standard InChI"));
    }

    #[test]
    fn glycine_amino_acid_reconstruction() {
        let inchi = "InChI=1S/C2H5NO2/c3-1-2(4)5/h1,3H2,(H,4,5)";
        let structure = structure_from_inchi(inchi).expect("parses");
        // N3 with two H on the aminomethyl carbon C1.
        assert_eq!(structure.atoms[2].element, "N");
        assert_eq!(structure.atoms[2].h_count, 2);
        assert_eq!(forward(inchi), inchi);
    }
}
