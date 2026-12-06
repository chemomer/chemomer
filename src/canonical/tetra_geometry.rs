//! The tetrahedral centre's parity over a flat drawing — the reference's
//! `set_stereo_atom_parity` 2D path (ichister.c), ported to the
//! letter. The contract is the pointed-edge one the standard
//! identifier runs (`STEREO_WEDGE_ONLY`): a wedge defines its
//! narrow-end centre only — the wide end's slot reads as no stereo
//! (`get_z_coord` answers `ZTYPE_NONE` for a negative code). The sp3
//! fix rides the default run (`PES_BIT_FIX_SP3_BUG`): the added
//! hydrogen's length rescales one side of the bond-ratio check, and
//! the ambiguity test takes its border-case branches.
//!
//! Per centre: every ligand is lifted to 3D — a wedged one carries
//! z = ± its drawn length — and normalized to unit length. A
//! three-ligand centre appends its implicit hydrogen at −(sum of the
//! three); a four-ligand centre reads its four drawn directions. The
//! flat-drawing ambiguity test (`Get2DTetrahedralAmbiguity`) gates the
//! read; with the origin moved to ligand 0, the parity is the sign of
//! the triple product of ligands 1, 2 and the last ligand (odd when
//! negative, even when positive), inverted once for the appended
//! hydrogen.

/// `MIN_ANGLE`: the 5.73° threshold for proximity to a straight angle.
const MIN_ANGLE: f64 = 0.10;
/// `MIN_SINE`: the least edge/plane sine a readable tetrahedron shows.
const MIN_SINE: f64 = 0.03;
/// `MIN_SINE_SQUARE`: a tetrahedron close to a parallelogram.
const MIN_SINE_SQUARE: f64 = 0.125;
/// `MIN_SINE_EDGE`: the sine-over-least-edge ratio for long edges.
const MIN_SINE_EDGE: f64 = 0.167;
/// `MIN_LEN_STRAIGHT`: two unit bonds in a straight line.
const MIN_LEN_STRAIGHT: f64 = 1.9;
/// `MAX_EDGE_RATIO`: the max/min edge ratio of a parallelogram-like
/// tetrahedron under bond normalization.
const MAX_EDGE_RATIO: f64 = 2.5;
/// `MIN_BOND_LEN`: a shorter bond voids the drawing.
const MIN_BOND_LEN: f64 = 0.000_001;
/// `ZERO_FLOAT`: the triple product's zero.
const ZERO_FLOAT: f64 = 1.0e-12;
/// `ZERO_ANGLE`: two bonds read as one direction.
const ZERO_ANGLE: f64 = 0.000_001;
/// `MPY_SINE` under bond normalization.
const MPY_SINE: f64 = 1.0;

const T2D_OKAY: u8 = 1;
const T2D_WARN: u8 = 2;
const T2D_UNDF: u8 = 4;

/// How a ligand's bond reads at the centre (`get_z_coord` over the
/// flat drawing).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Lift {
    /// No stereo code, or a wedge whose narrow end sits at the ligand.
    Plane,
    Up,
    Down,
    /// The wiggly (either) code — `ZTYPE_EITHER`.
    Either,
}

impl Lift {
    /// The fold's lift code ([`crate::graph::FoldedHydrogen::lift`]):
    /// 0 in plane, 1 up, 2 down, 3 the wiggly (either) code.
    pub(crate) fn from_code(code: u8) -> Lift {
        match code {
            1 => Lift::Up,
            2 => Lift::Down,
            3 => Lift::Either,
            _ => Lift::Plane,
        }
    }
}

/// The centre's verdict.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Verdict {
    /// `AB_PARITY_UNKN`: a wiggly bond marks the centre unknown.
    Unknown,
    /// `AB_PARITY_UNDF`: a candidate the drawing does not define.
    Undefined,
    /// `AB_PARITY_ODD` (1) or `AB_PARITY_EVEN` (2).
    Parity(u32),
}

/// The reference's atom parity for one centre: `ligands` are the heavy
/// ligands' `(x, y)` offsets from the centre in neighbour order,
/// three (plus the implicit hydrogen) or four of them.
pub(crate) fn parity(ligands: &[(f64, f64)], lifts: &[Lift]) -> Verdict {
    let count = ligands.len();
    let mut coord = [[0.0f64; 3]; 4];
    let (mut num_z, mut wedged) = (0usize, 0usize);
    for (slot, ((x, y), lift)) in ligands.iter().zip(lifts).enumerate() {
        let length_xy = (x * x + y * y).sqrt();
        let z = match lift {
            Lift::Either => return Verdict::Unknown,
            Lift::Up => {
                num_z += 1;
                wedged += 1;
                length_xy
            }
            Lift::Down => {
                num_z += 1;
                wedged += 1;
                -length_xy
            }
            Lift::Plane => 0.0,
        };
        coord[slot] = [*x, *y, z];
    }
    // Two-dimensional: every z-carrying ligand is a wedge.
    let two_d = wedged == num_z && num_z != 0;

    let (mut rmax, mut rmin) = (0.0f64, 0.0f64);
    for (slot, vector) in coord.iter_mut().enumerate().take(count) {
        let length = len3(*vector);
        if length < MIN_BOND_LEN {
            return Verdict::Undefined;
        }
        let inverse = 1.0 / length;
        *vector = [
            vector[0] * inverse,
            vector[1] * inverse,
            vector[2] * inverse,
        ];
        rmax = if slot > 0 { rmax.max(length) } else { length };
        rmin = if slot > 0 { rmin.min(length) } else { length };
    }
    if rmin / rmax < MIN_SINE {
        return Verdict::Undefined;
    }

    let appends = count == 3;
    if appends {
        // The implicit hydrogen closes the tetrahedron.
        if num_z == 0 || three_in_one_plane(&coord) {
            return Verdict::Undefined;
        }
        coord[3] = [
            -(coord[0][0] + coord[1][0] + coord[2][0]),
            -(coord[0][1] + coord[1][1] + coord[2][1]),
            -(coord[0][2] + coord[1][2] + coord[2][2]),
        ];
        let length = len3(coord[3]);
        // The sp3 fix: the added length rescales the side it falls on.
        if length > 1.0 {
            rmax *= length;
        } else {
            rmin *= length;
        }
        if length < MIN_BOND_LEN || rmin / rmax < MIN_SINE {
            return Verdict::Undefined;
        }
    } else if num_z == 0 || four_in_one_plane(&coord) {
        return Verdict::Undefined;
    }

    let mut ambiguity_flags = 0u8;
    if two_d {
        let Some(flags) = ambiguity(&coord, appends) else {
            return Verdict::Undefined;
        };
        ambiguity_flags = flags;
        if flags & T2D_UNDF != 0 {
            return Verdict::Undefined;
        }
    }

    // The origin moves to ligand 0.
    for slot in 1..4 {
        coord[slot] = sub(coord[slot], coord[0]);
    }
    let (triple, min_sine) = triple_and_edge_sine(&[coord[1], coord[2], coord[3]], appends);
    if triple.abs() > ZERO_FLOAT
        && (min_sine > MIN_SINE || (min_sine.abs() > ZERO_FLOAT && ambiguity_flags & T2D_OKAY != 0))
    {
        let mut value = if triple > 0.0 { 2 } else { 1 };
        if appends {
            value = 3 - value;
        }
        Verdict::Parity(value)
    } else {
        Verdict::Undefined
    }
}

fn len3(v: [f64; 3]) -> f64 {
    (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt()
}

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        -(a[0] * b[2] - a[2] * b[0]),
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// `triple_prod`: (a × b) · c, with the sine between c and the plane
/// of a and b when asked.
fn triple_prod(a: [f64; 3], b: [f64; 3], c: [f64; 3], sine: Option<&mut f64>) -> f64 {
    let ab = cross(a, b);
    let product = ab[0] * c[0] + ab[1] * c[1] + ab[2] * c[2];
    if let Some(sine) = sine {
        let abs_c = len3(c);
        let abs_ab = len3(ab);
        *sine = if abs_c > 1.0e-7 && abs_ab > 1.0e-7 {
            MPY_SINE * product / (abs_c * abs_ab)
        } else {
            0.0
        };
    }
    product
}

/// `triple_prod_and_min_abs_sine`: the last triple product and the
/// least sine over the three cyclic readings.
fn triple_and_min_sine(v: &[[f64; 3]; 3]) -> (f64, f64) {
    let mut least = 9999.0f64;
    let mut product = 0.0;
    let mut sine = 0.0;
    for (a, b, c) in [(0, 1, 2), (1, 2, 0), (2, 0, 1)] {
        product = triple_prod(v[a], v[b], v[c], Some(&mut sine));
        least = least.min(sine.abs());
    }
    (product, least)
}

/// `are_3_vect_in_one_plane`: the centre and three ligands.
fn three_in_one_plane(coord: &[[f64; 3]; 4]) -> bool {
    let (_, sine) = triple_and_min_sine(&[coord[0], coord[1], coord[2]]);
    sine <= MIN_SINE
}

/// `are_4at_in_one_plane`: four ligands, the least sine over each
/// ligand as the corner.
fn four_in_one_plane(coord: &[[f64; 3]; 4]) -> bool {
    let mut least = f64::MAX;
    for corner in 0..4 {
        let mut rest = [[0.0f64; 3]; 3];
        let mut slot = 0;
        for other in 0..4 {
            if other != corner {
                rest[slot] = sub(coord[other], coord[corner]);
                slot += 1;
            }
        }
        let (_, sine) = triple_and_min_sine(&rest);
        least = least.min(sine);
    }
    least <= MIN_SINE
}

/// `triple_prod_and_min_abs_sine2` over the three ligands past the
/// origin: the triple product and the minimum edge/plane sine the
/// defined/undefined decision reads (the central-atom-outside test
/// only raises the warning flag and is left out).
fn triple_and_edge_sine(v: &[[f64; 3]; 3], appends: bool) -> (f64, f64) {
    let (a, b, c) = (v[0], v[1], v[2]);
    let mut sine = 0.0;
    let product = triple_prod(a, b, c, Some(&mut sine));
    let sine = MPY_SINE * sine.abs();

    let e0 = sub(c, b);
    let e1 = sub(a, c);
    let e2 = sub(b, a);
    let e03 = len3(a);
    let e13 = len3(b);
    let e23 = len3(c);
    let e02 = len3(e1);
    let e12 = len3(e0);
    let e01 = len3(e2);

    let mut min_edge = e03.min(e13).min(e01);
    let min_edge_no_expl = min_edge;
    min_edge = min_edge.min(e23).min(e02).min(e12);
    let mut max_edge = e03.max(e13).max(e01);
    let max_edge_no_expl = max_edge;
    max_edge = max_edge.max(e23).max(e02).max(e12);
    let long_edges = if appends {
        max_edge_no_expl < MAX_EDGE_RATIO * min_edge_no_expl
    } else {
        max_edge < MAX_EDGE_RATIO * min_edge
    };

    if sine <= MIN_SINE {
        return (product, sine);
    }
    let volume = product.abs();
    let s0 = volume / len3(cross(b, c));
    let s1 = volume / len3(cross(a, c));
    let s2 = volume / len3(cross(a, b));
    let s3 = volume / len3(cross(e0, e1));
    let ratios = [
        s0 / e01,
        s0 / e02,
        s0 / e03,
        s1 / e01,
        s1 / e12,
        s1 / e13,
        s2 / e02,
        s2 / e12,
        s2 / e23,
        s3 / e03,
        s3 / e13,
        s3 / e23,
    ];
    let mut least = ratios[0];
    for ratio in &ratios[1..] {
        least = least.min(*ratio);
    }
    let mut sine_out = MPY_SINE * least;
    if long_edges && !appends && max_edge >= MIN_LEN_STRAIGHT && sine_out < MIN_SINE_SQUARE {
        sine_out = MIN_SINE / 2.0; // force undefined: a possible planar tetragon
    }
    if long_edges && sine_out < MIN_SINE_SQUARE && sine_out < MIN_SINE_EDGE * min_edge_no_expl {
        sine_out = MIN_SINE / 2.0;
    }
    (product, sine_out)
}

/// `Get2DTetrahedralAmbiguity` under the default run's sp3 fix
/// (`bFix2DstereoBorderCase` on): the `T2D_*` flag set over the lifted
/// ligands, `None` on the reference's −1 (a program error, read as
/// undefined). The appended hydrogen takes no part.
#[allow(clippy::needless_range_loop)]
fn ambiguity(coord: &[[f64; 3]; 4], appends: bool) -> Option<u8> {
    const ONE_PI: f64 = std::f64::consts::PI;
    let two_pi = 2.0 * ONE_PI;
    let angle_and_pi_max_diff = 2.0 * 1.0f64.atan2(7.0f64.sqrt());
    let count = if appends { 3 } else { 4 };

    let mut direction = [0.0f64; 4];
    let mut kind = [0i32; 4];
    let (mut num_up, mut num_dn) = (0usize, 0usize);
    for slot in 0..count {
        let mut angle = coord[slot][1].atan2(coord[slot][0]);
        if angle < 0.0 {
            angle += two_pi;
        }
        direction[slot] = angle;
        kind[slot] = if coord[slot][2] > 0.0 {
            1
        } else if coord[slot][2] < 0.0 {
            -1
        } else {
            0
        };
        if kind[slot] > 0 {
            num_up += 1;
        } else if kind[slot] < 0 {
            num_dn += 1;
        }
    }
    // The wedged direction in majority is read as "Up".
    if num_up < num_dn {
        for entry in &mut kind {
            *entry = -*entry;
        }
        std::mem::swap(&mut num_up, &mut num_dn);
    }
    if num_up == 0 {
        return Some(T2D_UNDF);
    }

    let mut order: Vec<usize> = (0..count).collect();
    order.sort_by(|&a, &b| {
        direction[a]
            .partial_cmp(&direction[b])
            .expect("finite angles")
    });

    // The longest contiguous run of Up bonds around the centre: where
    // it starts and how long it is.
    let (mut first_up, mut len_up) = if num_up == count {
        (0usize, count)
    } else {
        let (mut longest, mut run, mut in_run) = (0usize, 0usize, false);
        let (mut first_up, mut run_start) = (0usize, 0usize);
        let mut step = 0usize;
        while step < count || in_run {
            if kind[order[step % count]] > 0 {
                if in_run {
                    run += 1;
                } else {
                    in_run = true;
                    run = 1;
                    run_start = step % count;
                }
            } else if in_run {
                if run > longest {
                    first_up = run_start;
                    longest = run;
                }
                in_run = false;
            }
            step += 1;
        }
        (first_up, longest)
    };

    // The border cases (the default run's fix): a bond sharing the
    // Up run's edge angle swaps in to enlarge the run — first right
    // after the run, then right before it.
    if count - len_up >= 2 {
        for step in 1..count - len_up {
            let next2 = (first_up + len_up + step) % count;
            if kind[order[next2]] > 0 {
                let next1 = (first_up + len_up) % count;
                if (direction[order[next1]] - direction[order[next2]]).abs() < ZERO_ANGLE {
                    order.swap(next1, next2);
                    len_up += 1;
                    break;
                }
            }
        }
    }
    if count - len_up >= 2 {
        for step in 1..count - len_up {
            let next2 = (first_up + count - step - 1) % count;
            if kind[order[next2]] > 0 {
                let next1 = (first_up + count - 1) % count;
                if (direction[order[next1]] - direction[order[next2]]).abs() < ZERO_ANGLE {
                    order.swap(next1, next2);
                    first_up = next1;
                    len_up += 1;
                    break;
                }
            }
        }
    }

    // Turn the bonds so the first Up bond points at zero.
    let alpha = direction[order[first_up]];
    for slot in 0..count {
        if slot != order[first_up] {
            let mut angle = direction[slot] - alpha;
            if angle < 0.0 {
                angle += two_pi;
            }
            direction[slot] = angle;
        }
    }
    direction[order[first_up]] = 0.0;
    // A direction relative to the first Up bond, normalized to [0, 2π).
    let at = |offset: usize| {
        let mut angle = direction[order[(first_up + offset) % count]] - direction[order[first_up]];
        if angle < 0.0 {
            angle += two_pi;
        }
        angle
    };

    let mut flags;
    if count == 3 {
        match num_up {
            1 => {
                if num_dn > 0 {
                    flags = T2D_UNDF | T2D_WARN;
                } else {
                    // The two in-plane bonds must not lie in one line.
                    let angle = at(2) - at(1);
                    if (angle - ONE_PI) < -MIN_ANGLE || (angle - ONE_PI) > MIN_ANGLE {
                        flags = T2D_OKAY;
                    } else {
                        flags = T2D_UNDF | T2D_WARN;
                    }
                }
            }
            2 => {
                if num_dn > 0 {
                    let between = at(1) - at(0);
                    if between > ONE_PI - MIN_ANGLE {
                        flags = T2D_OKAY;
                    } else if between < two_pi / 3.0 - MIN_ANGLE {
                        flags = T2D_UNDF | T2D_WARN;
                    } else {
                        // The third bond must face the two Up bonds.
                        let mut bisector = (at(0) + at(1)) / 2.0 - ONE_PI;
                        if bisector < 0.0 {
                            bisector += two_pi;
                        }
                        let limit = if between < two_pi / 3.0 + MIN_ANGLE {
                            MIN_ANGLE * 3.0 / 2.0
                        } else {
                            between * 3.0 / 2.0 - ONE_PI
                        };
                        let off = bisector - at(2);
                        if off < -limit || off > limit {
                            flags = T2D_UNDF | T2D_WARN;
                        } else {
                            flags = T2D_OKAY;
                        }
                    }
                } else {
                    flags = T2D_OKAY;
                }
            }
            3 => flags = T2D_OKAY,
            _ => return None,
        }
    } else if count == 4 {
        match num_up {
            1 => {
                if num_dn > 0 {
                    if kind[order[(first_up + 2) % count]] < 0 {
                        // Up, in plane, Down, in plane: undefined unless
                        // the two in-plane bonds are near a straight line.
                        let angle = at(3) - at(1);
                        if (angle - ONE_PI).abs() < angle_and_pi_max_diff + MIN_ANGLE {
                            flags = T2D_UNDF | T2D_WARN;
                        } else {
                            flags = T2D_OKAY;
                        }
                    } else {
                        flags = T2D_OKAY;
                    }
                } else {
                    flags = T2D_OKAY;
                    if at(3) - at(1) < ONE_PI - MIN_ANGLE {
                        flags |= T2D_WARN;
                    }
                }
            }
            // Two separate Up bonds are okay; two adjacent ones need a
            // collinear pair to resolve them.
            2 => {
                if len_up == 1 {
                    flags = T2D_OKAY;
                } else {
                    let across = (two_pi - (at(3) - at(0))).abs();
                    let between = (at(2) - at(1)).abs();
                    if (across < 2.0 * ZERO_ANGLE && between > MIN_ANGLE)
                        || (between < 2.0 * ZERO_ANGLE && across > MIN_ANGLE)
                    {
                        flags = T2D_OKAY | T2D_WARN;
                    } else {
                        flags = T2D_UNDF | T2D_WARN;
                    }
                }
            }
            3 => {
                flags = T2D_OKAY;
                if at(2) - at(0) < ONE_PI - MIN_ANGLE {
                    flags |= T2D_WARN;
                }
            }
            4 => flags = T2D_UNDF | T2D_WARN,
            _ => return None,
        }
        if flags == T2D_OKAY {
            // A warning when every bond sits inside a half-plane.
            for slot in 0..count {
                let mut span =
                    direction[order[(slot + count - 1) % count]] - direction[order[slot]];
                if span < 0.0 {
                    span += two_pi;
                }
                if span < ONE_PI - MIN_ANGLE {
                    flags |= T2D_WARN;
                    break;
                }
            }
        }
    } else {
        return None;
    }
    Some(flags)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn lift(ligands: &[(f64, f64)], lifts: &[Lift]) -> Verdict {
        parity(ligands, lifts)
    }

    /// The laid breadth10 row 15 (oracle-recorded): the ring centres
    /// 3, 4 and the quaternary 5 read odd, odd, even.
    #[test]
    fn the_laid_ring_reads_the_recorded_three_centres() {
        // Centre 3: ethyl up, hash to 4 (east), ring to 7 (south-east).
        assert_eq!(
            lift(
                &[(0.0, 60.0), (60.0, 0.0), (52.0, -30.0)],
                &[Lift::Plane, Lift::Down, Lift::Plane]
            ),
            Verdict::Parity(1)
        );
        // Centre 4: the reversed hash is inert, wedge to 5, aryl south-east.
        assert_eq!(
            lift(
                &[(-60.0, 0.0), (60.0, 0.0), (52.0, -30.0)],
                &[Lift::Plane, Lift::Up, Lift::Plane]
            ),
            Verdict::Parity(1)
        );
        // Centre 5 (four ligands): the reversed wedge is inert, the
        // wedge to 6 carries the read.
        assert_eq!(
            lift(
                &[(-60.0, 0.0), (-52.0, -30.0), (52.0, -30.0), (720.0, 0.0)],
                &[Lift::Plane, Lift::Up, Lift::Plane, Lift::Plane]
            ),
            Verdict::Parity(2)
        );
    }

    /// A centre with no wedge of its own is undefined; a wiggly bond
    /// is unknown; a missing ligand position is undefined.
    #[test]
    fn an_unwedged_centre_is_undefined_and_a_wiggly_one_unknown() {
        assert_eq!(
            lift(
                &[(-60.0, 0.0), (60.0, 0.0), (52.0, -30.0)],
                &[Lift::Plane, Lift::Plane, Lift::Plane]
            ),
            Verdict::Undefined
        );
        assert_eq!(
            lift(
                &[(-60.0, 0.0), (60.0, 0.0), (52.0, -30.0)],
                &[Lift::Plane, Lift::Either, Lift::Plane]
            ),
            Verdict::Unknown
        );
        // A degenerate (zero) bond length voids the drawing.
        assert_eq!(
            lift(
                &[(0.0, 0.0), (60.0, 0.0), (52.0, -30.0)],
                &[Lift::Plane, Lift::Up, Lift::Plane]
            ),
            Verdict::Undefined
        );
    }

    /// The ambiguity test: two in-plane bonds in one line, or a wedge
    /// on a collinear pair, leave the centre undefined.
    #[test]
    fn collinear_in_plane_ligands_are_ambiguous() {
        // Wedge up with the two in-plane ligands at 180 degrees.
        assert_eq!(
            lift(
                &[(-60.0, 0.0), (60.0, 0.0), (0.0, 60.0)],
                &[Lift::Plane, Lift::Plane, Lift::Up]
            ),
            Verdict::Undefined
        );
        // Two adjacent Up wedges on a four-ligand centre: the original
        // reading says undefined.
        assert_eq!(
            lift(
                &[(-60.0, 0.0), (0.0, 60.0), (60.0, 0.0), (0.0, -60.0)],
                &[Lift::Up, Lift::Up, Lift::Plane, Lift::Plane]
            ),
            Verdict::Undefined
        );
        // The same two wedges apart: okay.
        assert_eq!(
            lift(
                &[(-60.0, 0.0), (0.0, 60.0), (60.0, 0.0), (0.0, -60.0)],
                &[Lift::Up, Lift::Plane, Lift::Up, Lift::Plane]
            ),
            Verdict::Parity(2)
        );
    }

    /// The identity-probe layout (bond lengths 75, oracle-recorded
    /// /m1 up and /m0 down): the added hydrogen's length rescales the
    /// ratio under the sp3 fix — without it the read were undefined.
    #[test]
    fn the_long_bond_probe_layout_reads_both_wedge_directions() {
        let up = lift(
            &[(-60.0, -45.0), (60.0, -45.0), (0.0, -55.0)],
            &[Lift::Plane, Lift::Up, Lift::Plane],
        );
        let down = lift(
            &[(-60.0, -45.0), (60.0, -45.0), (0.0, -55.0)],
            &[Lift::Plane, Lift::Down, Lift::Plane],
        );
        assert_eq!(up, Verdict::Parity(1));
        assert_eq!(down, Verdict::Parity(2));
    }

    #[test]
    fn a_planar_four_ligand_centre_is_undefined() {
        // A wedge carrying no z (every ligand in the plane) cannot speak.
        let ligands = [(1.0, 0.0), (0.0, 1.0), (-1.0, 0.0), (0.0, -1.0)];
        let lifts = [Lift::Plane, Lift::Plane, Lift::Plane, Lift::Plane];
        assert_eq!(lift(&ligands, &lifts), Verdict::Undefined);
    }
}
