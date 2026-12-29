//! Silhouettes of curved faces: the curves where the surface normal is perpendicular to the
//! direction of sight. Recognised cylinders and cones give exact lines and spheres an exact
//! circle; a ruled spline patch (of degree 1 one way) has one silhouette point on each of its
//! lines, found in closed form; other surfaces are contoured on a chart grid, each point refined
//! onto the curve, and the deviation of the chords from the curve is measured.

// Moved from SolidCraft's `crates/geom/src/hlr` as it was, so the move reads line for line against
// it: the pedantic restyling these would ask for waits for a change of its own. A comparison that
// is not true takes the refusing branch, so a NaN is refused too.
#![allow(
    clippy::neg_cmp_op_on_partial_ord,
    clippy::cast_lossless,
    clippy::single_match_else,
    clippy::manual_let_else,
    clippy::semicolon_if_nothing_returned,
    clippy::type_complexity,
    clippy::match_same_arms,
    clippy::items_after_statements,
    clippy::redundant_closure_for_method_calls,
    clippy::nonminimal_bool,
    clippy::option_if_let_else,
    clippy::map_unwrap_or,
    clippy::unnecessary_wraps,
    clippy::doc_markdown
)]

use super::curve::C3;
use super::surface::{Analytic, S3};
use super::trim::Trim;
use super::vec::V3;
use super::CurveAccuracy;
use crate::math::det;
use crate::math::Vec3;

const TAU: f64 = std::f64::consts::TAU;

pub(crate) struct Sil {
    pub curve: C3,
    pub acc: CurveAccuracy,
    /// Parameter ranges of `curve` that lie inside the face.
    pub ranges: Vec<[f64; 2]>,
    /// Parameters of `curve` where it passes from in front to behind on its own surface (see
    /// [`S3::rev_silhouette`]): its visibility can change there with no crossing to cut it at.
    pub turns: Vec<f64>,
}

/// A strip of a plane where a straight silhouette is suppressed, for example where a cut
/// on either side of a section jog hides an apparent contour between the cut faces.
#[derive(Clone)]
pub struct SilhouetteClip {
    pub(super) origin: Vec3,
    along: Vec3,
    up: Vec3,
    normal: Vec3,
    width: f64,
    heights: Vec<[f64; 2]>,
    tolerance: f64,
}

impl SilhouetteClip {
    /// An estimate of the heap the clip holds, itself included.
    pub(crate) fn heap_bytes(&self) -> usize {
        size_of::<SilhouetteClip>() + self.heights.capacity() * size_of::<[f64; 2]>()
    }
}

impl SilhouetteClip {
    /// The strip spans from `start` to `end` along its base, and across sorted disjoint
    /// `heights` along `up`. The two directions must be perpendicular.
    #[must_use]
    pub fn new(
        start: Vec3,
        end: Vec3,
        up: Vec3,
        heights: Vec<[f64; 2]>,
        tolerance: f64,
    ) -> Option<Self> {
        let base = end - start;
        let along = base.normalized()?;
        let up = up.normalized()?;
        if along.dot(up).abs() > 1e-9
            || !(tolerance.is_finite() && tolerance >= 0.0)
            || !heights
                .iter()
                .all(|&[lo, hi]| lo.is_finite() && hi.is_finite() && lo < hi)
            || !heights
                .windows(2)
                .all(|w| matches!(w, [[_, hi], [lo, _]] if hi <= lo))
        {
            return None;
        }
        Some(Self {
            origin: start,
            along,
            up,
            normal: along.cross(up),
            width: base.len(),
            heights,
            tolerance,
        })
    }

    /// Keep the parts of a line's sorted, disjoint parameter ranges that fall outside the
    /// strip. Parameters run from 0 at `a` to 1 at `b`, with all ranges inside [0, 1].
    #[must_use]
    pub fn remaining(&self, a: Vec3, b: Vec3, ranges: Vec<[f64; 2]>) -> Vec<[f64; 2]> {
        if ranges.is_empty() {
            return ranges;
        }
        let (a, b) = (a - self.origin, b - self.origin);
        if !(self.normal.dot(a).abs() <= self.tolerance
            && self.normal.dot(b).abs() <= self.tolerance)
        {
            return ranges;
        }
        let local = |p: Vec3| Vec3::new(0.0, self.along.dot(p), self.up.dot(p));
        let (p, d) = (local(a), local(b - a));
        let len = (b - a).len();
        if !(len.is_finite() && len > 0.) {
            return ranges;
        }
        let tol = self.tolerance;
        let mut cuts: Vec<_> = self
            .heights
            .iter()
            .filter_map(|&[lo, hi]| {
                let low = Vec3::new(0.0, -tol, lo);
                let high = Vec3::new(0.0, self.width + tol, hi);
                super::slab(p, d, low, high).filter(|&[lo, hi]| lo < hi)
            })
            .collect();
        if cuts.is_empty() {
            return ranges;
        }
        // The heights map to parameters in reverse order when the silhouette runs down.
        if d.z < 0.0 {
            cuts.reverse();
        }
        let eps = tol / len;
        let mut kept = Vec::new();
        for [lo, hi] in ranges {
            let first = cuts.partition_point(|&[_, end]| end <= lo);
            if cuts.get(first).is_none_or(|&[start, _]| start >= hi) {
                kept.push([lo, hi]);
                continue;
            }
            let mut cursor = lo;
            for &[a, b] in cuts
                .iter()
                .skip(first)
                .take_while(|&&[start, _]| start < hi)
            {
                if a > cursor + eps {
                    kept.push([cursor, a]);
                }
                cursor = cursor.max(b);
            }
            if hi > cursor + eps {
                kept.push([cursor, hi]);
            }
        }
        kept
    }
}

fn perp(a: Vec3) -> Vec3 {
    a.any_perp().normalized().unwrap_or(Vec3::new(1., 0., 0.))
}

/// Axial extent of the faces' boundaries relative to `p` along `a`.
fn extent(parts: &[(&S3, &Trim)], p: Vec3, a: Vec3) -> (f64, f64) {
    parts
        .iter()
        .flat_map(|(_, trim)| {
            // Every sample of the boundary: each chord's start, and each chord's end.
            let mut points = trim.chord_starts();
            points.extend(trim.boundary_chords().map(|(_, end)| end));
            points
        })
        .fold((f64::MAX, f64::MIN), |(lo, hi), q| {
            let t = (q - p).dot(a);
            (lo.min(t), hi.max(t))
        })
}

/// Silhouettes of a set of faces on one surface (`parts`: each face's chart and trim, all
/// recognised as `an`): traced once and kept where they lie on any of the faces, so a
/// silhouette along a seam between them is one curve. `stop` is asked before each face a
/// curve is trimmed to; once it answers true the work ends and `out` is incomplete.
pub(crate) fn silhouettes(
    parts: &[(&S3, &Trim)],
    an: Analytic,
    d: Vec3,
    out: &mut Vec<Sil>,
    stop: &dyn Fn() -> bool,
) {
    let Some(&(s, trim)) = parts.first() else {
        return;
    };
    // Each face's boundary samples, taken once for all the curves trimmed to it.
    let starts: Vec<std::cell::OnceCell<Vec<Vec3>>> =
        parts.iter().map(|_| std::cell::OnceCell::new()).collect();
    let mut push = |curve: C3, acc: CurveAccuracy, turns: Vec<f64>| {
        // A traced curve's chords stand up to their deviation off the surface.
        let slack = match acc {
            CurveAccuracy::Sampled {
                max_sample_deviation_mm: dev,
            } => dev,
            _ => 0.,
        };
        let mut ranges: Vec<[f64; 2]> = Vec::new();
        for ((s, trim), starts) in parts.iter().zip(&starts) {
            if stop() {
                return;
            }
            let starts = starts.get_or_init(|| trim.chord_starts());
            ranges.extend(inside_ranges(&curve, s, trim, starts, slack));
        }
        ranges.sort_by(|a, b| a[0].total_cmp(&b[0]));
        let [t0, t1] = curve.domain();
        let mut merged: Vec<[f64; 2]> = Vec::new();
        for r in ranges {
            match merged.last_mut() {
                Some(last) if r[0] <= last[1] + 1e-12 * (t1 - t0) => last[1] = last[1].max(r[1]),
                _ => merged.push(r),
            }
        }
        if !merged.is_empty() {
            out.push(Sil {
                curve,
                acc,
                ranges: merged,
                turns,
            });
        }
    };
    match an {
        Analytic::Plane => {}
        Analytic::Cylinder { p, a, r } => {
            let Some(m) = a.cross(d).normalized() else {
                return;
            };
            let (t0, t1) = extent(parts, p, a);
            if !(t1 > t0) {
                return;
            }
            for side in [1., -1.] {
                let base = p + m * (r * side);
                push(
                    C3::Line {
                        a: base + a * t0,
                        b: base + a * t1,
                    },
                    CurveAccuracy::Analytic,
                    Vec::new(),
                );
            }
        }
        Analytic::Cone { apex, a, half } => {
            let e1 = perp(a);
            let e2 = a.cross(e1);
            let (da, d1, d2) = (d.dot(a), d.dot(e1), d.dot(e2));
            let rho = (d1 * d1 + d2 * d2).sqrt();
            if rho <= 1e-12 {
                return;
            }
            let c = det::tan(half) * da / rho;
            if c.abs() > 1. {
                return;
            }
            let phid = det::atan2(d2, d1);
            let (h0, h1) = extent(parts, apex, a);
            let (t0, t1) = (h0.max(0.) / det::cos(half), h1.max(0.) / det::cos(half));
            if !(t1 > t0) {
                return;
            }
            for sign in [1., -1.] {
                let phi = phid + sign * det::acos(c);
                let g =
                    a * det::cos(half) + (e1 * det::cos(phi) + e2 * det::sin(phi)) * det::sin(half);
                push(
                    C3::Line {
                        a: apex + g * t0,
                        b: apex + g * t1,
                    },
                    CurveAccuracy::Analytic,
                    Vec::new(),
                );
            }
        }
        Analytic::Sphere { c, r } => {
            let x = perp(d);
            let y = d.cross(x);
            push(
                C3::Arc {
                    o: c,
                    x,
                    y,
                    r: [r, r],
                    range: [0., TAU],
                },
                CurveAccuracy::Analytic,
                Vec::new(),
            );
        }
        Analytic::Torus { .. } | Analytic::Other => {
            // Several faces of one torus may each hold part of its silhouette: trace it on the
            // whole torus then, both its sheets where the tube crosses the axis (each face's own
            // chart keeps what lies on it). One face keeps its own chart (finer along a narrow strip).
            let whole = if parts.len() > 1 {
                S3::from_analytic(&an, [0., TAU], Vec3::ZERO)
            } else {
                None
            };
            let s = whole.as_ref().unwrap_or(s);
            let traced = if matches!(s, S3::Rev(_)) {
                s.rev_silhouette(d)
            } else {
                let flat = if let Some((k, strips, breaks)) = s.ruled() {
                    ruled(s, trim, d, k, &strips, &breaks)
                } else {
                    contour(s, trim, d)
                };
                flat.into_iter()
                    .map(|(curve, dev)| (curve, dev, Vec::new()))
                    .collect()
            };
            for (curve, dev, turns) in traced {
                // An exact curve: a circle, or a revolution's profile turned onto its outline.
                let acc = if dev == 0.
                    && matches!(curve, C3::Arc { .. } | C3::Line { .. } | C3::Spline { .. })
                {
                    CurveAccuracy::Analytic
                } else {
                    CurveAccuracy::Sampled {
                        max_sample_deviation_mm: dev,
                    }
                };
                push(curve, acc, turns);
            }
        }
    }
}

/// How far a face's surface may lie from the surface its silhouette set is traced on: rounding,
/// 1e-13 of the face's boundary size plus its coordinates (faces join a set when their
/// recognised surfaces agree to 1e-13). Only that close does a ray along the set's silhouette
/// leave the face within the own-face margin (1e-6 of the size): a surface `e` away is crossed
/// about `sqrt(2 R e)` along the ray.
pub(crate) fn join_tol(trim: &Trim) -> f64 {
    1e-13 * (1. + (trim.hi - trim.lo).len()) + 1e-15 * trim.lo.len().max(trim.hi.len())
}

/// Parameter ranges of `c` whose points are inside the face, transitions found by bisection.
/// `slack` is how far the curve itself may stand off the surface (a traced curve's chords).
/// `starts` are the face's boundary samples ([`Trim::chord_starts`]).
pub(crate) fn inside_ranges(
    c: &C3,
    s: &S3,
    trim: &Trim,
    starts: &[Vec3],
    slack: f64,
) -> Vec<[f64; 2]> {
    let [t0, t1] = c.domain();
    let n = 256;
    let mut hint = None;
    // The face is closed: a silhouette along its boundary (a seam between two faces of one
    // surface, which is not drawn as an edge) is inside. Off the patch is outside: the inversion
    // clamps to the chart's domain.
    let tol = 2. * trim.chord_error + 1e-9 * (1. + (trim.hi - trim.lo).len());
    let on_patch = tol + 2. * join_tol(trim) + 2. * slack;
    let state = |t: f64, hint: &mut Option<[f64; 2]>| -> bool {
        let p = c.at(t);
        let uv = s.inverse(p, *hint);
        *hint = uv;
        let Some(uv) = uv else { return false };
        match trim.contains(uv) {
            _ if s.point(uv).dist(p) > on_patch => false,
            Some(true) => true,
            Some(false) => trim.near(p, tol),
            None => false,
        }
    };
    // Uniform samples, plus the parameters nearest to the face's boundary points: an in-face
    // interval is bounded by boundary crossings, so a narrow one between two uniform samples
    // still gets samples on both of its sides.
    let mut ts: Vec<f64> = (0..=n)
        .map(|i| t0 + (t1 - t0) * i as f64 / n as f64)
        .collect();
    let near = 0.02 * (trim.hi - trim.lo).len();
    let closest = Closest::new(c);
    // A boundary point further than `near` from the box of a line or polyline is further from
    // the curve too (to a hair, for rounding): it is passed over unmeasured.
    let reach = near * (1. + 1e-9) + 1e-12 * (1. + (trim.hi - trim.lo).len());
    let bounds = match c {
        C3::Line { a, b } => Some((a.min(*b), a.max(*b))),
        C3::Polyline(pts) => pts.split_first().map(|(first, rest)| {
            rest.iter()
                .fold((*first, *first), |(lo, hi), p| (lo.min(*p), hi.max(*p)))
        }),
        _ => None,
    };
    ts.extend(
        starts
            .iter()
            .step_by(4)
            .filter(|q| bounds.is_none_or(|(lo, hi)| box_dist(**q, lo, hi) <= reach))
            .filter_map(|q| closest.param(*q).filter(|t| c.at(*t).dist(*q) <= near)),
    );
    ts.retain(|t| *t >= t0 && *t <= t1);
    ts.sort_by(f64::total_cmp);
    ts.dedup_by(|a, b| (*a - *b).abs() <= 1e-12 * (t1 - t0));
    let mut hints = Vec::new();
    let states: Vec<bool> = ts
        .iter()
        .map(|t| {
            let st = state(*t, &mut hint);
            hints.push(hint);
            st
        })
        .collect();
    let mut out = Vec::new();
    let mut start: Option<f64> = None;
    for i in 0..ts.len() {
        let (Some(&t), Some(&inside)) = (ts.get(i), states.get(i)) else {
            continue;
        };
        let prev = i.checked_sub(1).and_then(|j| states.get(j).copied());
        if prev.is_some_and(|p| p != inside) {
            let (mut lo, mut hi) = (ts.get(i - 1).copied().unwrap_or(t), t);
            let near = hints.get(i).copied().flatten();
            for _ in 0..50 {
                let mid = 0.5 * (lo + hi);
                let mut h = near;
                if state(mid, &mut h) == inside {
                    hi = mid;
                } else {
                    lo = mid;
                }
            }
            let edge = 0.5 * (lo + hi);
            if inside {
                start = Some(edge);
            } else if let Some(s0) = start.take() {
                out.push([s0, edge]);
            }
        } else if i == 0 && inside {
            start = Some(t);
        }
    }
    if let Some(s0) = start {
        out.push([s0, t1]);
    }
    out.retain(|r| r[1] - r[0] > 1e-12 * (t1 - t0));
    out
}

/// The parameter of the point of `c` nearest to `p` (lines and arcs exactly, polylines at a
/// vertex), when `p` projects inside the curve's domain.
/// Chords of a polyline per block of [`Closest`].
const BLOCK: usize = 16;
/// Blocks per group of [`Closest`].
const GROUP: usize = 16;

/// [`closest_param`] for many points on one curve, with the same answers: a polyline's chords
/// are boxed in blocks of [`BLOCK`] and the blocks in groups of [`GROUP`]. The block nearest the
/// point is looked at first, and then every block or group whose box lies further from the point
/// than the nearest chord found so far is passed over (none of its chords can be nearer). Of
/// chords equally near, the first is kept, as [`closest_param`] keeps it.
pub(crate) struct Closest<'c> {
    c: &'c C3,
    /// Each block's first chord and its box, padded for rounding; empty for any other curve
    /// and for a polyline with a point that is not finite.
    blocks: Vec<(usize, Vec3, Vec3)>,
    /// Each group's box.
    groups: Vec<(Vec3, Vec3)>,
}

/// The box `a` grown to hold `b`.
fn grown(a: Option<&mut (Vec3, Vec3)>, b: (Vec3, Vec3)) -> Option<(Vec3, Vec3)> {
    match a {
        Some(a) => {
            *a = (a.0.min(b.0), a.1.max(b.1));
            None
        }
        None => Some(b),
    }
}

impl<'c> Closest<'c> {
    pub(crate) fn new(c: &'c C3) -> Closest<'c> {
        let mut blocks: Vec<(usize, Vec3, Vec3)> = Vec::new();
        let mut groups: Vec<(Vec3, Vec3)> = Vec::new();
        if let C3::Polyline(pts) = c {
            if pts.iter().all(|p| p.is_finite()) {
                for (i, w) in pts.windows(2).enumerate() {
                    let (Some(a), Some(b)) = (w.first(), w.get(1)) else {
                        continue;
                    };
                    let (lo, hi) = (a.min(*b), a.max(*b));
                    match blocks.last_mut() {
                        Some(last) if i % BLOCK != 0 => {
                            last.1 = last.1.min(lo);
                            last.2 = last.2.max(hi);
                        }
                        _ => blocks.push((i, lo, hi)),
                    }
                }
                // A chord's nearest point is computed with rounding: it may sit a hair outside
                // the box of its ends.
                for (_, lo, hi) in &mut blocks {
                    let big = |v: Vec3| v.x.abs().max(v.y.abs()).max(v.z.abs());
                    let pad = 1e-9 * (1. + big(*lo).max(big(*hi)));
                    *lo -= Vec3::new(pad, pad, pad);
                    *hi += Vec3::new(pad, pad, pad);
                }
                for (k, (_, lo, hi)) in blocks.iter().enumerate() {
                    let last = if k % GROUP == 0 {
                        None
                    } else {
                        groups.last_mut()
                    };
                    if let Some(new) = grown(last, (*lo, *hi)) {
                        groups.push(new);
                    }
                }
            }
        }
        Closest { c, blocks, groups }
    }

    /// [`closest_param`] of `p`.
    pub(crate) fn param(&self, p: Vec3) -> Option<f64> {
        let C3::Polyline(pts) = self.c else {
            return closest_param(self.c, p);
        };
        if self.blocks.is_empty() || !p.is_finite() {
            return closest_param(self.c, p);
        }
        // The nearest chord so far: its index, parameter and distance.
        let mut best: Option<(usize, f64, f64)> = None;
        let scan = |k: usize, best: &mut Option<(usize, f64, f64)>| {
            let Some((start, _, _)) = self.blocks.get(k) else {
                return;
            };
            let end = start.saturating_add(BLOCK + 1).min(pts.len());
            let Some(run) = pts.get(*start..end) else {
                return;
            };
            for (j, w) in run.windows(2).enumerate() {
                let i = *start + j;
                let Some((t, d)) = chord_param(i, w, p) else {
                    continue;
                };
                if best.is_none_or(|(bi, _, bd)| d.total_cmp(&bd).then(i.cmp(&bi)).is_lt()) {
                    *best = Some((i, t, d));
                }
            }
        };
        let far = |lo: Vec3, hi: Vec3, best: &Option<(usize, f64, f64)>| {
            best.is_some_and(|(_, _, d)| box_dist(p, lo, hi) > d)
        };
        let blocks_of = |g: usize| {
            let first = g.saturating_mul(GROUP);
            first..first.saturating_add(GROUP).min(self.blocks.len())
        };
        // A near chord first, so that most boxes are passed over.
        let nearest = |range: std::ops::Range<usize>,
                       boxes: &dyn Fn(usize) -> Option<(Vec3, Vec3)>| {
            range
                .filter_map(|k| boxes(k).map(|(lo, hi)| (box_dist(p, lo, hi), k)))
                .min_by(|a, b| a.0.total_cmp(&b.0))
                .map(|(_, k)| k)
        };
        let group_box = |g: usize| self.groups.get(g).copied();
        let block_box = |k: usize| self.blocks.get(k).map(|(_, lo, hi)| (*lo, *hi));
        if let Some(g) = nearest(0..self.groups.len(), &group_box) {
            if let Some(k) = nearest(blocks_of(g), &block_box) {
                scan(k, &mut best);
            }
        }
        for (g, (glo, ghi)) in self.groups.iter().enumerate() {
            if far(*glo, *ghi, &best) {
                continue;
            }
            for k in blocks_of(g) {
                let Some((lo, hi)) = block_box(k) else {
                    continue;
                };
                if !far(lo, hi, &best) {
                    scan(k, &mut best);
                }
            }
        }
        best.map(|(_, t, _)| t)
    }
}

/// How far `p` is from the box `lo`..`hi`.
fn box_dist(p: Vec3, lo: Vec3, hi: Vec3) -> f64 {
    let gap = |v: f64, a: f64, b: f64| (a - v).max(v - b).max(0.);
    Vec3::new(
        gap(p.x, lo.x, hi.x),
        gap(p.y, lo.y, hi.y),
        gap(p.z, lo.z, hi.z),
    )
    .len()
}

/// The parameter of the point of chord `i` (its ends `w`) nearest `p`, and how far it is.
fn chord_param(i: usize, w: &[Vec3], p: Vec3) -> Option<(f64, f64)> {
    let (a, b) = (*w.first()?, *w.get(1)?);
    let e = b - a;
    let f = if e.len2() > 0. {
        ((p - a).dot(e) / e.len2()).clamp(0., 1.)
    } else {
        0.
    };
    Some((i as f64 + f, (a + e * f).dist(p)))
}

pub(crate) fn closest_param(c: &C3, p: Vec3) -> Option<f64> {
    match c {
        C3::Line { a, b } => {
            let e = *b - *a;
            let l2 = e.len2();
            (l2 > 0.).then(|| ((p - *a).dot(e) / l2).clamp(0., 1.))
        }
        C3::Arc { o, x, y, r, range } => {
            let w = p - *o;
            let t = det::atan2(w.dot(*y) / r[1], w.dot(*x) / r[0]);
            // The turn of t that falls in the range, if any.
            let k = ((range[0] - t) / TAU).ceil();
            let t = t + k * TAU;
            (t <= range[1]).then_some(t)
        }
        // The nearest point on any chord, not just the nearest vertex: a face narrower than
        // the chords still gets parameters inside it.
        C3::Polyline(pts) => pts
            .windows(2)
            .enumerate()
            .filter_map(|(i, w)| chord_param(i, w, p))
            .min_by(|x, y| x.1.total_cmp(&y.1))
            .map(|(t, _)| t),
        C3::Spline { .. } => None,
    }
}

/// Samples of the parameter along a ruled strip's boundary curves per knot span of it.
const RULED_SAMPLES: usize = 16;
/// Most halvings of a ruled silhouette's chord.
const RULED_HALVINGS: usize = 16;
/// Most points of one ruled silhouette.
const RULED_POINTS: usize = 1 << 16;

/// Silhouettes of a ruled spline patch ([`S3::ruled`]), exactly, strip by strip. On a strip the
/// point at `x` along and `s` across is `A(x) + s (B(x) - A(x))` (its boundary curves `A`, `B`,
/// reparametrised across the strip: the patch's weights only move a point along its line), so
/// its normal `(A' + s (B' - A')) x (B - A)` is linear in `s`, and so is `normal . d`:
/// `(1 - s) g0(x) + s g1(x)` with `g0 = (A' x (B - A)) . d` and `g1 = (B' x (B - A)) . d`. Each
/// line holds one silhouette point, at `s = g0 / (g0 - g1)`, where `g0` and `g1` have opposite
/// signs; the silhouette runs from where one of them is zero (a strip's side) to where one is
/// zero again (or the chart box ends), and where both are zero at once (a developable strip:
/// the tangent plane is one along the line) the whole line is the silhouette. The zeros of
/// `g0` and `g1` are found by bisection between samples ([`RULED_SAMPLES`] per knot span), each
/// run is sampled on the same parameters, and chords are halved until their middle's exact point
/// is within 1e-5 of the face's size of them; the largest such distance is the deviation.
fn ruled(s: &S3, trim: &Trim, d: Vec3, k: usize, strips: &[f64], breaks: &[f64]) -> Vec<(C3, f64)> {
    let Some((lo, hi)) = trim.uv_bounds() else {
        return Vec::new();
    };
    let dom = s.domain();
    let x = 1 - k;
    let (Some(dx), Some(&lx), Some(&hx)) = (dom.get(x), lo.get(x), hi.get(x)) else {
        return Vec::new();
    };
    let (x0, x1) = (lx.max(dx[0]), hx.min(dx[1]));
    if !(x1 > x0) {
        return Vec::new();
    }
    let size = (trim.hi - trim.lo).len();
    let target = 1e-5 * size;
    let uv = |a: f64, y: f64| if k == 1 { [a, y] } else { [y, a] };
    let along = |a: f64, y: f64| {
        let (su, sv) = s.partials(uv(a, y));
        if k == 1 {
            su
        } else {
            sv
        }
    };
    // The chart closes on itself along the strips' direction (a closed spline's seam).
    let close = 1e-9 * (1. + size);
    let closed = strips
        .iter()
        .all(|y| s.point(uv(x0, *y)).dist(s.point(uv(x1, *y))) <= close);
    let mut out = Vec::new();
    for w in strips.windows(2) {
        let (Some(&y0), Some(&y1)) = (w.first(), w.get(1)) else {
            continue;
        };
        // The strip's two boundary curves and the signs that place its silhouette.
        let g = |a: f64| -> Option<(f64, f64, Vec3, Vec3)> {
            let (pa, pb) = (s.point(uv(a, y0)), s.point(uv(a, y1)));
            let e = pb - pa;
            let (g0, g1) = (along(a, y0).cross(e).dot(d), along(a, y1).cross(e).dot(d));
            (g0.is_finite() && g1.is_finite() && pa.is_finite() && pb.is_finite())
                .then_some((g0, g1, pa, pb))
        };
        let point = |a: f64| -> Option<Vec3> {
            let (g0, g1, pa, pb) = g(a)?;
            let t = if g0 == g1 {
                0.
            } else {
                (g0 / (g0 - g1)).clamp(0., 1.)
            };
            Some(pa + (pb - pa) * t)
        };
        // Sample parameters: the knots in the chart box and RULED_SAMPLES per span between.
        let mut xs: Vec<f64> = Vec::new();
        let cuts: Vec<f64> = std::iter::once(x0)
            .chain(breaks.iter().copied().filter(|b| *b > x0 && *b < x1))
            .chain(std::iter::once(x1))
            .collect();
        for c in cuts.windows(2) {
            let (Some(&a), Some(&b)) = (c.first(), c.get(1)) else {
                continue;
            };
            for i in 0..RULED_SAMPLES {
                xs.push(a + (b - a) * i as f64 / RULED_SAMPLES as f64);
            }
        }
        xs.push(x1);
        let Some(vals) = xs.iter().map(|a| g(*a)).collect::<Option<Vec<_>>>() else {
            continue;
        };
        // Where g0 (j = 0) or g1 (1) changes sign, by bisection.
        let root = |a: f64, b: f64, j: usize| {
            let f = |t: f64| g(t).map(|v| if j == 0 { v.0 } else { v.1 });
            let (mut lo, mut hi) = (a, b);
            let pos = f(a).is_some_and(|v| v > 0.);
            for _ in 0..60 {
                let mid = 0.5 * (lo + hi);
                match f(mid) {
                    Some(v) if (v > 0.) == pos => lo = mid,
                    Some(_) => hi = mid,
                    None => break,
                }
            }
            0.5 * (lo + hi)
        };
        let side = |v: &(f64, f64, Vec3, Vec3)| [v.0 > 0., v.1 > 0.];
        // Events: (parameter, which sign flips), in order.
        let mut events: Vec<(f64, usize)> = Vec::new();
        for (i, (va, vb)) in vals.iter().zip(vals.iter().skip(1)).enumerate() {
            let (Some(&a), Some(&b)) = (xs.get(i), xs.get(i + 1)) else {
                continue;
            };
            let (sa, sb) = (side(va), side(vb));
            let mut here: Vec<(f64, usize)> = (0..2)
                .filter(|j| sa.get(*j) != sb.get(*j))
                .map(|j| (root(a, b, j), j))
                .collect();
            here.sort_by(|p, q| p.0.total_cmp(&q.0));
            events.extend(here);
        }
        // The runs where the signs differ, between events, and lines where both flip at once
        // with equal signs on either side.
        let eps = 1e-12 * (x1 - x0);
        let opposite = |sg: [bool; 2]| sg[0] != sg[1];
        let Some(first) = vals.first() else {
            continue;
        };
        let mut signs = side(first);
        let mut runs: Vec<[f64; 2]> = Vec::new();
        let mut start = opposite(signs).then_some(x0);
        let mut i = 0;
        while let Some(&(at, j)) = events.get(i) {
            // Flips at one parameter, to rounding, are one event.
            let mut flips = vec![j];
            while let Some(&(next, jn)) = events.get(i + flips.len()) {
                if next - at > eps {
                    break;
                }
                flips.push(jn);
            }
            i += flips.len();
            let before = signs;
            for f in &flips {
                if let Some(sg) = signs.get_mut(*f) {
                    *sg = !*sg;
                }
            }
            match (opposite(before), opposite(signs)) {
                (false, true) => start = Some(at),
                (true, false) => {
                    if let Some(a) = start.take() {
                        runs.push([a, at]);
                    }
                }
                (false, false) if before != signs => {
                    // Both flipped together: the line itself.
                    if let Some((_, _, pa, pb)) = g(at) {
                        if pa.dist(pb) > 0. {
                            out.push((C3::Line { a: pa, b: pb }, 0.));
                        }
                    }
                }
                _ => {}
            }
        }
        if let Some(a) = start {
            runs.push([a, x1]);
        }
        // Each run sampled, its chords halved until they stand within the target of the curve.
        let mut traced: Vec<(Vec<(f64, Vec3)>, f64)> = Vec::new();
        for [a, b] in runs {
            let mut pts: Vec<(f64, Vec3)> = std::iter::once(a)
                .chain(xs.iter().copied().filter(|t| *t > a && *t < b))
                .chain(std::iter::once(b))
                .filter_map(|t| point(t).map(|p| (t, p)))
                .collect();
            let mut dev = 0f64;
            for _ in 0..RULED_HALVINGS {
                let mut next = Vec::new();
                let mut split = false;
                dev = 0.;
                for (pa, pb) in pts.iter().zip(pts.iter().skip(1)) {
                    next.push(*pa);
                    let m = 0.5 * (pa.0 + pb.0);
                    let Some(q) = point(m) else {
                        continue;
                    };
                    let off = q.dist_to_segment(pa.1, pb.1);
                    if off > target && pts.len() + next.len() < RULED_POINTS {
                        next.push((m, q));
                        split = true;
                    } else {
                        dev = dev.max(off);
                    }
                }
                if let Some(last) = pts.last() {
                    next.push(*last);
                }
                pts = next;
                if !split {
                    break;
                }
            }
            if pts.len() >= 2 {
                traced.push((pts, dev));
            }
        }
        // Across a closed chart's seam a run that ends at its end goes on from its start.
        if closed && traced.len() >= 2 {
            let joins = traced
                .first()
                .and_then(|(p, _)| p.first())
                .is_some_and(|q| q.0 <= x0)
                && traced
                    .last()
                    .and_then(|(p, _)| p.last())
                    .is_some_and(|q| q.0 >= x1);
            if joins {
                let mut runs = std::mem::take(&mut traced).into_iter();
                let head = runs.next();
                traced = runs.collect();
                if let (Some((head, dh)), Some((tail, dt))) = (head, traced.last_mut()) {
                    tail.extend(head.into_iter().skip(1));
                    *dt = dt.max(dh);
                }
            }
        }
        for (pts, dev) in traced {
            out.push((C3::Polyline(pts.into_iter().map(|(_, p)| p).collect()), dev));
        }
    }
    out
}

/// Zero set of `normal . d` on a chart grid over the face's chart box, carried across a closed
/// end of the chart (a seam) as across any other grid line.
fn contour(s: &S3, trim: &Trim, d: Vec3) -> Vec<(C3, f64)> {
    let Some((lo, hi)) = trim.uv_bounds() else {
        return Vec::new();
    };
    let dom = s.domain();
    let lo = [lo[0].max(dom[0][0]), lo[1].max(dom[1][0])];
    let hi = [hi[0].min(dom[0][1]), hi[1].min(dom[1][1])];
    if !(hi[0] > lo[0] && hi[1] > lo[1]) {
        return Vec::new();
    }
    let g = 128usize;
    let uv = |i: usize, j: usize| {
        [
            lo[0] + (hi[0] - lo[0]) * i as f64 / g as f64,
            lo[1] + (hi[1] - lo[1]) * j as f64 / g as f64,
        ]
    };
    // Whether the chart closes on itself across the grid in u (k = 0) or v (1): its two end
    // lines are one line on the surface (a closed spline's seam), to rounding of the face's
    // size. Across such a seam the contour carries on from one end of the chart to the other.
    let size = 1e-9 * (1. + (trim.hi - trim.lo).len());
    let closes = |k: usize| {
        (0..=g).all(|m| {
            let (a, b) = if k == 0 {
                (uv(0, m), uv(g, m))
            } else {
                (uv(m, 0), uv(m, g))
            };
            s.point(a).dist(s.point(b)) <= size
        })
    };
    let closed = [closes(0), closes(1)];
    // A chart point past a closed end, brought round to the point it is on the surface.
    let wrap = |p: [f64; 2]| {
        let mut q = p;
        for (k, x) in q.iter_mut().enumerate() {
            let (Some(&c), Some(&a), Some(&b)) = (closed.get(k), lo.get(k), hi.get(k)) else {
                continue;
            };
            if c && *x < a {
                *x += b - a;
            } else if c && *x > b {
                *x -= b - a;
            }
        }
        q
    };
    let f = |p: [f64; 2]| s.normal(wrap(p)).map_or(f64::NAN, |n| n.dot(d));
    let mut vals: Vec<f64> = (0..=g)
        .flat_map(|j| (0..=g).map(move |i| (i, j)))
        .map(|(i, j)| f(uv(i, j)))
        .collect();
    // On a closed end the samples at the two ends are one point, and take one value: the
    // chart's normals there are one-sided and differ by rounding, so a silhouette along the
    // seam, where `normal . d` is zero, would be seen changing sign on neither side. With one
    // value it changes sign on exactly one side of the seam and is traced there.
    for (k, _) in closed.iter().enumerate().filter(|(_, c)| **c) {
        for m in 0..=g {
            let (from, to) = if k == 0 {
                (m * (g + 1), m * (g + 1) + g)
            } else {
                (m, g * (g + 1) + m)
            };
            if let Some(v) = vals.get(from).copied() {
                if let Some(slot) = vals.get_mut(to) {
                    *slot = v;
                }
            }
        }
    }
    let vals = vals;
    let val = |i: usize, j: usize| vals.get(j * (g + 1) + i).copied().unwrap_or(f64::NAN);
    let zero = |a: [f64; 2], b: [f64; 2], fa: f64| -> [f64; 2] {
        let (mut lo, mut hi, mut flo) = (a, b, fa);
        for _ in 0..50 {
            let m = [0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1])];
            let fm = f(m);
            if fm.is_nan() {
                break;
            }
            if (fm > 0.) == (flo > 0.) {
                lo = m;
                flo = fm;
            } else {
                hi = m;
            }
        }
        [0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1])]
    };
    // Edge ids: horizontal (i,j)-(i+1,j) = 2k, vertical (i,j)-(i,j+1) = 2k+1, k = j*(g+1)+i.
    let mut points = std::collections::BTreeMap::new();
    let mut crossing = |id: usize, a: (usize, usize), b: (usize, usize)| -> Option<usize> {
        let (fa, fb) = (val(a.0, a.1), val(b.0, b.1));
        if fa.is_nan() || fb.is_nan() || (fa > 0.) == (fb > 0.) {
            return None;
        }
        points
            .entry(id)
            .or_insert_with(|| zero(uv(a.0, a.1), uv(b.0, b.1), fa));
        Some(id)
    };
    let mut links: std::collections::BTreeMap<usize, Vec<usize>> =
        std::collections::BTreeMap::new();
    for j in 0..g {
        for i in 0..g {
            let k = |i: usize, j: usize| j * (g + 1) + i;
            let e = [
                crossing(2 * k(i, j), (i, j), (i + 1, j)),
                crossing(2 * k(i + 1, j) + 1, (i + 1, j), (i + 1, j + 1)),
                crossing(2 * k(i, j + 1), (i, j + 1), (i + 1, j + 1)),
                crossing(2 * k(i, j) + 1, (i, j), (i, j + 1)),
            ];
            let found: Vec<usize> = e.iter().flatten().copied().collect();
            let pairs: Vec<(usize, usize)> = match found.as_slice() {
                [a, b] => vec![(*a, *b)],
                [a, b, c, dd] => {
                    let centre = f([
                        0.5 * (uv(i, j)[0] + uv(i + 1, j)[0]),
                        0.5 * (uv(i, j)[1] + uv(i, j + 1)[1]),
                    ]);
                    if (centre > 0.) == (val(i, j) > 0.) {
                        vec![(*a, *b), (*c, *dd)]
                    } else {
                        vec![(*a, *dd), (*b, *c)]
                    }
                }
                _ => Vec::new(),
            };
            for (a, b) in pairs {
                links.entry(a).or_default().push(b);
                links.entry(b).or_default().push(a);
            }
        }
    }
    // Chain the links into polylines.
    let mut used = std::collections::BTreeSet::new();
    let mut chains = Vec::new();
    let starts: Vec<usize> = links
        .iter()
        .filter(|(_, v)| v.len() == 1)
        .map(|(k, _)| *k)
        .chain(links.keys().copied())
        .collect();
    for s0 in starts {
        if used.contains(&s0) {
            continue;
        }
        let mut chain = vec![s0];
        used.insert(s0);
        let mut cur = s0;
        while let Some(next) = links
            .get(&cur)
            .and_then(|v| v.iter().find(|n| !used.contains(*n)).copied())
        {
            used.insert(next);
            chain.push(next);
            cur = next;
        }
        // Close loops back to their start.
        if chain.len() > 2 && links.get(&cur).is_some_and(|v| v.contains(&s0)) {
            chain.push(s0);
        }
        if chain.len() >= 2 {
            chains.push(chain);
        }
    }
    let mut out = Vec::new();
    for chain in chains {
        let uvs: Vec<[f64; 2]> = chain
            .iter()
            .filter_map(|id| points.get(id).copied())
            .collect();
        let pts: Vec<Vec3> = uvs.iter().map(|p| s.point(wrap(*p))).collect();
        // Deviation: refine each chord's midpoint onto the curve across the chord.
        let mut dev = 0f64;
        for (w, q) in uvs.windows(2).zip(pts.windows(2)) {
            let (Some(a), Some(b), Some(pa), Some(pb)) = (w.first(), w.get(1), q.first(), q.get(1))
            else {
                continue;
            };
            let m = [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])];
            let n = [-(b[1] - a[1]), b[0] - a[0]];
            let (x, y) = ([m[0] - n[0], m[1] - n[1]], [m[0] + n[0], m[1] + n[1]]);
            let (fx, fy) = (f(x), f(y));
            if fx.is_nan() || fy.is_nan() || (fx > 0.) == (fy > 0.) {
                continue;
            }
            let exact = s.point(wrap(zero(x, y, fx)));
            dev = dev.max(exact.dist_to_segment(*pa, *pb));
        }
        out.push((C3::Polyline(pts), dev));
    }
    out
}
