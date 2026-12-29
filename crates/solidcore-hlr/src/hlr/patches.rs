//! A spline surface's rational Bézier pieces, each boxed by its control points and the boxes in a
//! bounding-volume hierarchy, for ray hits: a ray is tested only against the pieces whose box it
//! passes through, and solved by Newton's method on each such piece, halved where the piece is
//! not yet small enough for Newton's method to settle on it.
//!
//! The construction follows Martin, Cohen, Fish and Shirley, "Practical ray tracing of trimmed
//! NURBS surfaces" (Journal of Graphics Tools 5(1), 2000): refine the surface into flat pieces,
//! bound each with its control points' box, put the boxes in a hierarchy and seed Newton's method
//! at the middle of each piece the ray reaches. A rational Bézier piece with positive weights
//! lies in the convex hull of its projected control points (de Casteljau's construction is a
//! chain of convex combinations), so a box or a 2D box across the ray that misses a piece's
//! control points misses the piece: a hit is never lost to the boxes. Where Newton's method does
//! not settle on a piece the ray's 2D box still meets, the piece is halved (de Casteljau at its
//! middle) and each half is tried in turn, as in Nishita, Sederberg and Kakimoto's Bézier
//! clipping (SIGGRAPH 1990), which halves where clipping alone does not converge.
//!
//! Deviations: none (solidcore's own construction). Bounds: a piece is halved at most
//! [`MAX_SPLIT`] times while the hierarchy is built and at most [`MAX_RAY_SPLIT`] more times along
//! a ray; the hierarchy holds at most [`MAX_LEAVES`] pieces. Both walks use explicit stacks.

use super::spline::{pieces, project, Hom, NurbsSurface};
use super::surface::Hit;
use super::vec::V3;
use crate::math::det;
use crate::math::Vec3;
use std::borrow::Cow;

/// Highest order (degree + 1) of a piece: the kernel's spline degree bound, plus one.
const MAX_ORDER: usize = 17;
/// Most halvings of one Bézier piece while the hierarchy is built.
const MAX_SPLIT: usize = 6;
/// Most halvings of one leaf along a ray where Newton's method does not settle on it.
const MAX_RAY_SPLIT: usize = 12;
/// Most leaves in the hierarchy: past it pieces are left as large as they are (still exact; a
/// large piece is halved along the rays that reach it instead).
const MAX_LEAVES: usize = 1 << 15;
/// A piece is flat enough to be a leaf when no control point lies further than this part of
/// the piece's box diagonal from the chord of its row or column.
const FLAT: f64 = 0.125;
/// Newton iterations on one piece.
const NEWTON: usize = 16;

/// One rational Bézier piece of the surface: its parameter box and control net, u fastest.
#[derive(Clone, Debug)]
struct Leaf {
    uv: [[f64; 2]; 2],
    net: Vec<Hom>,
    lo: Vec3,
    hi: Vec3,
}

/// A piece still to try along a ray: its parameter box, its net (a leaf's own, or a half of one)
/// and how often it was halved.
type Work<'a> = ([[f64; 2]; 2], Cow<'a, [Hom]>, usize);

/// A node of the hierarchy: its box, and either its two children or its leaves' range.
#[derive(Clone, Debug)]
struct Node {
    lo: Vec3,
    hi: Vec3,
    kids: Option<[usize; 2]>,
    leaves: [usize; 2],
}

/// The pieces of a spline surface in their hierarchy.
#[derive(Clone, Debug)]
pub(crate) struct Patches {
    deg: [usize; 2],
    leaves: Vec<Leaf>,
    nodes: Vec<Node>,
    /// The diagonal of the whole surface's box: the scale of the rounding allowance.
    size: f64,
}

/// The box of a net's projected control points; `None` when a weight is not positive.
fn net_box(net: &[Hom]) -> Option<(Vec3, Vec3)> {
    let mut it = net.iter();
    let first = project(it.next()?)?;
    it.try_fold((first, first), |(lo, hi), h| {
        let p = project(h)?;
        Some((lo.min(p), hi.max(p)))
    })
}

/// The `m`-th line of a net along direction `k` (a row along u for 0, a column along v for 1).
fn line(net: &[Hom], deg: [usize; 2], k: usize, m: usize) -> Option<Vec<Hom>> {
    let [pu, pv] = deg;
    let n = if k == 0 { pu } else { pv };
    (0..=n)
        .map(|i| {
            let at = if k == 0 {
                m * (pu + 1) + i
            } else {
                i * (pu + 1) + m
            };
            net.get(at).copied()
        })
        .collect()
}

/// How far the net's control points lie from the chords of their lines along direction `k`.
fn bend(net: &[Hom], deg: [usize; 2], k: usize) -> Option<f64> {
    let (n, lines) = if k == 0 {
        (deg[0], deg[1] + 1)
    } else {
        (deg[1], deg[0] + 1)
    };
    let mut far = 0f64;
    for m in 0..lines {
        let pts: Vec<Vec3> = line(net, deg, k, m)?
            .iter()
            .map(project)
            .collect::<Option<_>>()?;
        let (a, b) = (*pts.first()?, *pts.last()?);
        for (i, p) in pts.iter().enumerate() {
            let f = i as f64 / n as f64;
            far = far.max(p.dist(a + (b - a) * f));
        }
    }
    Some(far)
}

/// The two halves of a net along direction `k`, by de Casteljau's construction at the middle in
/// homogeneous coordinates (exact for a rational piece).
fn halve(net: &[Hom], deg: [usize; 2], k: usize) -> Option<(Vec<Hom>, Vec<Hom>)> {
    let [pu, pv] = deg;
    let (n, lines) = if k == 0 { (pu, pv + 1) } else { (pv, pu + 1) };
    let mut left = net.to_vec();
    let mut right = net.to_vec();
    let mut tmp = [[0.; 4]; MAX_ORDER];
    for m in 0..lines {
        let at = |i: usize| {
            if k == 0 {
                m * (pu + 1) + i
            } else {
                i * (pu + 1) + m
            }
        };
        for (i, t) in tmp.iter_mut().enumerate().take(n + 1) {
            *t = *net.get(at(i))?;
        }
        *left.get_mut(at(0))? = *tmp.first()?;
        *right.get_mut(at(n))? = *tmp.get(n)?;
        for level in 1..=n {
            for i in 0..=n - level {
                let (a, b) = (*tmp.get(i)?, *tmp.get(i + 1)?);
                *tmp.get_mut(i)? = [
                    0.5 * (a[0] + b[0]),
                    0.5 * (a[1] + b[1]),
                    0.5 * (a[2] + b[2]),
                    0.5 * (a[3] + b[3]),
                ];
            }
            *left.get_mut(at(level))? = *tmp.first()?;
            *right.get_mut(at(n - level))? = *tmp.get(n - level)?;
        }
    }
    Some((left, right))
}

/// The Bernstein polynomials of degree `p` at `s` and their derivatives, in `b` and `db`.
fn bernstein(p: usize, s: f64, b: &mut [f64; MAX_ORDER], db: &mut [f64; MAX_ORDER]) {
    // Degree p - 1 first, by the recurrence B_i = (1 - s) B_i + s B_(i-1).
    *b = [0.; MAX_ORDER];
    *db = [0.; MAX_ORDER];
    if let Some(first) = b.first_mut() {
        *first = 1.;
    }
    let t = 1. - s;
    let step = |b: &mut [f64; MAX_ORDER], k: usize| {
        let mut prev = 0.;
        for x in b.iter_mut().take(k + 1) {
            let here = *x;
            *x = t * here + s * prev;
            prev = here;
        }
    };
    for k in 1..p {
        step(b, k);
    }
    // d/ds B_i^p = p (B_(i-1)^(p-1) - B_i^(p-1)).
    let mut prev = 0.;
    for (d, x) in db.iter_mut().zip(b.iter()).take(p + 1) {
        *d = p as f64 * (prev - *x);
        prev = *x;
    }
    step(b, p);
}

/// The point of a net and its partial derivatives in the piece's own parameters at `(s, t)`.
fn eval(net: &[Hom], deg: [usize; 2], s: f64, t: f64) -> Option<(Vec3, Vec3, Vec3)> {
    let [pu, pv] = deg;
    let (mut bu, mut du, mut bv, mut dv) = (
        [0.; MAX_ORDER],
        [0.; MAX_ORDER],
        [0.; MAX_ORDER],
        [0.; MAX_ORDER],
    );
    bernstein(pu, s, &mut bu, &mut du);
    bernstein(pv, t, &mut bv, &mut dv);
    let (mut h, mut hs, mut ht) = ([0.; 4], [0.; 4], [0.; 4]);
    for (r, (wv, wdv)) in bv.iter().zip(dv.iter()).take(pv + 1).enumerate() {
        for (c, (wu, wdu)) in bu.iter().zip(du.iter()).take(pu + 1).enumerate() {
            let q = net.get(r * (pu + 1) + c)?;
            for k in 0..4 {
                let x = *q.get(k)?;
                *h.get_mut(k)? += wu * wv * x;
                *hs.get_mut(k)? += wdu * wv * x;
                *ht.get_mut(k)? += wu * wdv * x;
            }
        }
    }
    let w = h[3];
    if !(w > 0.) {
        return None;
    }
    let p = Vec3::new(h[0] / w, h[1] / w, h[2] / w);
    let d = |g: [f64; 4]| (Vec3::new(g[0], g[1], g[2]) - p * g[3]) / w;
    Some((p, d(hs), d(ht)))
}

/// Whether a line along `d` meets the net's piece at most once: every cross product of a
/// difference of neighbouring control points along u with one along v has the same strict sign
/// along `d`. For a polynomial piece both partial derivatives are, everywhere, positive
/// combinations of those differences, and so is the mean of each along any segment of parameters;
/// two parameters with one point across the line would make those means parallel, and their
/// cross product, a positive combination of terms of one sign, cannot vanish. The piece's
/// projection along `d` is then one to one. A rational piece is tested on its projected control
/// points, which its halves approach.
fn one_crossing(net: &[Hom], deg: [usize; 2], d: Vec3) -> bool {
    let [pu, pv] = deg;
    let mut pts = [Vec3::ZERO; MAX_ORDER * MAX_ORDER];
    for (p, h) in pts.iter_mut().zip(net) {
        match project(h) {
            Some(q) => *p = q,
            None => return false,
        }
    }
    let at = |i: usize, j: usize| pts.get(j * (pu + 1) + i).copied().unwrap_or(Vec3::ZERO);
    let mut sign = 0f64;
    for j in 0..=pv {
        for i in 0..pu {
            let a = at(i + 1, j) - at(i, j);
            for j2 in 0..pv {
                for i2 in 0..=pu {
                    let c = a.cross(at(i2, j2 + 1) - at(i2, j2)).dot(d);
                    if !(c != 0.) || (sign != 0. && (c > 0.) != (sign > 0.)) {
                        return false;
                    }
                    sign = c;
                }
            }
        }
    }
    sign != 0.
}

/// Whether the ray's point (the origin of the 2D frame across the ray, `q2`) can lie in the
/// piece's projection: in the hull of the projected control points, measured across the
/// projected chords of the net's first row and first column, the directions Bézier clipping
/// clips along (Nishita, Sederberg and Kakimoto 1990). A thin piece seen at a slant fills little
/// of its axis-aligned box; across its own chords its hull is narrow. All control points more
/// than `tol` to one side of the origin along either direction: no point of the piece is on the
/// ray.
fn fat_lines_hold(net: &[Hom], deg: [usize; 2], q2: impl Fn(Vec3) -> [f64; 2], tol: f64) -> bool {
    let [pu, pv] = deg;
    let corner = |i: usize| net.get(i).and_then(project).map(&q2);
    let (Some(o), Some(a), Some(b)) = (corner(0), corner(pu), corner(pv * (pu + 1))) else {
        return true;
    };
    for e in [[a[0] - o[0], a[1] - o[1]], [b[0] - o[0], b[1] - o[1]]] {
        let n = [-e[1], e[0]];
        let len = det::hypot(n[0], n[1]);
        if !(len > 0.) {
            continue;
        }
        let (mut lo, mut hi) = (f64::MAX, f64::MIN);
        for h in net {
            let Some(q) = project(h).map(&q2) else {
                return true;
            };
            let s = (q[0] * n[0] + q[1] * n[1]) / len;
            lo = lo.min(s);
            hi = hi.max(s);
        }
        if lo > tol || hi < -tol {
            return false;
        }
    }
    true
}

fn perp(a: Vec3) -> Vec3 {
    a.any_perp().normalized().unwrap_or(Vec3::new(1., 0., 0.))
}

impl Patches {
    /// An estimate of the heap the pieces and the hierarchy hold.
    pub(crate) fn heap_bytes(&self) -> usize {
        use std::mem::size_of;
        self.leaves.capacity() * size_of::<Leaf>()
            + self
                .leaves
                .iter()
                .map(|l| l.net.capacity() * size_of::<Hom>())
                .sum::<usize>()
            + self.nodes.capacity() * size_of::<Node>()
    }

    /// The surface's Bézier pieces (by the kernel's knot insertion, row by row and then column by
    /// column), halved until flat, in their hierarchy. `None` when a piece cannot be formed.
    pub(crate) fn new(s: &NurbsSurface) -> Option<Patches> {
        let deg = s.degree();
        let [pu, pv] = deg;
        if pu + 1 > MAX_ORDER || pv + 1 > MAX_ORDER {
            return None;
        }
        let [ku, kv] = s.knots();
        let nu = ku.len().checked_sub(pu + 1)?;
        let nv = kv.len().checked_sub(pv + 1)?;
        let ctrl = s.homogeneous();
        let rows: Vec<Vec<([f64; 2], Vec<Hom>)>> = (0..nv)
            .map(|j| {
                let row: Option<Vec<Hom>> =
                    (0..nu).map(|i| ctrl.get(j * nu + i).copied()).collect();
                row.map(|r| pieces(ku, &r))
            })
            .collect::<Option<_>>()?;
        let spans_u: Vec<[f64; 2]> = rows.first()?.iter().map(|(sp, _)| *sp).collect();
        if spans_u.is_empty()
            || rows
                .iter()
                .any(|r| r.len() != spans_u.len() || r.iter().any(|(_, c)| c.len() != pu + 1))
        {
            return None;
        }
        // (parameter box, net, halvings so far)
        let mut work: Vec<([[f64; 2]; 2], Vec<Hom>, usize)> = Vec::new();
        for (a, su) in spans_u.iter().enumerate() {
            let cols: Vec<Vec<([f64; 2], Vec<Hom>)>> = (0..=pu)
                .map(|c| {
                    let col: Option<Vec<Hom>> = rows
                        .iter()
                        .map(|r| r.get(a).and_then(|(_, p)| p.get(c)).copied())
                        .collect();
                    col.map(|col| pieces(kv, &col))
                })
                .collect::<Option<_>>()?;
            let spans_v: Vec<[f64; 2]> = cols.first()?.iter().map(|(sp, _)| *sp).collect();
            if spans_v.is_empty()
                || cols
                    .iter()
                    .any(|c| c.len() != spans_v.len() || c.iter().any(|(_, p)| p.len() != pv + 1))
            {
                return None;
            }
            for (b, sv) in spans_v.iter().enumerate() {
                let mut net = Vec::new();
                for r in 0..=pv {
                    for c in 0..=pu {
                        net.push(*cols.get(c)?.get(b)?.1.get(r)?);
                    }
                }
                work.push(([*su, *sv], net, 0));
            }
        }
        // Halve each piece until flat, first in, first out, so every piece is halved about as
        // often as its neighbours when the leaf budget runs out.
        let mut leaves: Vec<Leaf> = Vec::new();
        let mut queue = std::collections::VecDeque::from(work);
        while let Some((uv, net, depth)) = queue.pop_front() {
            let (lo, hi) = net_box(&net)?;
            let size = (hi - lo).len();
            let bends = [bend(&net, deg, 0)?, bend(&net, deg, 1)?];
            let k = usize::from(bends[1] > bends[0]);
            let flat = bends[0].max(bends[1]) <= FLAT * size;
            if flat || depth >= MAX_SPLIT || leaves.len() + queue.len() + 1 >= MAX_LEAVES {
                leaves.push(Leaf { uv, net, lo, hi });
                continue;
            }
            let (left, right) = halve(&net, deg, k)?;
            let [range, other] = if k == 0 { uv } else { [uv[1], uv[0]] };
            let mid = 0.5 * (range[0] + range[1]);
            let boxes = [[range[0], mid], [mid, range[1]]].map(|r| {
                if k == 0 {
                    [r, other]
                } else {
                    [other, r]
                }
            });
            let [b0, b1] = boxes;
            queue.push_back((b0, left, depth + 1));
            queue.push_back((b1, right, depth + 1));
        }
        let (lo, hi) = leaves
            .iter()
            .skip(1)
            .fold(leaves.first().map(|l| (l.lo, l.hi))?, |(lo, hi), l| {
                (lo.min(l.lo), hi.max(l.hi))
            });
        let size = (hi - lo).len();
        let nodes = hierarchy(&mut leaves)?;
        Some(Patches {
            deg,
            leaves,
            nodes,
            size,
        })
    }

    /// Ray hits along unit `d` from `p0` with `lam` in `range`, each once. `evaluations` counts
    /// the pieces' evaluations, for the tests.
    pub(crate) fn ray(
        &self,
        p0: Vec3,
        d: Vec3,
        range: [f64; 2],
        out: &mut Vec<Hit>,
        evaluations: &mut usize,
    ) {
        let ep = perp(d);
        let eq = d.cross(ep);
        let start = out.len();
        let pad = 1e-9 * (1. + self.size);
        let reach = [range[0] - pad, range[1] + pad];
        let pv = Vec3::new(pad, pad, pad);
        let mut stack = vec![0usize];
        // The pieces of one leaf still to try, kept for the whole ray.
        let mut work: Vec<Work<'_>> = Vec::new();
        while let Some(k) = stack.pop() {
            let Some(node) = self.nodes.get(k) else {
                continue;
            };
            let Some([t0, t1]) = super::slab(p0, d, node.lo - pv, node.hi + pv) else {
                continue;
            };
            if t1 < reach[0] || t0 > reach[1] {
                continue;
            }
            match node.kids {
                Some([a, b]) => {
                    stack.push(b);
                    stack.push(a);
                }
                None => {
                    for leaf in self
                        .leaves
                        .get(node.leaves[0]..node.leaves[1])
                        .unwrap_or(&[])
                    {
                        work.push((leaf.uv, Cow::Borrowed(leaf.net.as_slice()), 0));
                        self.solve(&mut work, p0, d, [ep, eq], range, start, out, evaluations);
                    }
                }
            }
        }
    }

    /// The hit of the ray on the pieces in `stack` (a leaf), halving one where Newton's method
    /// does not settle.
    #[allow(clippy::too_many_arguments)]
    fn solve(
        &self,
        stack: &mut Vec<Work<'_>>,
        p0: Vec3,
        d: Vec3,
        [ep, eq]: [Vec3; 2],
        range: [f64; 2],
        start: usize,
        out: &mut Vec<Hit>,
        evaluations: &mut usize,
    ) {
        let deg = self.deg;
        let tol = 1e-9 * (1. + self.size);
        let reach = [range[0] - tol, range[1] + tol];
        let q2 = |p: Vec3| [(p - p0).dot(ep), (p - p0).dot(eq)];
        while let Some((uv, net, depth)) = stack.pop() {
            // The piece lies in its control points' hull: across the ray it must hold the
            // ray's point, and along it reach the range.
            let mut lo = [f64::MAX; 3];
            let mut hi = [f64::MIN; 3];
            let mut ok = true;
            for h in net.iter() {
                let Some(p) = project(h) else {
                    ok = false;
                    break;
                };
                let q = q2(p);
                let l = (p - p0).dot(d);
                for (k, x) in [q[0], q[1], l].into_iter().enumerate() {
                    if let (Some(a), Some(b)) = (lo.get_mut(k), hi.get_mut(k)) {
                        *a = a.min(x);
                        *b = b.max(x);
                    }
                }
            }
            if !ok
                || lo[0] > tol
                || hi[0] < -tol
                || lo[1] > tol
                || hi[1] < -tol
                || hi[2] < reach[0]
                || lo[2] > reach[1]
                || !fat_lines_hold(&net, deg, q2, tol)
            {
                continue;
            }
            // Newton's method on the 2D offset of the piece's point from the ray, from its middle,
            // on a piece the ray meets at most once; one it may meet more often is halved first
            // (and solved as it is once it may be halved no more).
            let mut st = [0.5, 0.5];
            let mut found = None;
            let solve = depth >= MAX_RAY_SPLIT || one_crossing(&net, deg, d);
            for _ in 0..if solve { NEWTON } else { 0 } {
                *evaluations += 1;
                let Some((p, ps, pt)) = eval(&net, deg, st[0], st[1]) else {
                    break;
                };
                let f = q2(p);
                let (j11, j12, j21, j22) = (ps.dot(ep), pt.dot(ep), ps.dot(eq), pt.dot(eq));
                let det = j11 * j22 - j12 * j21;
                if f[0].abs() + f[1].abs() <= 1e-3 * tol {
                    found = Some((p, ps, pt));
                    break;
                }
                if !(det.abs() > 1e-300) {
                    break;
                }
                let ds = (f[0] * j22 - f[1] * j12) / det;
                let dt = (f[1] * j11 - f[0] * j21) / det;
                let next = [(st[0] - ds).clamp(0., 1.), (st[1] - dt).clamp(0., 1.)];
                let moved = (next[0] - st[0]).abs() + (next[1] - st[1]).abs();
                st = next;
                if !(moved > 1e-15) {
                    *evaluations += 1;
                    found = eval(&net, deg, st[0], st[1]).filter(|(p, _, _)| {
                        let r = q2(*p);
                        r[0].abs() + r[1].abs() <= tol
                    });
                    break;
                }
            }
            match found {
                Some((p, ps, pt)) => {
                    let lam = (p - p0).dot(d);
                    let at = [
                        uv[0][0] + (uv[0][1] - uv[0][0]) * st[0],
                        uv[1][0] + (uv[1][1] - uv[1][0]) * st[1],
                    ];
                    if lam >= range[0]
                        && lam <= range[1]
                        && !out
                            .iter()
                            .skip(start)
                            .any(|h| (h.lam - lam).abs() <= 1e-9 * (1. + lam))
                    {
                        let grazing = ps
                            .cross(pt)
                            .normalized()
                            .is_none_or(|n| n.dot(d).abs() < 1e-6);
                        out.push(Hit {
                            lam,
                            uv: at,
                            grazing,
                        });
                    }
                }
                None if depth < MAX_RAY_SPLIT => {
                    // Halve across the longer side, as the control net spans it.
                    let corner = |i: usize| net.get(i).and_then(project);
                    let span = |k: usize| {
                        let end = if k == 0 {
                            deg[0]
                        } else {
                            deg[1] * (deg[0] + 1)
                        };
                        corner(0).zip(corner(end)).map_or(0., |(a, b)| a.dist(b))
                    };
                    let k = usize::from(span(1) > span(0));
                    let Some((left, right)) = halve(&net, deg, k) else {
                        continue;
                    };
                    let [range, other] = if k == 0 { uv } else { [uv[1], uv[0]] };
                    let mid = 0.5 * (range[0] + range[1]);
                    let place = |r: [f64; 2]| if k == 0 { [r, other] } else { [other, r] };
                    stack.push((place([mid, range[1]]), right.into(), depth + 1));
                    stack.push((place([range[0], mid]), left.into(), depth + 1));
                }
                None => {}
            }
        }
    }
}

/// The hierarchy over the leaves, reordering them so each node's leaves are one run: split at the
/// median of the boxes' centres along the widest side of the node's box, two leaves or fewer to a
/// node. Built with an explicit stack.
fn hierarchy(leaves: &mut [Leaf]) -> Option<Vec<Node>> {
    let mut nodes: Vec<Node> = Vec::new();
    let mut stack = vec![(0usize, 0usize, leaves.len())];
    nodes.push(Node {
        lo: Vec3::ZERO,
        hi: Vec3::ZERO,
        kids: None,
        leaves: [0, leaves.len()],
    });
    while let Some((k, a, b)) = stack.pop() {
        let run = leaves.get_mut(a..b)?;
        let first = run.first()?;
        let (lo, hi) = run
            .iter()
            .skip(1)
            .fold((first.lo, first.hi), |(lo, hi), l| {
                (lo.min(l.lo), hi.max(l.hi))
            });
        let node = nodes.get_mut(k)?;
        node.lo = lo;
        node.hi = hi;
        node.leaves = [a, b];
        if b - a <= 2 {
            continue;
        }
        let e = hi - lo;
        let axis = if e.x >= e.y && e.x >= e.z {
            0
        } else if e.y >= e.z {
            1
        } else {
            2
        };
        let centre = |l: &Leaf| {
            let c = l.lo + l.hi;
            match axis {
                0 => c.x,
                1 => c.y,
                _ => c.z,
            }
        };
        run.sort_by(|x, y| centre(x).total_cmp(&centre(y)));
        let mid = a + (b - a) / 2;
        let (l, r) = (nodes.len(), nodes.len() + 1);
        for _ in 0..2 {
            nodes.push(Node {
                lo: Vec3::ZERO,
                hi: Vec3::ZERO,
                kids: None,
                leaves: [0, 0],
            });
        }
        nodes.get_mut(k)?.kids = Some([l, r]);
        stack.push((r, mid, b));
        stack.push((l, a, mid));
    }
    Some(nodes)
}

#[cfg(test)]
mod tests {
    use super::super::vec::V3;
    use super::{NurbsSurface, Patches};
    use crate::math::{det, Vec3};

    /// A corrugated bicubic height field over [0, 9] x [0, 6]: its control points stand at their
    /// Greville abscissae, so x = u and y = v exactly and the patch is z = h(x, y).
    fn corrugated() -> NurbsSurface {
        let knots = |m: usize| {
            let mut k = vec![0.; 4];
            k.extend((1..m).map(|i| i as f64));
            k.extend([m as f64; 4]);
            k
        };
        let (ku, kv) = (knots(9), knots(6));
        let greville = |k: &[f64], i: usize| (k[i + 1] + k[i + 2] + k[i + 3]) / 3.;
        let rows: Vec<Vec<[f64; 4]>> = (0..12)
            .map(|i| {
                (0..9)
                    .map(|j| {
                        let z = 1.5 * det::sin(i as f64 * 1.3) * det::cos(j as f64 * 0.9);
                        [greville(&ku, i), greville(&kv, j), z, 1.]
                    })
                    .collect()
            })
            .collect();
        NurbsSurface::new(&ku, &kv, &rows).unwrap()
    }

    /// Where the ray crosses the height field, by dense sampling and bisection of the height of
    /// the ray over the surface: every crossing where that height changes sign.
    fn crossings(s: &NurbsSurface, p0: Vec3, d: Vec3) -> Vec<f64> {
        let f = |l: f64| {
            let p = p0 + d * l;
            (p.x >= 0. && p.x <= 9. && p.y >= 0. && p.y <= 6.)
                .then(|| p.z - s.eval(p.x, p.y).unwrap().z)
        };
        let n = 200_000;
        let top = 40.;
        let mut out = Vec::new();
        for i in 0..n {
            let (a, b) = (top * i as f64 / n as f64, top * (i + 1) as f64 / n as f64);
            let (Some(fa), Some(fb)) = (f(a), f(b)) else {
                continue;
            };
            if (fa > 0.) != (fb > 0.) {
                let (mut lo, mut hi) = (a, b);
                for _ in 0..80 {
                    let m = 0.5 * (lo + hi);
                    match f(m) {
                        Some(fm) if (fm > 0.) == (fa > 0.) => lo = m,
                        _ => hi = m,
                    }
                }
                out.push(0.5 * (lo + hi));
            }
        }
        out
    }

    /// Every crossing of rays with a corrugated patch, steep and shallow (crossing it up to a dozen
    /// times), is found once, at its place, by the hierarchy of the patch's Bézier pieces, and
    /// nothing else is: the boxes of the pieces' control points cannot lose a hit. The work is the
    /// count of the pieces' evaluations, a few dozen a ray, where the sample grid it replaces
    /// solved from every grid cell whose box the ray came near (up to 4096 a ray).
    #[test]
    fn rays_find_every_crossing_of_a_corrugated_patch_once() {
        let s = corrugated();
        let patches = Patches::new(&s).unwrap();
        let (mut rays, mut evaluations, mut hits_total) = (0usize, 0usize, 0usize);
        for k in 0..60 {
            let t = k as f64;
            let rays_here = [
                // Steep: down through the patch.
                (
                    Vec3::new(0.3 + 0.14 * t, 0.2 + 0.09 * t, 5.),
                    Vec3::new(0.05, -0.02, -1.),
                ),
                // Shallow: along it, in and out of its waves.
                (
                    Vec3::new(-0.5, 0.1 * t, 0.2 * det::sin(0.07 * t)),
                    Vec3::new(1., 0.02 * (t - 30.) / 30., -0.01),
                ),
                (Vec3::new(0.1 * t, -0.5, 0.3), Vec3::new(0.05, 1., -0.05)),
            ];
            for (p0, d) in rays_here {
                let d = d.normalized().unwrap();
                let want = crossings(&s, p0, d);
                let mut got = Vec::new();
                patches.ray(p0, d, [0., 40.], &mut got, &mut evaluations);
                rays += 1;
                hits_total += got.len();
                let mut lams: Vec<f64> = got.iter().map(|h| h.lam).collect();
                lams.sort_by(f64::total_cmp);
                assert_eq!(lams.len(), want.len(), "{p0:?} {d:?}: {lams:?} vs {want:?}");
                for (a, b) in lams.iter().zip(&want) {
                    assert!((a - b).abs() < 1e-7, "{p0:?} {d:?}: {a} vs {b}");
                }
                // Each hit's parameters are its point.
                for h in &got {
                    let q = s.eval(h.uv[0], h.uv[1]).unwrap();
                    assert!(q.dist(p0 + d * h.lam) < 1e-7, "{h:?}");
                }
            }
        }
        assert!(hits_total > 300, "{hits_total}");
        let per_ray = evaluations as f64 / rays as f64;
        assert!(per_ray < 120., "{per_ray} evaluations a ray");
    }

    /// A ray past the patch, or beyond the range asked for, evaluates nothing: the hierarchy's
    /// boxes turn it away.
    #[test]
    fn a_ray_missing_the_patch_evaluates_nothing() {
        let s = corrugated();
        let patches = Patches::new(&s).unwrap();
        let mut evaluations = 0;
        let mut got = Vec::new();
        patches.ray(
            Vec3::new(-1., -1., 5.),
            Vec3::new(0., 0., -1.),
            [0., 40.],
            &mut got,
            &mut evaluations,
        );
        patches.ray(
            Vec3::new(4., 3., 5.),
            Vec3::new(0., 0., 1.),
            [0., 40.],
            &mut got,
            &mut evaluations,
        );
        patches.ray(
            Vec3::new(4., 3., 5.),
            Vec3::new(0., 0., -1.),
            [0., 1.],
            &mut got,
            &mut evaluations,
        );
        assert!(got.is_empty(), "{got:?}");
        assert_eq!(evaluations, 0);
    }
}
