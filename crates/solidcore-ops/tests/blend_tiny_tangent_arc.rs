//! A chamfer and a round along a tangent chain with a tiny arc in it: a line, an arc of a
//! twentieth of a degree 0.008 long, a line, the top edges of a prism. The chamfer's face
//! along the arc is a cone over a sweep of 0.05 degrees, whose polar table spans a knot range
//! of about 1e-4 at parameters near 0.5. The proof of that cone's net against the cone
//! (`query::curve_surface_gap::cone_residual`) cut the table's turn windows a relative 1e-6
//! past their half-width, under an ulp of the knot there: the piece beside a window met it
//! and took the turned angle, so the net was proved as far off the cone as the arc is long.
//! The trims on the cone were then raised to that, the arc's edges came out shorter than
//! their tolerance and the blend refused the body. The
//! chain is built with every edge at the kernel's own tolerance.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_arithmetic,
    clippy::disallowed_methods
)] // test

mod common;

use common::all_fixes;
use solidcore_ops::sweep::{extrude, Curve, DraftCorner};
use solidcore_ops::{blend_ordered, Blend, BlendOptions, Body, ChamferCorner, CheckLevel, Corners};

/// The prism 5 high over the profile (0, 0) - (20, 0) - (20, 10) - (10, 10), then an arc
/// `len` long turning `deg` degrees (bulging out of the prism where `convex`, into it
/// otherwise), then a line on to x = 0 and back to the origin.
fn prism(deg: f64, len: f64, convex: bool) -> Body {
    let theta = deg.to_radians();
    let r = len / theta;
    let h = 10.0;
    let mut c = vec![
        Curve::Line {
            start: [0.0, 0.0, 0.0],
            end: [20.0, 0.0, 0.0],
        },
        Curve::Line {
            start: [20.0, 0.0, 0.0],
            end: [20.0, h, 0.0],
        },
        Curve::Line {
            start: [20.0, h, 0.0],
            end: [10.0, h, 0.0],
        },
    ];
    let half = std::f64::consts::FRAC_PI_2;
    let (ex, ey, dirx, diry);
    if convex {
        let (cx, cy, a0) = (10.0, h - r, half);
        let a1 = a0 + theta;
        ex = cx + r * a1.cos();
        ey = cy + r * a1.sin();
        dirx = -theta.cos();
        diry = -theta.sin();
        c.push(Curve::Arc {
            center: [cx, cy, 0.0],
            axis: [0.0, 0.0, 1.0],
            reference: [1.0, 0.0, 0.0],
            radius: r,
            start: a0,
            end: a1,
        });
    } else {
        let (cx, cy, a1) = (10.0, h + r, 3.0 * half);
        let a0 = a1 - theta;
        ex = cx + r * a0.cos();
        ey = cy + r * a0.sin();
        dirx = -theta.cos();
        diry = theta.sin();
        c.push(Curve::Arc {
            center: [cx, cy, 0.0],
            axis: [0.0, 0.0, -1.0],
            reference: [1.0, 0.0, 0.0],
            radius: r,
            start: -a1,
            end: -a0,
        });
    }
    let t = -ex / dirx;
    let end = [0.0, ey + t * diry, 0.0];
    c.push(Curve::Line {
        start: [ex, ey, 0.0],
        end,
    });
    c.push(Curve::Line {
        start: end,
        end: [0.0, 0.0, 0.0],
    });
    extrude(&c, [0.0, 0.0, 1.0], 5.0, 0.0, DraftCorner::default(), true).unwrap()
}

/// The top chain's edges (line, arc, line) in record order.
fn chain(b: &Body) -> (solidcore_ops::Order, Vec<usize>) {
    let (rec, order) = b.to_record().unwrap();
    let mut picked = Vec::new();
    for (i, e) in rec.edges.iter().enumerate() {
        let [s, t] = e.vertices;
        let (p, q) = (
            rec.vertices[s as usize].point,
            rec.vertices[t as usize].point,
        );
        let on = |k: usize, v: f64| (p[k] - v).abs() < 1e-9 && (q[k] - v).abs() < 1e-9;
        if on(2, 5.0) && !(on(1, 0.0) || on(0, 20.0) || on(0, 0.0)) {
            picked.push(i);
        }
    }
    assert_eq!(picked.len(), 3, "the line, the arc and the line");
    (order, picked)
}

/// The body blended along the chain: its volume, face count and largest edge tolerance,
/// checked valid at every level.
fn blended(convex: bool, kind: Blend) -> (f64, f64, usize, f64) {
    let b = prism(0.05, 0.008, convex);
    let v0 = b.volume(1e-12).unwrap();
    let (order, picked) = chain(&b);
    let (copy, order) = b.copy_with_order(&order).unwrap();
    let options = BlendOptions {
        chamfer_corner: if kind == Blend::Chamfer {
            ChamferCorner::Facet
        } else {
            ChamferCorner::default()
        },
        ..BlendOptions::default()
    };
    blend_ordered(
        &copy,
        &order,
        kind,
        &picked,
        &[0.5],
        &[],
        Corners::Filled,
        options,
    )
    .unwrap_or_else(|e| panic!("convex {convex} {kind:?}: {e:?}"));
    let report = copy.check(CheckLevel::All).unwrap();
    assert_eq!(
        report.failures, 0,
        "convex {convex} {kind:?}: {}",
        report.text
    );
    let (rec, _) = copy.to_record().unwrap();
    let tolerance = rec.edges.iter().map(|e| e.tolerance).fold(0.0, f64::max);
    (v0, copy.volume(1e-12).unwrap(), rec.faces.len(), tolerance)
}

#[test]
fn a_chamfer_along_a_tangent_chain_through_a_tiny_arc_builds_at_the_kernels_tolerance() {
    all_fixes();
    // (each prism's volume, the chamfer's and the round's result and the round's face count
    // as built; the chamfer has the top, the bottom, the six sides and one face per chain
    // edge, and removes its section's 0.125 over the chain's 20 of length, the chain ending
    // on the two square side faces)
    for (convex, volume, chamfered, rounded, round_faces) in [
        (true, 999.782008275, 997.282007799, 998.708998887, 11),
        (false, 1000.217991726, 997.717991250, 999.144982333, 10),
    ] {
        let (v0, v, faces, tolerance) = blended(convex, Blend::Chamfer);
        assert!((v0 - volume).abs() < 1e-6, "convex {convex}: prism {v0:.9}");
        assert!(
            (v - chamfered).abs() < 1e-6,
            "convex {convex}: chamfered {v:.9}"
        );
        assert!(
            (v0 - v - 2.5).abs() < 1e-6,
            "convex {convex}: removed {}",
            v0 - v
        );
        assert_eq!(faces, 11, "convex {convex}: chamfer faces");
        assert!(
            tolerance <= 1e-4,
            "convex {convex}: chamfer edge tolerance {tolerance:e}"
        );
        let (_, v, faces, tolerance) = blended(convex, Blend::Round);
        assert!(
            (v - rounded).abs() < 1e-6,
            "convex {convex}: rounded {v:.9}"
        );
        assert_eq!(faces, round_faces, "convex {convex}: round faces");
        assert!(
            tolerance <= 1e-4,
            "convex {convex}: round edge tolerance {tolerance:e}"
        );
    }
}
