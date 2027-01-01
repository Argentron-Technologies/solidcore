//! (not upstream, K-FIL-1) The linear sweep of a profile with a very short arc far from the
//! origin is valid: its wall's STEP / NURB round trip is held to what the conversions keep.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)] // test

use solidcore::curve::arc::ArcDefinition;
use solidcore::curve::curve::Curve;
use solidcore::curve::ellipse::Ellipse;
use solidcore::primitive::api_curves::create_line_segment;
use solidcore::{Point3, Vec3};
use solidcore_ops::{session, Body, CheckLevel};

/// A corridor's outline offset by 3: a line, an arc of radius 3 about
/// (12.650..., -60) turning 0.0026108867977130412 rad (0.15 degrees, 0.0078 long) tangent to
/// it and to the next line, closed through (30, -65); swept 5 along +z as build123d's
/// `extrude` sweeps it (the loop counter-clockwise about the direction, so the arc runs
/// clockwise from its far end). The arc's wall reads its angles off points 60 mm out: its
/// STEP / NURB round trip is 2.2e-12 degrees off, where upstream's extrusion check
/// (`SmSurfOfExtrusion` test 5) allowed 1e-12 (1 + 0.15) and refused the body. Valid now, by
/// every test of the full check; the volume is the profile's area times 5.
#[test]
fn a_sweep_of_a_short_arc_far_out_is_valid() {
    let c = (12.65030487959136, -60.0);
    let r = (0.9454789688538913, -0.3256831580769605);
    let y = (-r.1, r.0);
    let sweep: f64 = 0.0026108867977130412;
    let at = |t: f64| {
        Point3::new(
            c.0 + (r.0 * t.cos() + y.0 * t.sin()) * 3.0,
            c.1 + (r.1 * t.cos() + y.1 * t.sin()) * 3.0,
            0.0,
        )
    };
    let a0 = Point3::new(12.042105059100763, -70.97704947423088, 0.0);
    let b1 = Point3::new(18.90139639432563, -50.97942772144356, 0.0);
    let inside = Point3::new(30.0, -65.0, 0.0);
    let line = |a: Point3, b: Point3| Curve::from(create_line_segment(a, b).unwrap());
    let b = session::run("sweep", |k| {
        let end = at(sweep);
        let arc = ArcDefinition {
            centre: Point3::new(c.0, c.1, 0.0),
            axis: Vec3::new(0.0, 0.0, -1.0),
            reference: end - Point3::new(c.0, c.1, 0.0),
            radius: 3.0,
            start: 0.0,
            end: sweep,
        };
        let profile = [
            line(a0, inside),
            line(inside, b1),
            line(b1, end),
            Curve::from(Ellipse::arc(k, &arc)?),
            line(at(0.0), a0),
        ];
        let refs: Vec<Option<&Curve>> = profile.iter().map(Some).collect();
        solidcore::sweep::api_brep::create_linear_sweep(
            k,
            &refs,
            Vec3::new(0.0, 0.0, 1.0),
            5.0,
            true,
        )
    })
    .unwrap();
    let body = Body::new(b);
    let report = body.check(CheckLevel::All).unwrap();
    assert!(report.is_valid(), "{}", report.text);
    let v = body.volume(1e-8).unwrap();
    assert!((v - 5.0 * 158.912564937).abs() < 1e-6, "{v}");
}
