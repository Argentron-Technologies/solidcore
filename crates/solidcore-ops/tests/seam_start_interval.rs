//! A full circle whose NURBS form starts on its seam reads back as one turn, [0, TAU), however the
//! start's angle rounds. MechFaber's six-hole bolt circle (build123d PolarLocations(10, 6) of
//! circles): the circle turned 60 degrees about a centre at (5, 8.66) gave the seam's angle a hair below
//! zero, `rem_euclid(TAU)` rounded it to TAU itself, the interval came out [TAU, 2 TAU] and reading the
//! edge back was refused ("edges: invalid argument").

use solidcore_ops::body::Body;
use solidcore_ops::label::edge_curve_interval;
use solidcore_ops::sweep::{planar_faces, Curve};
use std::f64::consts::TAU;

fn disc_placed(center: [f64; 2], deg: f64) -> Body {
    let disc = planar_faces(&[Curve::Arc {
        center: [0.0, 0.0, 0.0],
        axis: [0.0, 0.0, 1.0],
        reference: [1.0, 0.0, 0.0],
        radius: 1.7,
        start: 0.0,
        end: TAU,
    }])
    .expect("disc");
    let a = deg.to_radians();
    let (c, s) = (a.cos(), a.sin());
    // row-vector matrix: rows are the images of x, y, z; the last row the translation
    let m = [
        [c, s, 0.0, 0.0],
        [-s, c, 0.0, 0.0],
        [0.0, 0.0, 1.0, 0.0],
        [center[0], center[1], 0.0, 1.0],
    ];
    disc.transform(&m).expect("transform");
    disc
}

#[test]
fn a_placed_full_circle_reads_back_as_one_turn_from_its_seam() {
    let placements = [
        ([5.0, 8.66], 60.0),
        ([5.0, 8.660_254_037_844_387], 60.0),
        ([5.0, 8.660_254_037_844_386], 60.0),
        ([-5.0, -8.660_254_037_844_386], -120.0),
        ([10.0, 0.0], 0.0),
        ([0.0, 0.0], 300.0),
    ];
    for (center, deg) in placements {
        let body = disc_placed(center, deg);
        let (rec, _) = body.to_record().expect("record");
        for e in &rec.edges {
            let iv = edge_curve_interval(e).expect("interval");
            assert!(
                iv[0] >= 0.0 && iv[0] < TAU,
                "start {iv:?} at {center:?} turned {deg}"
            );
            Curve::from_record(&e.curve, iv)
                .unwrap_or_else(|err| panic!("{center:?} turned {deg}: {iv:?}: {err:?}"));
        }
    }
}
