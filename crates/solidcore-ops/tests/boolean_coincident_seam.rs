//! (not upstream, K-B-8) A boolean whose faces lie on one cylinder with the seams in different
//! places: the result's edges along the cylinder's rulings are written exactly.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)] // test

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use solidcore_ops::boolean::boolean;
use solidcore_ops::sweep::{extrude, Curve, DraftCorner};
use solidcore_ops::{make_box, session, Body, BooleanOp};

fn all_fixes() {
    session::set_thread_fixes(solidcore::kernel::UpstreamFixes::NAMES.iter().copied()).unwrap();
}

/// The profile swept `height` along +z.
fn swept(profile: &[Curve], height: f64) -> Body {
    extrude(
        profile,
        [0.0, 0.0, 1.0],
        height,
        0.0,
        DraftCorner::default(),
        true,
    )
    .unwrap()
}

/// `a` less `b`.
fn less(a: Body, b: Body) -> Body {
    boolean(a, b, BooleanOp::Subtract).unwrap().unwrap()
}

/// The plate 80 x 80 x 8 about the z axis with a pocket through it: the rectangle x 0..24,
/// y -12..12 less the disc of radius 7 about z. The pocket's wall has one arc from (0, 7)
/// through (7, 0) to (0, -7), across the start (+x) of that circle's full cylinder.
fn plate_with_a_pocket() -> Body {
    let line = |a: [f64; 2], b: [f64; 2]| Curve::Line {
        start: [a[0], a[1], -0.5],
        end: [b[0], b[1], -0.5],
    };
    let pocket = [
        line([0.0, -7.0], [0.0, -12.0]),
        line([0.0, -12.0], [24.0, -12.0]),
        line([24.0, -12.0], [24.0, 12.0]),
        line([24.0, 12.0], [0.0, 12.0]),
        line([0.0, 12.0], [0.0, 7.0]),
        Curve::Arc {
            center: [0.0, 0.0, -0.5],
            axis: [0.0, 0.0, -1.0],
            reference: [1.0, 0.0, 0.0],
            radius: 7.0,
            start: -FRAC_PI_2,
            end: FRAC_PI_2,
        },
    ];
    less(
        make_box([-40.0, -40.0, 0.0], [80.0, 80.0, 8.0]).unwrap(),
        swept(&pocket, 9.0),
    )
}

/// The box 40 x 40 x 2 on z 0 less the cylinder of radius 7 about z, its seam at +x.
fn block_with_a_hole() -> Body {
    let circle = [Curve::Arc {
        center: [0.0, 0.0, 0.0],
        axis: [0.0, 0.0, 1.0],
        reference: [1.0, 0.0, 0.0],
        radius: 7.0,
        start: 0.0,
        end: TAU,
    }];
    less(
        make_box([-20.0, -20.0, 0.0], [40.0, 40.0, 2.0]).unwrap(),
        swept(&circle, 2.0),
    )
}

/// The wall's lower part and the block's cylinder face are one surface with their seams apart.
/// The cut keeps the wall above the block and the cylinder face below it as faces of one
/// cylinder. The boolean once put in an edge along the seam at +x from z 2 to 8, between two of
/// them, as a curve on the cylinder, and the record refused the body ("an edge curve with no
/// B-spline form has no exact record"). Such an edge is now stored as the cylinder's ruling
/// there, exactly. The volume is the closed form
/// 80² · 8 − 8 (576 − 24.5π) − 2 (1600 − 49π − (480 − 24.5π)) = 44352 + 245π. The two pieces of
/// the cylinder are joined into one face: 19 faces, 53 edges and 36 vertices.
#[test]
fn a_cut_of_a_wall_across_a_coincident_cylinders_seam_is_written_exactly() {
    all_fixes();
    let r = less(plate_with_a_pocket(), block_with_a_hole());
    let (record, _) = r.to_record().unwrap();
    let want = 44352.0 + 245.0 * PI;
    let got = r.volume(1e-8).unwrap();
    assert!(
        (got - want).abs() <= 1e-7 * want,
        "{got}, closed form {want}"
    );
    assert_eq!(
        (
            record.faces.len(),
            record.edges.len(),
            record.vertices.len()
        ),
        (19, 53, 36)
    );
}
