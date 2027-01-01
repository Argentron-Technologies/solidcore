//! A thread ridge screw-swept about a core's axis whose base lies on the core's cylinder (an
//! LLM eval's threaded rod, written the way models write threads): the ridge's base sweeps the
//! exact cylinder of the core, so the two share that strip and nothing else. Against the
//! closed forms: a profile in a plane through the axis, carried by the screw motion, sweeps
//! its area times 2 pi times its centroid's radius per turn (the motion along the axis lies
//! in the profile's plane and sweeps no volume).
#![allow(clippy::unwrap_used, clippy::indexing_slicing)] // test

use std::f64::consts::{PI, TAU};

use solidcore_ops::boolean::boolean;
use solidcore_ops::sweep::{screw_sweep, Curve};
use solidcore_ops::{make_cylinder, Body, BooleanOp, CheckLevel};

/// The core: radius 8, z from 0 to 40.
fn core() -> Body {
    make_cylinder([0.0; 3], 8.0, 40.0).unwrap()
}

const CORE: f64 = PI * 64.0 * 40.0;
/// 8 turns of pitch 4 about z.
const TURNS: f64 = 8.0;
/// The triangle 3 wide at r = 8 and 2 high, its centroid at r = 8 + 2/3.
const RIDGE: f64 = 3.0 * TAU * (8.0 + 2.0 / 3.0) * TURNS;

/// The closed polyline through `points` in the plane y = 0, as (r, z).
fn section(points: &[[f64; 2]]) -> Vec<Curve> {
    let at = |p: [f64; 2]| [p[0], 0.0, p[1]];
    (0..points.len())
        .map(|i| Curve::Line {
            start: at(points[i]),
            end: at(points[(i + 1) % points.len()]),
        })
        .collect()
}

/// `profile` screw-swept 8 turns of pitch 4 about z, as SolidCraft and faber sweep a thread
/// (walls within pitch 1e-4 of their screw surfaces).
fn screwed(profile: &[[f64; 2]]) -> Body {
    screw_sweep(
        &section(profile),
        [0.0; 3],
        [0.0, 0.0, 1.0],
        4.0,
        TURNS,
        None,
        4e-4,
    )
    .unwrap()
}

/// The triangle on the core's surface, centred at z = 4.
fn ridge() -> Body {
    screwed(&[[8.0, 2.5], [10.0, 4.0], [8.0, 5.5]])
}

/// The same with a 0.5 stub inside the core (the eval's reference).
fn sunk_ridge() -> Body {
    screwed(&[[7.5, 2.5], [8.0, 2.5], [10.0, 4.0], [8.0, 5.5], [7.5, 5.5]])
}

fn volume(b: &Body) -> f64 {
    b.volume(1e-8).unwrap()
}

fn valid_of_volume(b: &Body, want: f64) {
    assert_eq!(b.solid_count().unwrap(), 1);
    let report = b.check(CheckLevel::All).unwrap();
    assert!(report.is_valid(), "{}", report.text);
    let got = volume(b);
    assert!(
        (got - want).abs() <= 1e-9 * want,
        "volume {got}, want {want}"
    );
}

#[test]
fn a_screwed_ridge_whose_base_lies_on_the_core_joins_cuts_and_meets_it_along_a_face() {
    let r = ridge();
    let v = volume(&r);
    assert!((v - RIDGE).abs() <= 1e-9 * RIDGE, "ridge {v}, want {RIDGE}");
    // they share the cylinder strip under the base and no volume
    valid_of_volume(
        &boolean(core(), ridge(), BooleanOp::Union).unwrap().unwrap(),
        CORE + RIDGE,
    );
    valid_of_volume(
        &boolean(core(), ridge(), BooleanOp::Subtract)
            .unwrap()
            .unwrap(),
        CORE,
    );
    assert!(boolean(core(), ridge(), BooleanOp::Intersect)
        .unwrap()
        .is_none());
}

#[test]
fn a_screwed_ridge_sunk_into_the_core_adds_its_part_outside() {
    // the stub, 0.5 x 3 at r 7.5 to 8, lies inside the core
    let stub = 1.5 * TAU * 7.75 * TURNS;
    valid_of_volume(
        &boolean(core(), sunk_ridge(), BooleanOp::Union)
            .unwrap()
            .unwrap(),
        CORE + RIDGE,
    );
    valid_of_volume(
        &boolean(core(), sunk_ridge(), BooleanOp::Subtract)
            .unwrap()
            .unwrap(),
        CORE - stub,
    );
    valid_of_volume(
        &boolean(core(), sunk_ridge(), BooleanOp::Intersect)
            .unwrap()
            .unwrap(),
        stub,
    );
}
