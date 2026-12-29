//! What one blend works out more than once, kept while it is tried more than one way.
//!
//! Not upstream. A refused blend is tried again: with a seam taken off its chain, with its sides
//! at joints rolled over, at a looser tolerance, at the size it was refused naming. Most of its
//! bands are the same each time, and so are two things that take most of the time: the proof
//! that a round's net is its ball's (a section's certificate), and the balls that touch a face
//! at a point, which say where two bands meet. Between [`keep_answers`] and the end of its
//! [`KeptAnswers`], either one asked for again on this thread is the one worked out before.
//!
//! Both are functions of what they are asked with. Each is kept by the digest
//! ([`crate::geom::content`]) of all of that: the surfaces and curves, every number to the last
//! bit, and the kernel's tolerances and fixes. So an answer kept is the answer that would be
//! worked out. One whose surfaces have no digest is worked out each time, and nothing is kept
//! with [`Kernel::memoize_curve_caches`] off.

use core::cell::RefCell;
use core::marker::PhantomData;
use std::collections::HashMap;

use super::fillet_section::station::GnStation;
use crate::error::Result;
use crate::geom::certificates::{self, Proof};
use crate::geom::content::{Content, ContentId, Digest};
use crate::geom::extent2d::Extent2d;
use crate::surface::offset_surface::OffsetSurface;
use crate::{Kernel, Point3};

/// The most stations kept in certificates, some 160 MiB of them (10 KiB each): past it they
/// start again empty.
const MOST_STATIONS: usize = 1 << 14;

/// The most balls kept: past it they start again empty.
const MOST_BALLS: usize = 1 << 20;

/// A section's certificate: its stations, bound, spans, `[certifications, halvings]` and whether
/// each span was proved with room.
pub(crate) type Certified = (Vec<GnStation>, f64, usize, [usize; 2], bool);

/// A ball touching two faces: its radius, the distance between its contacts and its centre.
pub type Ball = Option<(f64, f64, Point3)>;

#[derive(Default)]
struct Kept {
    /// The certificates, each with the pieces it enclosed.
    certified: HashMap<ContentId, (Result<Certified>, usize)>,
    /// The stations in them.
    stations: usize,
    balls: HashMap<ContentId, Ball>,
}

std::thread_local! {
    /// The answers kept on this thread; `None` outside every [`KeptAnswers`].
    static KEPT: RefCell<Option<Kept>> = const { RefCell::new(None) };
}

/// Answers are kept on this thread until this is dropped ([`keep_answers`]).
#[derive(Debug)]
#[must_use]
pub struct KeptAnswers {
    /// Whether this is the outermost one, which drops what was kept.
    outermost: bool,
    /// It is dropped on the thread it was made on.
    here: PhantomData<*const ()>,
}

/// Keeps the certificates and balls that this thread works out until the answer is dropped.
pub fn keep_answers() -> KeptAnswers {
    let outermost = KEPT.with(|kept| {
        let mut kept = kept.borrow_mut();
        let outermost = kept.is_none();
        kept.get_or_insert_with(Kept::default);
        outermost
    });
    KeptAnswers {
        outermost,
        here: PhantomData,
    }
}

impl Drop for KeptAnswers {
    fn drop(&mut self) {
        if self.outermost {
            KEPT.with(|kept| kept.replace(None));
        }
    }
}

/// Whether answers are kept on this thread.
fn keeping() -> bool {
    KEPT.with(|kept| kept.borrow().is_some())
}

/// The digest of what `write` writes, with the kernel inputs; `None` where nothing is kept.
fn asked(
    k: &Kernel,
    proof: Proof,
    write: impl FnOnce(&mut Digest) -> Option<()>,
) -> Option<Digest> {
    if !keeping() {
        return None;
    }
    certificates::key_digest(k, proof, true, |d| {
        d.bool(k.uncertified());
        d.bool(k.trying_size);
        write(d)
    })
}

/// `make`'s certificate, its pieces counted into `pieces`, or the one kept for what `write`
/// writes. A certificate told to stop is no answer and is not kept.
pub(crate) fn certified_or(
    k: &Kernel,
    write: impl FnOnce(&mut Digest) -> Option<()>,
    pieces: &mut usize,
    make: impl FnOnce(&mut usize) -> Result<Certified>,
) -> Result<Certified> {
    let Some(key) = asked(k, Proof::SectionInOneBlend, write).map(|d| d.finish()) else {
        return make(pieces);
    };
    let found = KEPT.with(|kept| {
        let kept = kept.borrow();
        kept.as_ref()
            .and_then(|kept| kept.certified.get(&key).cloned())
    });
    if let Some((answer, enclosed)) = found {
        *pieces = enclosed;
        return answer;
    }
    let answer = make(pieces);
    if !matches!(&answer, Err(e) if e.is_cancelled()) {
        let stations = answer.as_ref().map_or(0, |made| made.0.len());
        KEPT.with(|kept| {
            if let Some(kept) = kept.borrow_mut().as_mut() {
                if kept.stations.saturating_add(stations) > MOST_STATIONS {
                    kept.certified.clear();
                    kept.stations = 0;
                }
                kept.stations = kept.stations.saturating_add(stations);
                kept.certified.insert(key, (answer.clone(), *pieces));
            }
        });
    }
    answer
}

/// What a ball's search reads of its solver: the digest of the two faces' offsets as they are
/// now, their `domains` and `numbers`. `None` where no answer is kept or a face has no digest.
#[must_use]
pub fn ball_search(
    k: &Kernel,
    offsets: [&OffsetSurface; 2],
    domains: &[Extent2d; 2],
    numbers: &[f64],
) -> Option<Digest> {
    asked(k, Proof::BallInOneBlend, |d| {
        for (offset, domain) in offsets.into_iter().zip(domains) {
            offset.content_head(d, |extended, d| extended.content(d))?;
            let base = offset.base_surface();
            base.content(d)?;
            // the zone of the face a surface reaches, which its content leaves out
            let zone = base.owner_zone_tol_3d();
            d.bool(zone.is_some());
            d.f64(zone.unwrap_or(0.0));
            domain.content(d)?;
        }
        d.f64s(numbers);
        Some(())
    })
}

/// The key of one ball of a `search` ([`ball_search`]), asked with `numbers`.
#[must_use]
pub fn ball_key(search: &Digest, numbers: &[f64]) -> ContentId {
    let mut d = *search;
    d.f64s(numbers);
    d.finish()
}

/// The ball kept under `key`.
#[must_use]
pub fn kept_ball(key: ContentId) -> Option<Ball> {
    KEPT.with(|kept| {
        let kept = kept.borrow();
        kept.as_ref().and_then(|kept| kept.balls.get(&key).copied())
    })
}

/// Keeps `ball` under `key`.
pub fn keep_ball(key: ContentId, ball: Ball) {
    KEPT.with(|kept| {
        if let Some(kept) = kept.borrow_mut().as_mut() {
            if kept.balls.len() >= MOST_BALLS {
                kept.balls.clear();
            }
            kept.balls.insert(key, ball);
        }
    });
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use core::cell::Cell;

    use super::*;
    use crate::error::SolidError;

    /// A certificate is made once for each thing asked while answers are kept, a refusal and the
    /// pieces with it; one told to stop is asked again; outside, each is made.
    #[test]
    fn a_certificate_is_made_once_while_kept() {
        let k = Kernel::default();
        let made = Cell::new(0_usize);
        let ask = |x: f64, answer: Result<Certified>| {
            let mut pieces = 0;
            let got = certified_or(
                &k,
                |d| {
                    d.f64(x);
                    Some(())
                },
                &mut pieces,
                |pieces| {
                    made.set(made.get() + 1);
                    *pieces = made.get();
                    answer
                },
            );
            (got, pieces)
        };
        let proof = |bound: f64| Ok((Vec::new(), bound, 1, [1, 0], true));
        let _ = ask(0.0, proof(1.0));
        let _ = ask(0.0, proof(1.0));
        assert_eq!(made.get(), 2);
        let kept = keep_answers();
        let first = ask(0.0, proof(1.0));
        assert_eq!(first.1, 3);
        {
            // an inner one leaves what is kept
            let _inner = keep_answers();
        }
        assert_eq!(ask(0.0, proof(2.0)), first);
        assert_eq!(ask(-0.0, proof(2.0)).1, 4);
        let refused = ask(1.0, Err(SolidError::invalid_input("test", "refused")));
        assert_eq!(ask(1.0, proof(2.0)), refused);
        assert_eq!(made.get(), 5);
        drop(kept);
        assert_eq!(ask(0.0, proof(2.0)).1, 6);
    }

    /// A ball is kept under the search and the numbers it was asked with.
    #[test]
    fn a_ball_is_kept_for_its_search_and_numbers() {
        let search = Digest::new();
        let key = ball_key(&search, &[1.0, 0.0]);
        keep_ball(key, None);
        assert_eq!(kept_ball(key), None);
        let _kept = keep_answers();
        keep_ball(key, Some((1.0, 2.0, Point3::ZERO)));
        assert_eq!(kept_ball(key), Some(Some((1.0, 2.0, Point3::ZERO))));
        assert_eq!(kept_ball(ball_key(&search, &[1.0, -0.0])), None);
    }
}
