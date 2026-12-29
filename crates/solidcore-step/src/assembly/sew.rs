//! A closed shell whose faces share no topology: a writer that exports face by face bounds each
//! face with EDGE_CURVEs and VERTEX_POINTs of its own, at the points and on the curves its
//! neighbours' are. ISO 10303-42 has every edge of a closed shell used by two of its faces
//! (`closed_shell`, informal proposition 2), so such a shell is closed only once its faces'
//! coincident vertices and edges are one: sewing, as every exchange reader's healing does.
//!
//! The reader already joins two VERTEX_POINTs at one point where they meet along a loop (an
//! edge's two ends, consecutive uses: `Builder::meet` in `crate::topology`), and makes one edge
//! of two on the same vertices over one curve record and interval ([`Assembly::merge_twin_edges`]).
//! What a shell of unsewn faces lacks is the join across faces: here each vertex of an edge only
//! one face uses (a free edge, the event that the shell is open) is joined to the other free
//! edges' vertices whose points are one within their tolerances (the kernel's
//! [`solidcore_ops::vertex_meet::points_meet`], the test `Builder::meet` makes), never two ends
//! of one edge. Then the twin edges are one by [`Assembly::merge_twin_edges`], as for a file that
//! writes an edge twice on shared vertices. A closed shell with no free edge is left as it is.
//!
//! Deviations: none.

use std::collections::HashSet;

use super::{Assembly, Bound, R};

impl Assembly<'_> {
    /// Joins the coincident vertices of the free edges (each used by one face) of the faces in
    /// `shells`, and returns how many vertices were joined into others.
    pub(super) fn join_free_vertices(&mut self, shells: &[Vec<(u32, bool)>]) -> R<usize> {
        let mut uses: Vec<u32> = vec![0; self.edges.len()];
        for &(f, _) in shells.iter().flatten() {
            for l in self.faces.get(f as usize).map(|f| f.loops.as_slice()).unwrap_or(&[]) {
                if let Bound::Edges(es) = l {
                    for (e, _) in es {
                        let n = uses.get_mut(*e as usize).ok_or("edge reference")?;
                        *n += 1;
                    }
                }
            }
        }
        let mut free: Vec<u32> = Vec::new();
        for (e, n) in uses.iter().enumerate() {
            if *n == 1 {
                let edge = self.edges.get(e).ok_or("edge reference")?;
                free.extend(edge.vertices);
            }
        }
        if free.is_empty() {
            return Ok(0);
        }
        free.sort_unstable();
        free.dedup();
        // The two ends of any edge stay apart, whatever their points.
        let ends: HashSet<(u32, u32)> = self.edges.iter().map(|e| (e.vertices[0].min(e.vertices[1]), e.vertices[0].max(e.vertices[1]))).collect();
        // Swept along x: two points meet only within the sum of their tolerances, at most twice
        // the largest.
        let mut keyed = Vec::new();
        for &v in &free {
            keyed.push((self.vertices.get(v as usize).ok_or("vertex reference")?.point[0], v));
        }
        keyed.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
        let reach = 2.0 * free.iter().filter_map(|&v| self.vertices.get(v as usize)).map(|v| v.tolerance).fold(0.0, f64::max);
        let mut parent: Vec<u32> = (0..self.vertices.len()).map(|i| u32::try_from(i).map_err(|_| "too many vertices")).collect::<Result<_, _>>()?;
        let root = |parent: &[u32], mut v: u32| -> R<u32> {
            loop {
                let p = *parent.get(v as usize).ok_or("vertex reference")?;
                if p == v {
                    return Ok(v);
                }
                v = p;
            }
        };
        let mut joined = 0;
        for (i, &(xi, a)) in keyed.iter().enumerate() {
            for &(xj, b) in keyed.iter().skip(i + 1) {
                if xj - xi > reach {
                    break;
                }
                let (ra, rb) = (root(&parent, a)?, root(&parent, b)?);
                if ra == rb || ends.contains(&(a.min(b), a.max(b))) || ends.contains(&(ra.min(rb), ra.max(rb))) {
                    continue;
                }
                let (keep, drop) = (ra.min(rb), ra.max(rb));
                let (k, d) =
                    (self.vertices.get(keep as usize).ok_or("vertex reference")?, self.vertices.get(drop as usize).ok_or("vertex reference")?);
                let Some(tolerance) = solidcore_ops::vertex_meet::points_meet(k.point, k.tolerance, d.point, d.tolerance) else { continue };
                *parent.get_mut(drop as usize).ok_or("vertex reference")? = keep;
                self.vertices.get_mut(keep as usize).ok_or("vertex reference")?.tolerance = tolerance;
                joined += 1;
            }
        }
        if joined == 0 {
            return Ok(0);
        }
        let mut to = Vec::new();
        for v in 0..parent.len() {
            to.push(root(&parent, u32::try_from(v).map_err(|_| "too many vertices")?)?);
        }
        let at = |v: u32| to.get(v as usize).copied().ok_or_else(|| "vertex reference".to_string());
        for e in &mut self.edges {
            e.vertices = [at(e.vertices[0])?, at(e.vertices[1])?];
        }
        for face in &mut self.faces {
            for l in &mut face.loops {
                if let Bound::Vertex(v) = l {
                    *v = at(*v)?;
                }
            }
        }
        Ok(joined)
    }
}
