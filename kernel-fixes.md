# Kernel fixes on `main`

`main` is upstream solidcore (tangency-labs/solidcore `main` at `ab62149181`, 2026-12-27)
plus only the bug fixes below. Nothing else of the old `mechfaber-perf` line is in it: no
behaviour change, no new kernel feature, no edit of an upstream test's expectations. Every fix
comes with its pinning tests (only added tests). Each one was run on plain upstream first and
failed there, for the reason the fix gives, unless the entry says otherwise.

Eight entries are same-result performance changes (marked "perf"). The review kept them because
they leave every number the same; their tests compare with the old code or the fresh path.

## Kept fixes

### 1. perf(offset): Bernstein forms split and multiplied in place
- What was wrong: nothing wrong with the results. The offset certificate's de Casteljau splits
  allocated a new vector per level, so a swept tube shell took 3.2 s (spline tube 13.2 s).
- Fix: the splits and products run in one scratch buffer. They do the same operations on the
  same operands in the same order, so every coefficient is the same number.
- Files: `crates/solidcore-offset/src/offset/construction/bernstein.rs`
- Test: `products_and_splits_are_the_reference_numbers_bit_for_bit` (checks bit for bit against
  the previous code)

### 2. STEP import: a solid's faces that have edges and vertices of their own are sewn
- What was wrong: when every face of a CLOSED_SHELL has its own EDGE_CURVEs and VERTEX_POINTs
  (exported face by face), the shell was read as open.
- Fix: the coincident vertices of free edges are joined (by the kernel's `points_meet`), and
  then twin edges are merged.
- Files: `crates/solidcore-step/src/assembly.rs`, `crates/solidcore-step/src/assembly/sew.rs` (new)
- Test: `topology::tests::a_closed_shell_of_faces_with_edges_of_their_own_is_sewn`
  (fixture `tests/fixtures/holed-cube-faces-unsewn.step`)

### 3. STEP import: twin edges are paired by curve record, not by vertices alone
- What was wrong: two edges on the same vertices were merged even when they lay on different
  curves. Closed edges (one vertex) were never paired, so a torus whose seam uses are written as
  separate edges stayed open.
- Fix: twins are the two edges on one curve record over one interval. If a third edge is alike,
  all of them are left as written.
- Files: `crates/solidcore-step/src/assembly.rs`
- Test: `topology::tests::a_torus_whose_seam_uses_are_edges_of_their_own_is_sewn`
  (fixture `tests/fixtures/torus-face-unsewn-seams.step`)

### 4. HLR: a trim parity path turning on a vertex keeps its parity
- What was wrong: `Trim::contains` counted a crossing at the corner of the parity path twice,
  or not at all, when the corner lay on a vertex of the trim. Points inside a face were then
  classified as outside it (the silhouettes of a shaft's cross hole were drawn visible).
- Fix: both legs of the path use one symbolic perturbation (simulation of simplicity), and a
  crossing on a vertex is taken exactly at the vertex.
- Files: `crates/solidcore-hlr/src/hlr/trim.rs`
- Tests: `hlr::trim::tests::a_parity_path_turning_on_a_vertex_keeps_its_parity`,
  solidcore-ops `hlr::tests::a_cross_holes_silhouettes_are_hidden_behind_the_wall_in_front`

### 5. HLR: a freeform outline along a closed chart's seam is traced
- What was wrong: on a chart closed on itself, the two seam columns were sampled separately with
  one-sided normals that differ by rounding. A silhouette lying on the seam had no sign change and
  was lost.
- Fix: the seam samples take one value, and chart points past a closed end wrap to their surface
  point.
- Files: `crates/solidcore-hlr/src/hlr/silhouette.rs`
- Test: `hlr::tests::a_freeform_outline_along_the_faces_seam_is_traced`

### 6. Torus offset: every net column moves by the core circle's point
- What was wrong: `Torus::create_offset_surface` read each column's direction from each
  generator row's own point. A row on the axis divided zero by zero and stayed a point, and a row
  past the axis moved the wrong way. The offset net then left the offset torus, so a shell of a
  wall closed by a pit tip was refused (R 25) or built on the wrong net (R 15).
- Fix: the columns' directions are read from the row farthest from the axis.
- Files: `crates/solidcore-kernel/src/surface/torus.rs`
- Tests: `surface::torus::tests::a_spindle_torus_offset_net_lies_on_the_offset_torus_past_and_on_the_axis`
  (fails on upstream, passes with the fix), and solidcore-ops
  `offset::tests::a_pit_tipped_wall_shells_with_its_tip_inset_to_a_sphere_cap`.
- Open: the end-to-end shell test is marked `#[ignore]`. On plain upstream it fails because the
  body is refused ("not a closed solid facing out"). With the fix, the shell builds on this
  upstream, but the first case (R 25, hw 10, wall 1.5) measures 7876.97789 against the closed
  form 7876.98296, which is 6.4e-7 relative where the test asks for 1e-9. On the old base
  (upstream as of 2026-12-15) it passed, so one of the 93 newer upstream commits changes the
  shell's cavity there. That has not been bisected yet.

### 7. HLR: ray hits on helical B-spline faces are no longer lost (threaded parts)
- What was wrong: `Nurbs::ray` started Newton from coarse grid cells and lost hits. On the iso
  view of a threaded rod, 3.9 mm of hidden thread was drawn visible, compared with OCCT. It also
  took 12 s.
- Fix: rays solve the surface's rational Bezier pieces, held in a bounding-volume hierarchy. A
  piece is solved by Newton only where its control net proves a single crossing. Ruled-patch
  silhouettes are found per line in closed form. Spline trims and screen samples take the samples
  their curvature needs, never more than the old counts.
- Files: `crates/solidcore-hlr/src/hlr.rs`, `hlr/patches.rs` (new), `hlr/silhouette.rs`,
  `hlr/spline.rs`, `hlr/surface.rs`, `hlr/trim.rs`
- Tests: `hlr::patches::tests::rays_find_every_crossing_of_a_corrugated_patch_once`,
  `hlr::patches::tests::a_ray_missing_the_patch_evaluates_nothing`,
  `hlr::tests::a_ruled_patchs_silhouette_is_found_on_each_of_its_lines`,
  `hlr::tests::a_ruled_patchs_line_square_to_the_sight_is_its_silhouette_whole`,
  `hlr::tests::a_spline_boundary_is_sampled_as_its_curvature_needs`,
  `hlr::tests::a_spline_edge_is_drawn_from_a_chord_per_control_point`,
  `hlr::tests::a_bezier_part_by_de_casteljau_is_the_kernels_part`
- Note: these tests exercise code that is new in this fix, so they cannot run on upstream. This
  is not a pure bug fix (see "Not purely a bug fix" below).
- Left out of upstream (2026-12-26): `eee1544da7` (Merge #38210) bounds the cells of the sample grid
  that `Nurbs::ray` searches. It makes the old search faster but still starts Newton from the
  cells, which is what lost hits here, so `solidcore-hlr` is ours whole. Its two tests
  (`a_ray_finds_on_a_spline_face_what_a_search_of_every_cell_finds`,
  `a_cell_with_a_side_too_short_to_square_is_kept_within_its_reach`) test only that search and are
  left out with it.

### 8. STEP import: arc and spline edge ends a hair off a knot are read on it; zigzag nets refined
- What was wrong: imported bodies failed the kernel check because of exporter rounding. An arc
  ending 1.6e-12 rad past a quarter line, or a B-spline edge ending about 1e-11 short of a knot,
  kept a span of no length (a cusp and coincident control points: SmBSplineCurve tests 1, 3, 13,
  14, 15). A spline net zigzagging over a smooth surface failed SmBSplineSurface test 5.
- Fix: such an end is put on the knot, only within a tenth of the zone tolerance and the vertex
  budget. A net that turns back is refined by knot insertion: the same surface on a finer net.
- Since 2026-12-26 the arc part is upstream's own (`conic_ends_on_grid`, Merge #39551); our
  `arc_ends_on_grid` is gone and its test passes on theirs. The spline part and the net stay ours.
- Files: `crates/solidcore-step/src/assembly.rs`, `crates/solidcore-step/src/topology.rs`. The
  fix also makes the kernel's existing exact pcurve cut public
  (`solidcore::eval::pcurve::cut`, wrapped as `solidcore_ops::pcurve::cut`), so that a given
  pcurve can be cut to an edge end that moved onto a knot. Only its visibility changes; the
  code is the same. Both lines come from the old `5413e7721`. The rest of that commit (file
  PCURVEs used) is a DROP item and is not here.
- Tests: `topology::tests::an_arc_a_hair_past_its_quarter_lines_keeps_no_empty_span_and_checks_cleanly`,
  `topology::tests::a_spline_edge_ending_a_hair_short_of_a_knot_is_read_on_the_knot`,
  `topology::tests::a_patch_whose_net_zigzags_over_a_smooth_surface_is_read_on_a_refined_net`

### 9. ops tests: a screwed thread ridge whose base lies on the core's cylinder (test only)
- No kernel change. These tests pin upstream's behaviour, and they pass on plain upstream.
- Files: `crates/solidcore-ops/tests/thread_on_core.rs`
- Tests: `a_screwed_ridge_whose_base_lies_on_the_core_joins_cuts_and_meets_it_along_a_face`,
  `a_screwed_ridge_sunk_into_the_core_adds_its_part_outside`

### 10. Offset: a face built through the domain boolean keeps its edges' parameters
- What was wrong: the 2D domain boolean returned its pieces with parameters of their own.
  `insert_breaks` then split a wall's rim at a point that is no vertex, and the offset was
  refused (EdgeVanishes / status 1001, ogive-tipped wall).
- Fix: each returned piece takes the parameters of the UV trim curve it lies on.
- Files: `crates/solidcore-offset/src/offset/offset_executive/p1.rs`
- Test: solidcore-ops `offset::tests::an_ogive_tipped_wall_shells_and_offsets_to_its_closed_form`

### 11. curve_interval: a full circle starting on its seam reads back as [0, TAU)
- What was wrong: `rem_euclid` of an angle a hair below zero rounds to TAU itself. A full circle
  starting on its seam came out as [TAU, 2 TAU], outside the period, and a six-hole bolt circle
  was refused (`Argument`).
- Fix: a start within 1e-12 of TAU is folded to 0.
- Files: `crates/solidcore-kernel/src/eval/label.rs`
- Test: solidcore-ops `seam_start_interval::a_placed_full_circle_reads_back_as_one_turn_from_its_seam`

### 12. Boolean: edges along exact iso lines are stored as the iso curve (K-B-8)
- What was wrong: a boolean of faces on one closed surface, with their seams in different
  places, puts in an edge along the seam ruling as a curve on the surface. The record cannot
  carry that, so `to_record` refused the result ("an edge curve with no B-spline form has no
  exact record").
- Fix: `after_boolean` stores such an edge as the exact iso curve: the same curve, in the form
  the record carries.
- Files: `crates/solidcore-kernel/src/topology/brep/seam_turn.rs`, `crates/solidcore-ops/src/boolean.rs`
- Test: solidcore-ops `boolean_coincident_seam::a_cut_of_a_wall_across_a_coincident_cylinders_seam_is_written_exactly`
  Since 2026-12-26 upstream joins the two pieces of the cylinder there, so the test expects 19
  faces, 53 edges and 36 vertices. Plain upstream at `ab62149181` passes it too: the test no longer
  shows that the fix is needed.

### 13. Dropped 2026-12-24: the extrusion STEP/NURB round trip (K-FIL-1) is upstream's own fix now
- Upstream `7dbd4da80e` (Merge #34465, `arc_angle_rounding`) allows the same rounding for an arc's
  angle in SmSurfOfExtrusion test 5, so `assert_valid.rs` is upstream's again. Our test is kept
  and passes on it.
- Test: solidcore-ops `extrude_short_arc::a_sweep_of_a_short_arc_far_out_is_valid`

### 14. STEP import: a surface keeps the grid its projections start from (perf, same parameters)
- What was wrong: nothing wrong with the results. The reader rebuilt a spline's search grid for
  every unhinted projection, which was four fifths of a 61 MB assembly's read (167 s, now 19 s).
- Fix: one `uv::Starts` is kept per surface. The same grid gives the same parameters.
- Files: `crates/solidcore-step/src/kernel.rs`
- Test: `topology::tests::a_kept_projection_grid_projects_as_a_fresh_one` (bit for bit against
  the kernel's fresh-grid projection)

### 15. Radial sector: a B-spline face reads as the kind recognised in its net (K-6C-3)
- What was wrong: `on_other_surfaces` treated a B-spline face and the extrusion split off it (the
  analytic recognised in its net, 2.5e-11 apart) as different kinds. It held their coincidence
  while the steps grew past the faces, and the union deleted a face between a solid and the
  outside (SolidLeaks, status 1001). Seen when a bolt was united with the plate it passes through,
  two parts of a STEP assembly; that model is not in this repository.
- Fix: where the two faces' own kinds differ, a B-spline is read as the kind of its recognised
  analytic. Faces whose kinds already matched, or that differ in both readings, are unchanged.
- Files: `crates/solidcore-kernel/src/query/edge.rs`
- Test: `query::edge::tests::a_b_spline_face_and_the_analytic_recognised_in_its_net_are_on_one_surface`
  (the function itself; no boolean of simple shapes was found that fails without the fix)

### 16. Cone residual: the polar table's turn windows are cut at twice their half-width
- What was wrong: the piece beside a turn window was cut a relative 1e-6 past the window's
  half-width. On a table of a tiny sweep (a chamfer cone along a 0.05 degree arc), that is less
  than an ulp of the knot. The piece met the window, and the cone's net was proved a whole sweep
  off the cone. The arc's edge tolerances were raised above their lengths, and the chamfer was
  refused (NotSolidBecause(Invalid)).
- Fix: the cut is at twice the half-width, as the end-snap windows already are. The half-width
  holds 8 u |c|, so the cut stays past the window after rounding.
- Files: `crates/solidcore-kernel/src/query/curve_surface_gap/cone_residual.rs`
- Test: solidcore-ops `blend_tiny_tangent_arc::a_chamfer_along_a_tangent_chain_through_a_tiny_arc_builds_at_the_kernels_tolerance`

### 17. HLR: a curve is split where another ends on it at a tangent
- What was wrong: where one curve ends on another on screen at a tangent (a silhouette running
  out on an edge of its face), the nearly parallel chords could miss each other by more than the
  crossing tolerance. The curve was then not split where its visibility changes.
- Fix: each track end is projected onto the exact image of the curve it lies on, and that curve
  is split there. Upstream has since added `contact_splits`, which cuts an edge at the ends of
  its own faces' silhouettes. This fix is kept beside it, because it also covers a curve ending
  on any other curve: the pinning test (two edges) fails on upstream. An extra split only
  divides a piece that is judged the same way.
- Files: `crates/solidcore-hlr/src/hlr.rs`
- Test: `hlr::tests::a_curve_ending_on_another_at_a_tangent_splits_it_there` (on upstream it
  fails, because the arc is not split)

### 18. perf(line solve): a face's middle tables are kept for every thread, bounded in bytes
- What was wrong: nothing wrong with the results. The certified line pass keeps the derivative
  tables at the middles of a face's pieces, 2,048 for each of 8 faces and per thread, and empties
  them when full. A face with thousands of pieces filled that within one line: on three real
  parts 63 to 87% of the tables made had been made before.
- Fix: one memo a face for all threads, up to 64 MiB each and about 192 MiB for up to 64 faces. A
  table is a function of its key, so an enclosure is the same bit for bit.
- Files: `crates/solidcore-kernel/src/geom/nurbs_enclosure.rs`,
  `crates/solidcore-kernel/src/surface/surface/certified_line.rs`
- Test: `the_memo_gives_the_fresh_enclosure_bit_for_bit` (upstream's)

### 19. perf(surface cache): the base tree of a trimmed cache is kept by the surface's content
- What was wrong: nothing wrong with the results. Upstream keeps the tree on the surface value, so
  a face an operation makes anew built it again from the same net: up to 98% of that time was for a
  net seen before (20 s of 106 s on one part).
- Fix: kernels that share memos also keep the trees by the surface's content digest, noted on the
  first build and kept on the second as upstream's memo does, up to about 128 MiB. The build
  reads its face through the zone tolerance alone, which is in the key. 3,800 trees taken from it on
  real parts were compared with fresh builds: none differed.
- Files: `crates/solidcore-kernel/src/surface/surface_cache/p1.rs`, `crates/solidcore-kernel/src/kernel.rs`
- Test: `surfaces_of_one_content_share_their_base_tree_between_faces`

### 20. perf(union): a union's result that passed the validity check is not checked again
- What was wrong: nothing wrong with the results. `union_all_with` runs `validity_failure` on what
  its booleans made, and our adapter, which checks every boolean's result, ran it again on the same
  B-rep (8% of one part's time).
- Fix: the body keeps the B-rep's write stamps from when the check passed, and the new
  `Body::validity_failure` answers from them while they are the B-rep's stamps, which any write
  changes. 159 answers taken this way on real parts were compared with the check run again: all
  the same.
- Files: `crates/solidcore-ops/src/body.rs`, `crates/solidcore-ops/src/boolean.rs`
- Test: solidcore-ops `a_unions_result_is_not_checked_twice_until_it_is_written_to`

### 21. perf(trim gap): the threads of one trim bound share the net's middle tables
- What was wrong: nothing wrong with the results. Each worker of a bisection started with an empty
  memo and made the tables the caller and the other workers had made.
- Fix: the workers' nets hold the caller's memo. A table is a function of its key.
- Files: `crates/solidcore-kernel/src/query/curve_surface_gap.rs`

### 22. perf(blend): overlapping chamfers and rounds are sized from the bands near each other
- What was wrong: nothing wrong with the results. To name the size a refused blend fits at, the
  size at which every two of its bands meet was searched for, and the least one named. Upstream's
  proof that two bands are too far apart to meet (`band_reach.rs`, their #38996) was not asked for
  chamfers, nor of straight and circular edges kept as splines: a 0.5 chamfer on 224 edges of one
  part took 117 s to refuse, 99% of it there.
- Fix: the proof takes chamfers (where their bands are searched as a ball's), those spline edges
  (`section_symmetry` proves them straight or circular), sizes a rounding apart, which the search
  takes as one size, and the distance between boxes that hold the edges. Two chamfer bands on a
  plane are left out where that distance shows they meet at a larger size than one already found.
  The same refusal now takes 7 s. The pairs left out on 55 real parts were searched as well:
  137,160 ball pairs gave the same answer to the last bit, and none of 8,568 pairs on a plane
  met at a size under the least one named.
- Files: `crates/solidcore-blend/src/blend/fillet_executive/session.rs`, and `band_reach.rs`,
  `ball_regular.rs` and `fit_size.rs` in its `session` folder
- Test: `chamfers_that_overlap_are_sized_from_the_bands_beside_each`,
  `bands_are_apart_only_past_twice_their_widths_and_at_one_size`

### 23. perf(blend): what a refused blend's tries work out alike is worked out once
- What was wrong: nothing wrong with the results. A refused blend is tried again several ways (a
  seam taken off, sides at joints rolled over, a looser tolerance, the size it was refused
  naming), and each try proved the same rounds' nets and searched the same balls again. The
  slowest refusals of two parts took 69 s and 20 s.
- Fix: while one blend is tried, a section's certificate and the balls that touch two faces at a
  point are kept by the digest of everything they are asked with (`geom::content`, with the
  kernel's tolerances and fixes), and dropped when the blend ends. A search that changed its
  solver's surfaces is not kept. The two refusals now take 39 s and 11 s, with the same words.
- Files: `crates/solidcore-kernel/src/blend/repeats.rs` (new), `blend/fillet_section/section.rs`,
  `geom/certificates.rs` (two names); `fit_size.rs` in solidcore-blend's session; one line in
  `crates/solidcore-ops/src/blend.rs`
- Test: `a_certificate_is_made_once_while_kept`, `a_ball_is_kept_for_its_search_and_numbers`

## Already in upstream (skipped)
- **record: a conic frame squared to rounding** (old `828e12eeb`, kernel part,
  `curve/from_parameters.rs`). Its pinning test,
  `curve::from_parameters::tests::a_circle_on_axes_a_rounding_off_goes_back_with_its_frame_squared`,
  passes on plain upstream.
- **Shell: tangent edges at a smooth vertex beside a kept face end at its image** (old
  `532f78bee`, `offset_geometry_creation.rs`). Its pinning test,
  `offset::tests::a_box_rounded_all_round_shells_open_at_its_flat_top`, passes on plain upstream.

## Not purely a bug fix
- **#7 (HLR threaded parts)** mixes a fix with performance work. The fix is that ray hits are no
  longer lost. The trim and screen sampling now take the samples their curvature needs (at most
  the old counts), so drawn output changes slightly even where it was already correct. For
  example, the front view's hidden sharp edges measure 459.6 against OCCT's 459.1, where they
  were 457.7. The review kept it.
- **#16 (cone residual)** moves the cut of every turn window from c ± w(1 + 1e-6) to c ± 2w. The proved
  bound stays a valid bound, but the edge tolerances it gives can differ slightly on tables that
  were already handled correctly.
