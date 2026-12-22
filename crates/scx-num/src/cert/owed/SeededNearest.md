The nearest points of two bodies' faces (row `PF4730`; `scx_bodyq::faces_nearest`, its arm in
`scx-bodyq` `contact/sampled.rs`), found under `Proofs::Sample` as SolidCraft's distance finds
them with the pin (its app adapter, no solidcore method, so the pin method is `none`:
`kernel-solidcore/src/distance.rs`, `body_distance_from_mesh`): from the caller's seeds (the
nearest triangles of the two display meshes), the 128 nearest face pairs, each side's face and its
edges within twice its chord of the seed, each pair of those settled by alternating projections
(closed forms on analytic surfaces, Newton from the last uv on NURBS ones, the edge's foot or
nearer end), and beside that pair the points at which the two features face each other, found from
their axes and centres (`contact/sampled/facing.rs`, the pin's #33138 `settle_from_cores` with
`cad-geom/src/facing.rs`: closed forms against a plane and between two cylinders, at most 32
rounds from a core otherwise), since projections between features nearly side by side hardly turn
towards their nearest pair; a face point off its face is dropped. The nearest kept pair is the
witness and its distance the answer. A minimum no seed leads to is missed, and a settle may stop
at a pair only locally nearest. At or near a contact the projections also converge slowly, by
about the gap over the radius a round and slower than any fixed ratio where the features touch, so
where no facing pair exists (two free-form faces, two cones, some of a free-form face with a
stored one) the 400 rounds end short of the nearest pair and `d` reads too far: a `d` above 0 does
not show that the bodies are clear of each other (row PF6726, a joint search over both faces). The
bracket is `[0, d]`: the witness's points are boundary points, so `d` bounds the gap above;
nothing is proved below it.
Arms prove+sample: `scx_bodyq::faces_contact`'s certified best-first search is the Prove arm
and runs under `Proofs::Prove` and `Proofs::Defer`. A decision site (class `decision`): the
caller reads the distance as the bodies' least distance (SolidCraft's clearance and stand-off
checks), recorded on the fork's `Decision`, settled only by a re-run under Prove.
Twin: scx-make::sc_coped_distance::a_coped_t_stands_off_its_tube_by_the_gap_under_sample
Owed: a certified lower bound meeting the witness's distance: the Prove arm's search, which on
a continuum of equal distances (a cope face coaxial with a tube grown by the gap) spends its
whole budget without closing the bracket (tier L).
