Whether a thickened spline sheet meets itself, left to the body's check under `Proofs::Defer`
and `Proofs::Sample` (row PF4462, ruled 12-15): `thicken` proves each group of faces on one
spline surface one to one swept between its two heights (`scx_offset::sweep::one_to_one`,
row PF655) before it builds, and leaves out of the built solid's own crossing check the pairs
that proof decides (each face against its image in the other layer; for a sheet on one
surface, the whole check). Under Defer and Sample the sweep is not asked: each face is tested
for a fold by its layer's own offset (the fit's fold check over the face's box, the test
`Read::folds` names a failed sweep's refusal by), as the pin tests each face's offset as it is
made (`refuse_singular_or_folding_offset`, `offset_executive/p2.rs`), a fold refusing as
before, and the solid is built. That is the pin's route, its pin method: its
`OffsetExecutive::shell_brep` with `create_offset_solid` runs that fold test on each face and
takes the result by its topology, asking nothing more of a thickened sheet. A sheet whose layers meet without folding (an open loop whose ends lean together) is
built under Defer and Sample, where Prove refuses it; the per-feature check
(`scx_check::check_feature`) asks every pair of the new body's faces, all made by the feature,
and finds it there. A bound site, `bound(in_place)`: noted on the group's first face, settled
on one of its edges.
Under `Proofs::Prove` a sweep the proof leaves undecided (`scx_offset::sweep::Sweeps::Undecided`,
its bounds reached with no fold and no meeting found, row PF6570) is owed the same way, on the
same face; one found to fold is refused, and one with two points inside its faces proved to have
one image (`Sweep::proved_meeting`).
Owed: the sweep's proof (`sweep::one_to_one`) for each group, or the crossing check of the
built solid's pairs it leaves out, after which the solid is proved not to meet itself.
Twin: scx-offset::thicken_spline::a_trough_thickens_unswept_under_sample_with_the_sweep_owed
