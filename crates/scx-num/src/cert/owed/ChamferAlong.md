A chamfer held from the edge on a bending face (rows `PF4992`, `PF5145`, Brett's ruling D59,
12-17): each foot stands its distance ALONG its face's section in the station's plane, so the
station's system reads the section's length to the foot (`scx_surface::blend::station`'s
`section_arc`: eight-node Gauss-Legendre over the section as a graph on its chord, each node's
point by Newton in `f64`) and holds the feet's straight distances from the spine's point at
the chords those lengths give. The length has no enclosure, so a run of such a chamfer on a
bending face is traced as a sampled run in every mode (`scx_blend` trace, its `sampled` mark),
its faces owing this kind. The pin has no such law (its held chamfer measures setbacks in the
tangent planes at its feet, #30528, whose feet land off the distance asked on a bending face:
docs/12 `chamfer-held-at-feet-short-on-a-round`), so the pin method is `none`.
On an edge that is a fitted curve such a run's spine is the curve its two faces meet in, measured
between the places it is written at and not bounded (row `PF5548`): the debt `RimBetween`, whose doc
says what is measured and that a bend narrower than its stations is missed. A face records one
kind, the lesser of its debts, so such a face names this one and owes both.
Arms: pending (Prove runs the sampled arm too, with the sampled warning).
Owed: an enclosure of the section's length over a box of feet and spine parameters (the
section's arc as a certified integral, or a closed form per surface class), tier L.
