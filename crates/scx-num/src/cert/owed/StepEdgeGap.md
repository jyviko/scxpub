A STEP import's edge gap from a spline or procedural face under `Proofs::Defer` and
`Proofs::Sample` (rows PF3501, SD147; procedural faces, such as a revolution the pin reads on its
spline form, row PF5824). Under Prove the import's gaps step proves each edge's curve against each face's
whole surface (`OnSurface::prove_then`), to raise the edge where it stands off past the zone; on
a spline face that search is most of the import (26 of 61 ms on SolidCraft's spindle pin end,
all within the zone). The pin measures no such gap on import: it fits the face's trims and takes
the fit's own distance as the edge's raise (`Kernel::with_sampled_trim_raise`, upstream's raise;
`sampled_trim_raise_distance` with "Certify geometry" off). The Sample arm does the same: the
gaps step leaves the edge's gap on a spline face to the fitted pcurve (whose bound is deferred,
`Owed::PcurveEdgeGap`), records no raise, and the edge records the deferral at accuracy zero
(its reach the zone, as with no record). An edge the fit cannot place within the zone (one that
stands off its face) refuses the build, or the import check finds it, and the body is then built
again with the gap proved, as under Prove (`scx_step::build`): a sampled build never keeps an edge
off its face. Owed: the gap search of the edge's curve against the face's surface to half the
zone, which the import check runs anyway on every edge (`Scope::Import` proves each edge's own
record whatever its basis), so the deferral is paid before the body is returned.
Twin: scx-step::analytic::a_sampled_import_proves_an_edge_standing_off_its_spline_face
