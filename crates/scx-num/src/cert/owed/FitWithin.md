A curve fitted under `Proofs::Defer` (research 99, fast mode; rows PF2480, PF2826): the fit is
`scx_nurbs::fit::fit_within_under`'s, the certified search of `fit_within` (the pin's
`refit_within`) with each span's certificate replaced by its sampled estimate, twice the
largest distance seen between the source and the fit at the middles between the fit's own
samples, and the span of the largest estimate halved while any is past the aim. The
estimate is not a bound: nothing between the samples is read. Its callers are a
revolution's offset meridian (`scx_surface::offset_revolved`, PF2826), whose pin
counterpart, `SurfOfRevolution::create_offset_surface` through `CreateSimpleOffset`, fits the
offset generator by `offset_curve_approximation` (`ApproximateCurve`, its gap sampled) in
both modes; and a curve's drop onto a cylinder, cone, sphere or torus
(`scx_surface::fit_drop`, rows SD356 and PF4267), whose pin counterpart, `DropAndTrimCurve`,
accepts each span of its march by samples (`SurfaceDropCurve::span_deviation`), recorded by
`scx_boolean::trim_by_dropped_curves` at body level (`Cx::defer_at(.., None)`);
"twice the distance seen" is the pin's fast-mode rule (#25181) as its fitted
trims' `sampled_trim_gap` and blend spans' `sampled_span_error` take it. Unlike the Sampled
kinds this is no parity debt: under `Proofs::Prove` the same site certifies every span.
The surface built is a revolution of the fitted meridian, exact against its own definition,
so the deferral is recorded on the offset face's first edge that owes no proof
(`Cx::defer_at`).
The site's one fork is `scx_nurbs::fit::fit_within_under` (`BoundSite::FitWithin`, class
`bound(rerun)`, research 105, row PF3301), gated up front on a source that is not a polynomial
B-spline.
Twin: scx-nurbs::fit::within_tests::a_deferred_fit_is_marked_and_within_its_aim_of_the_closed_form.
Accepts: `scx_offset::smooth::moved_meridian`, `scx_local::replace::Fit::read` (the first carries
the edge two pieces of one revolution share, its record deferred as their fits are, row PF7043;
for the second a saddle end's reach reads a deferred meridian's
estimate as the face's allowance under Defer and Sample, row PF4296; scx-offset `join.rs`
notes the deferral with `Cx::defer_at`, converted in PF3479).
Owed: each span's certificate as `fit_within` takes it (FT1's hull for a B-spline source,
the branch and bound of `|source - fit|` for any other), the meridian refitted under Prove
where a span's certificate is past the aim, and the face's edges remade on that surface.
