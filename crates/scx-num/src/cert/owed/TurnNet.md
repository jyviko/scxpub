The net of a round's run at a turn mitre whose solve reads the nets as surfaces (row PF3747;
`corner::mitre`: the nets' general intersection and its certificate, the rails' feet on a
shared support against the zone, row PF2539): under `Proofs::Sample` the net is the pin's
sampled fit (`Blend::to_nurbs_deferred`: each span's ends solved in `f64`, its sample points
checked against the allowance and the span halved while over, as the pin's
`FilletIntersector::test_span_accuracy` accepts its spans with "Certify geometry" off), and
the mitre decides on it as the pin's does; under `Proofs::Prove` and `Proofs::Defer` the net is
certified (`Blend::to_nurbs_across`) whatever the caller asks. A decision site (class
`decision`): a sampled net, within the allowance but not as near as a certified one, can turn
the mitre's decisions (`blend_mitre`, `blend_corner_solve`, a marched rib), recorded
`Basis::Decided` on the face, settled only by a re-run of the feature under Prove. A revolved
or walled round's exact net is the same under both arms and is not marked.
Twin: scx-difftest::t_fillets::a_turn_mitre_s_nets_are_sampled_decisions_under_sample_only
Owed: none beyond the Prove arm, which scx has (the certified net); a re-run under
`Proofs::Prove` replaces the sampled net and the mitre built on it.
