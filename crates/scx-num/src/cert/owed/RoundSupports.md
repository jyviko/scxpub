Whether a round stored with a sampled net is tangent to its supports along its rails, so that a
shell deeper than the round takes it off the cavity's source (row PF7689, `scx_offset::drop`). A
round stored under Prove carries a net with a bound and goes by its definition. One stored under
`Proofs::Sample` carries the pin's sampled fit, which has none: under Sample it goes by its definition
where the fit is held to the tolerance at its samples (`scx_offset::sampled::round_supports`), and a
net that leaves its definition between the samples is not seen. Only for a round where it was made: the
fit's miss is in the lengths it was made in, so one moved or scaled since goes the way of Prove. Under `Proofs::Prove` and
`Proofs::Defer` each of its edges is proved tangent instead, and where one is not proved the round
stays and the shell may be refused. The pin takes no round off: it offsets every face and mates the
neighbours of a collapsed one.
Twin: scx-offset::acid_tower_shells::a_rounded_tower_is_shelled_under_sample
Owed: a bound on the stored net's distance from the round it is fitted to, over its whole length.
