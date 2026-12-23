A sheet's face grown past an edge (row PF7303, `scx_local::extend_sheet`, `extend/own_face.rs`)
is asked whether the extension runs back through the face it continues, or through itself: its surface is
proved one to one over the grown face's parameters, and where two parts of it come near each other the
general intersector is asked whether they meet. Where neither settles it (a face that comes back
to touch itself, one too bent for the pieces it may be cut into, a pair the intersector refuses, near parts
of a surface with no net that is it exactly) no crossing
was found and none is ruled out: the sheet stands, owing this on the face, in Sample and Defer. Prove
refuses the extension by name (`ExtendUnsupported::RunBackUndecided`), and a crossing found refuses in every
mode. SolidCraft's kernel (`surface_extend::runs_back_through_nothing`) passes such a sheet with a note that
the check could not be made, and reads a grid of 17 by 17 points where its own intersector refuses.
Owed: the surface proved one to one over the parameters of the grown face outside the old one's.
