A loft's flat wall with a curved side (`scx_make` `loft::grid::Wall::flatten`, row `PF6572`) that is
built with its shape not settled: two of its sides come within the resolution of each other away
from a corner they share (`scx_curve::Curve::meetings`), or that search does not prove it found
every such place, and no fold is proved either (`loft::wall_fold`); or the bound on the area its
sides run round does not settle its sign, and the wall stays the skin's piece. A proved fold (a
disc wider than the zone covered the wrong way round, or twice) is refused, and a wall whose sides
are proved to meet at their corners only owes nothing. The pin reads neither: it takes the plane's
side at the middle of the skin (`skin_flat_walls::flat_spline_plane_within`) and builds a crossing
wall too.
Owed: every meeting of the sides enclosed and which way they pass there, so that the wall is proved
simple within the zone or proved folded.
