# Proof supplement to Release 14 §3

The archived release asserted that the nonadverse support-cut boxes have negative type. Its checker tested the full parent cuts but did not explicitly verify the intersections used in that step.

If (C_s) is the support cut and (C_t) the vector's sign cut, the relevant endpoint uses (C_s\cap C_t). For nonadverse (t) its tangent energy on that sign orthant is at least that of (C_t), since removed terms on crossing edges are nonpositive. For each of the seven adverse (t), the accompanying `geometry.py` checks every intersection with a nonadverse (s) exactly at (293/500): 14,287 tests, 12,098 distinct graphs, all strictly positive definite on the tangent.

This supplies the omitted verification. The statement and archived files of Release 14 are unchanged.
