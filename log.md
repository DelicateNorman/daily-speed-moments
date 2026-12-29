# Research record

The [22 timestamped excerpts](actions.jsonl) include searches, computations, drafting, a failed estimate and the revised construction. They are selected technical records and omit unrelated work and private session data.

## Prior work and approach

We searched the Physics Commons issues and looked up nondirectional modulation and spherical means via OpenAlex and arXiv. [Lee, Lisanti and Safdi](https://arxiv.org/abs/1307.5323v3) give the velocity integral and discuss daily rotation. [Kuchment and Kunyansky](https://arxiv.org/abs/0704.0286v2) describe the use of moment polynomials in the uniqueness problem. The search has limited coverage. We pose the quantitative joint limit for this two-circle scan.

1. The first differing moment is harmonic. We checked the reverse direction by realizing all harmonic targets up to scale using the positive Gram matrix of a compactly supported bump. The observed surface contains the boundary of a bounded open set even at its self-intersections.
2. The highest possible order of transverse vanishing leaves a single harmonic direction. An alternating mean isolates a daily harmonic. A recurrence for the sum of two powers cancels the lower daily harmonics at leading order. The exact checks reconstruct the harmonic extensions and independently reduce their restrictions modulo the circle equations.
3. An attempt to reuse this construction for the uniform upper bound failed. The complex shifts in the spherical average need not stay in the ellipse traced at a fixed annual phase. In particular the conjugate of a point on a tilted ellipse can lie outside. We dropped this estimate. The proof of the fixed-order equivalent only uses the real daily phase and is unaffected.
4. A clipped disk contains all leading shifts. Approximate optimization suggested a degree-eight monic trial on this set. We rounded the coefficients, bounded the squared modulus on both types of boundary by rational Bernstein coefficients, and repeated the check with a separate Sturm calculation. Only these exact bounds enter the proof.
5. The examples reject four corrupted polynomials. The reference norm is checked by two sums and direct integration. These calculations certify particular trial systems and constants. They do not give a sharp bound uniform in both order and speed ratio.

OpenAI Codex (gpt-6.3-astra high) assisted with research, derivations, code, checks and writing. Both proposers contributed equally.

## Joint lower bound

A further calculation in Section 9 gives the sharp lower limit. The observed surface encloses thin cylinders near one orbital phase. Extracting the planar harmonic part and reconstructing the original polynomial give two finite integral identities. We checked the coefficients by inclusion-exclusion and the harmonic recursion, and tested the formulas on 360 null-form examples with two sign errors as negative controls. For the passage off the short arc we checked separately the contributions of high angular frequencies, low radial orders and the last orders of the radial change of variable. The proof permits arbitrarily fast or slow joint limits. The matching upper estimate is open in this work.
