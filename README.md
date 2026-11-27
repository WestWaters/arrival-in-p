# ARRIVAL in P — exact solver and verification

Companion code for "A Short Self-Contained Proof that ARRIVAL Is in P".

It builds on Chenglin Fan and Jeonseong Kim, [*A Polynomial-Time Algorithm for ARRIVAL*](https://arxiv.org/abs/2611.33785)
(arXiv:2611.33785, 2026). `fankim.py` implements their algorithm from the paper. The other files are additions:
a multi-token generalisation with binary-encoded token counts, a reduction from multi-token to single-token ARRIVAL, and
checks of the two lemmas the short proof relies on.

Requires Python 3.10+ and `python-flint` (`pip install -r requirements.txt`).

| File | What it does |
| --- | --- |
| `fankim.py` | Single-token solver (discounted hybrid fixed point, refinement, exact rounding). `python fankim.py` checks it against the plain walk |
| `multiarrival.py` | Multi-token solver with binary token counts; `python multiarrival.py` runs 600 random checks vs simulation |
| `multibig.py` | Huge token counts (up to 2^100) vs independent bulk firing |
| `lemmas.py` | Checks the rounding lemma (at Q = T^2+1) and the spliced-rule lemma on every round |
| `gadget.py` | Multi-token to single-token counter-gadget reduction, checked on 300 instances |
| `ma2.py` | Instrumented copy of the multi-token solver used by `lemmas.py` |

## Results

Every check, as shipped, on a clean install (Python 3.14, python-flint 0.9.0):

| Check | Result |
| --- | --- |
| `fankim.py` — single-token solver vs the plain walk | 300 / 300 match |
| `multiarrival.py` — multi-token solver vs step-by-step simulation | 600 / 600 exact (departure counts and terminal arrivals); at most n + 1 rounds |
| `lemmas.py` — rounding and spliced-rule lemmas on every round | 400 instances, 0 violations (largest gap 0.25 of the bound) |
| `gadget.py` — multi-token to single-token reduction | 300 / 300 agree |
| `multibig.py` — token counts up to 2^100 vs bulk firing | 150 / 150 exact (largest total ≈ 2^101) |

These are randomised checks of the implementation and the lemmas, not a substitute for the proof.

## License

MIT
