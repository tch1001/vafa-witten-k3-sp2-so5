# Vafa–Witten theory on K3 for Sp(2) and SO(5)₊

This research project asks whether independently counted Vafa–Witten invariants on a K3 surface satisfy the proposed S-duality transformation $\tau \mapsto -1/(2\tau)$ for $Sp(2)=USp(4)$ and $SO(5)_+$.

**Research in progress.** The geometric arguments are drafts for review. The physical partition functions and S-duality for this pair remain open in this project. The calculations explore how the choice of singular configurations and their weights affects the proposed test.

**[New results on singular configurations and the spatial twist](research/interacting/README.md)**

A conditional local model using shifted point objects and nilpotent Higgs fields matches four coefficients of the spatial nonzero-flux ratio. The earlier torsion-free sheaf rule misses at the second coefficient. The new model has an unresolved zero-flux rank-one calibration and does not determine the physical gravitational normalization.

**[Six-dimensional outer twist and the 12 versus 24 question](research/outer-twist/README.md)**

The signed free model gives a constant relative odd-minus-even difference. The symmetric four-dimensional normalization then gives the first ratio 12. The interacting normalization remains open. A ratio of flux series eliminates every common scalar and still disagrees with the geometric rule at charge five. The new note includes direct calculations in both torus orientations and separate tests of the modular assumptions.

[Read the main research note](work/k3-main.md) · [Download the offline report and checks](outputs/k3-counting-test.zip?raw=true)

For the typeset version, extract the ZIP and open `k3-model-test.html` in a browser. The four linked reports work offline.

## Current finding

A candidate rule for symplectic sheaves recovers the rank-one checks $1/4, 0, 30$ for charges zero through two. Applied to the four-dimensional representation, the same rule gives the following candidate coefficients before the global center factor and the vacuum shift.

| Charge | 0 | 1 | 2 | 3 |
| --- | ---: | ---: | ---: | ---: |
| Strict symplectic sheaf model for Sp(2) | 5/32 | 0 | 15/2 | 2400 |

Under [Wu’s symmetric normalization](https://arxiv.org/pdf/0802.2047#page=8), the analytic assumptions in the [first test](outputs/sp2-so5-first-test.html), the proposed nonzero flux counts and a shared zero-flux series, the charge-three prediction is **119/4**. Its disagreement with **2400** tests those assumptions together. A separate calculation in the five-dimensional representation also raises doubts about identifying the two zero-flux series at the boundary. Neither calculation settles the physical duality.

## Reading guide

| Note | Question |
| --- | --- |
| [Main test](work/k3-main.md) | What do the low-charge counts imply for the proposed transformation? |
| [Rank-one comparison](work/strict-rank1-investigation.md) | How does the flag prescription compare with the [Tanaka–Thomas count](https://arxiv.org/pdf/1702.08488#page=22)? |
| [Magnetic flux and vector sheaves](work/duality-investigation.md) | Which nonzero fluxes can contribute and how does the liftable sector behave? |
| [Self-dual complexes](work/bu-charge-investigation.md) | What happens at charge one in the alternative framework of [Bu, section 6.5](https://arxiv.org/html/2503.20667v1#S6.SS5)? |
| [Earlier SU(2) audit](outputs/su2-reproduction-and-sp2-audit.html) | How is the coefficient 30 recovered from Joyce–Song pairs? |

The other files in `outputs/` include earlier calculations and superseded proposals retained for traceability. See the [outer-twist note](research/outer-twist/README.md) for the more recent duality tests.

## Reproduce the checks

From the repository root run the following commands with Python 3.9 or later. The checks use the standard library. Leave Python assertions enabled.

```sh
python3 -I research/interacting/check_all.py
python3 outputs/su2-joyce-song-audit.py
python3 outputs/sp2-so5-first-test.py
python3 outputs/k3-model-test.py
python3 outputs/k3-charge-one-check.py
python3 outputs/k3-field-check.py
```

Compare the main script's output with [the recorded results](outputs/k3-model-test.json). The rank-series script checks the flag sum through Sp(6). The finite-field script checks the matrix combinatorics over fields of two and three elements.

The [Lean file](outputs/K3FirstTest.lean) uses only the standard library. With Lean 4.33.1 installed through Elan, run

```sh
lean +leanprover/lean4:v4.33.1 outputs/K3FirstTest.lean
```

The Lean proofs cover the arithmetic implications of the model and the flag identity. The geometric inputs and the modular transformation law are outside the scope of those proofs.

## Rebuild the reports

The four current reports are generated from Markdown in `work/`. The report renderer needs Python Markdown and latex2mathml. The offline bundle also uses the earlier audit and first-test HTML files already in `outputs/`.

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements-reports.txt
.venv/bin/python work/render-model.py
.venv/bin/python work/bundle-model.py
```
