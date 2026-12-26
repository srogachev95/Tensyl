# Where the weld needs more resolution

**Tensyl design review, 25 December 2026**

Codex and Claude Code, Opus 5.6 (`claude-opus-5-6`), high effort, four rounds.

[Revised execution plan](PLAN.md) · [Original six-land study](../../docs/validation/wavelet-lands.md)

**Keep Fourier. Change what we put beside it.** On a cylinder with six
lands, the buckle can live almost entirely in the weld stock. Yet adding
more resolution inside that stock eventually buys nothing. To get the
load right we also had to describe how the buckle bends the panel just
outside the weld.

We agreed to prototype a common field with Fourier harmonics, the correct
motion at a bond, compact polynomials on both sides and wavelet details
where the motion needs finer resolution. The installed solver stays as
it is. The split polynomial calculation remains the strongest comparison
on these cylinders.

## What changed in the discussion

Claude reviewed the original research, comparison of shell codes,
benchmark proposals, six-land study and execution plan. Codex ran the
numerical experiments and sent the results back for challenge. Claude
did not run an independent solver. The last mesh extension followed the
closing review.

| Issue | Challenge | Resolution |
| --- | --- | --- |
| What to add at a weld | Codex proposed bisecting cubics. Claude argued that known smooth intervals favor higher degree. | Raise degree on the land and adjacent panel first. Test subdivision at genuinely localized features. |
| Whether the bond explains the error | Claude proposed correcting the shared slopes first. Codex tested what changed with independent in-plane stretch. | Move the linear bond ahead of basis design. It matters for forces. It did little for the hardest load with just the edge pair. |
| How much panel to cover | Claude proposed fitting polynomials over each whole panel. Codex raised the overlap with Fourier and tried shorter intervals. | All nine naive full-panel combinations failed the rank test. Keep global waves on the panel and protect physical traces before removing dependence. A properly constructed full-panel complement remains untested. |
| How to look for a missed buckle | Codex proposed scoring unused functions. Claude pointed out that a completely different mode can escape a residual test. | Test an enlarged space first. Use scores to choose the next refinement after a failure. |
| When a stability check is sufficient | Claude proposed checking positive definiteness just below the candidate. Codex pointed out that the recomputed preload can also move the load upward. | Add an upper check using a trial mode. Claude clarified that the reference elastic stiffness stays undeformed. Rebuild only the initial-stress contribution from the new linear preload. |
| When to release | Claude challenged the fixed-mesh speed goal and the need to ship wavelets on uniform-length lands. | Check the meridian from the first release. Give fixed-mesh timing separately. Name the first capability Fourier with compact polynomials if that is what it uses. |

## The experiment that changed the plan

Use outward Design 2, six 8 × 0.180 in lands at the opposite offset.
Keep the 24 meridian elements, linear preload of −1,000 kip, zero
pressure, end restraints and four independent families of the
[original comparison](../../docs/validation/wavelet-lands.md#what-the-search-sees).
Loads below are positive compression magnitudes. Split 10/28 gives
3,859.909 kip. The percentages are absolute differences from that value.

| Angular trial | Load (kip) | Difference |
| --- | ---: | ---: |
| Order 36, sharp bond alone | 4,616.497 | 19.601% |
| Same bond and cubic edge pair | 3,995.766 | 3.520% |
| Same bond and cubic pairs at the edge and land midpoint | 3,934.802 | 1.940% |
| Same bond and degree 6 inside the land alone | 3,876.077 | 0.419% |
| Same bond and degree 12 inside the land alone | 3,876.035 | 0.418% |
| Same bond, degree 6 on the land and 7 on each adjoining interval | 3,860.157 | **0.00645%** |
| Split 8/20 | 3,859.946 | 0.00098% |

The sharp linear bond shares displacement and normal rotation. It lets
the in-plane slopes differ. The compact Jacobi functions vanish with
their slopes at the interval ends. The most useful trial extended one
eighth of the clear panel from each edge. One sixteenth gave 0.12049%
and one quarter gave 0.02364%. More width at fixed degree can hurt.
In the archive `reach` measures a fraction of the **half** panel, so
`0.25` means one eighth of the panel.

We chose this length after seeing the wide land. It is a test setting.
A narrow land on an otherwise clear circle needs a separate check of
length, degree and local wavelength. Choose that rule before opening
the blind set.

## Did the same choice work on the other drawings?

We held the degrees and reach fixed across the 46 original and 24 later
drawings. All 70 are development cases. The table uses one solve per
drawing per method. The median is across drawings in the replay, on a
busy host. It excludes drawing preparation, the comparison itself and
the extra work of an adaptive check.

| Trial | Free coordinates | Worst load difference | Within 0.1% | First radial shape match | Median solve |
| --- | ---: | ---: | ---: | ---: | ---: |
| Order 24, compact 6 and 7 | 20,891 | 0.21738% | 64/70 | 67/70 | 222 ms |
| Order 36, compact 6 and 7 | 24,299 | 0.00654% | 70/70 | 68/70 | 305 ms |
| Split 8/20 | 23,305 | 0.00139% | 70/70 | 70/70 | 273 ms |

The replay reproduced the exploratory sweep's loads and radial
comparisons. Split 8/20 was faster in both runs. The comparison still
needs controlled, interleaved timing with equal checks, including lower
split degrees wherever they pass. Both angular approximations use the
same shell energy and now share some polynomial functions.

**Two modes remain open.** The first shape comparison requires squared
radial overlap of at least 0.99. For outward Design 1 and inward Design 2
with the wide stock, order 36 picked family 0 and split picked family 3.
In a separate three-mode solve, the smallest squared cosine for the first
two radial vectors compared within each family was above 0.99990 on both
drawings. This is consistent with a swap. Count the complete cluster on
both sides of a clear spectral gap before calling it one. Report tied
families when their load intervals overlap.

## Does refining the meridian change the answer?

It changes the absolute load by about 65 kip on outward Design 2.
The angular difference grows slightly before settling.

| Meridian elements | Order 36, compact 6 and 7 (kip) | Split 10/28 (kip) | Difference |
| ---: | ---: | ---: | ---: |
| 24 | 3,860.157 | 3,859.909 | 0.00645% |
| 48 | 3,811.217 | 3,810.847 | 0.00972% |
| 96 | 3,796.359 | 3,795.967 | 0.01032% |
| 192 | 3,795.299 | 3,794.906 | 0.01036% |
| 256 | 3,795.250 | 3,794.857 | 0.01036% |

At 256 elements, split 12/36 gave 3,794.85582 kip, within 0.00069 kip of
split 10/28 using unrounded values. This checks the first load on one
drawing. The mode counts, edge forces, independently derived shell
comparison and the separate outward Design 1 discrepancy with STAGS
remain open.

## What would change the decision?

The compact trial has **no active wavelet children**. A parent interval
plus all its wavelet details spans the same motion as its two refined
children. The potential saving comes from selecting only the details
that matter, preserving the rest of the solve and reusing the work.

1. Compare selective details with raising degree and refining every
   interval on a runout, a short pad and a buckle confined along the shell.
   Count the time spent choosing, rejecting and checking refinements.
2. Test the Fourier contribution against the cheapest passing split
   approximation on the repeated cylinder, a single narrow land and six
   lands with one changed. The last two need full-circle comparisons.
3. Freeze the pass rules and run the blind cases. Keep the current default
   until there is a measured benefit with matching evidence. If the
   candidate loses all three comparisons, bring that result back to the
   engineer. No automatic switch to a different formulation.

## Replay the tests

Run each suite from the repository root. Each prints JSON Lines. The
[archived rows](results/peer/) follow the suite names.

```bash
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1 OMP_NUM_THREADS=1
for suite in edges land reach sweep clusters refine
do
    uv run --locked --extra solver python -m benchmarks.wavelet.peer "$suite"
done
uv run --locked --extra solver pytest -q tests/test_wavelet_lands.py
```

`edges` separates bond and cubic detail on the later 24. `land` raises
degree inside the stock. `reach` changes the exterior interval and keeps
the nine rank failures. `sweep` uses a common sampling grid that breaks
at the chosen outer ends. `clusters` compares three vectors per family.
`refine` changes meridian resolution and repeats the higher-degree check.

A phase test also caught a defect in the benchmark's slope evaluator
when queried a sector away from the drawing. The corrected evaluator
maps the angle back into its sector and applies the phase to both slope
traces. All integration in these studies was in the original sector.
