# When would wavelets help?

The [main method](PLAN.md) is **Fourier plus local polynomials**. Leave
the optional wavelet code and its tests available for an experiment.
It has no role in selecting the primary field, checking an answer or
qualifying a release.

Only reconsider wavelets if they beat polynomial refinement on **a
partial land or a local buckle**. Keep the same bond, load, drawing,
accuracy, memory limit and independent searches. Compare against the
fastest passing combination of polynomial degree, interval subdivision
and reach. Include selection, transfer, rejected trials, rebalancing,
section recovery, mode checks and lengthwise refinement. Use the
[paired timing rule](PLAN.md#time-and-memory). A win on a full-length
strip alone cannot bring the experiment back into the plan.

The [original cubic pair](space.py) adds a midpoint value and scaled slope.
See [Ranirina and de Villiers](https://doi.org/10.1016/j.cam.2018.08.007).
For degree `p ≥ 3`, a clamped parent has `p − 3` coordinates. Two children
with a common value and slope have `2(p − 3) + 2`. The difference is
`p − 1`. The experiment builds this complement in the inner product of
second derivatives. Keep the tests of span, energy and loads against
the complete child field. See the [recorded selection trials](EVIDENCE.md#what-did-the-angular-selector-actually-choose)
for the benefits and limits on these drawings.

The old benchmark directory and handbook URL retain their names so
archived commands, results and links still work.
