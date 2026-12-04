# Lean verification of AT Fan Collapse

[ATFan.lean](ATFan.lean) checks the batch theorem for the feasible region and objective in Section 2 of the [original manuscript](../../paper/adelic_batch_nfs_paper.tex). For every batch exponent μ in [0, 1/2], the minimum is attained. Every feasible positive-fan point is strictly dominated by a feasible zero-fan point. Thus every minimizer has fan exponent zero. This does not assert uniqueness of the entire parameter tuple.

The formal proof replaces the original proof sketch: `sketch_counterexample` shows that the sketch's uniform lower bound fails, not that the batch theorem fails. The inequalities defining the model are assumptions; the proof does not validate their applicability to all hardware models or verify the GPU benchmarks.

**Factory scope:** `ram_transition` verifies the linear-algebra cost comparison at one specified RAM transition point. It does not establish a universal conclusion over area–time factory budgets. That claim in the original manuscript remains open; a budget-indexed feasible set and an area–time objective per target must be specified before it can be proved or refuted. See [Fan Factories, §§3 and 5](https://storage.googleapis.com/deepmind-media/papers/Fan_Factories_Multiple_Number_Fields_in_Factorization_Factories_and_Batch_NFS.pdf).

## Reproduce

From this directory with Lean 4.19.0 and its matching Lake selected:

```sh
git clone --depth 1 --branch v4.19.0 https://github.com/leanprover-community/mathlib4.git mathlib
cd mathlib
lake exe cache get Mathlib/Tactic.lean Mathlib/Topology/Instances/Real/Lemmas.lean
lake env lean ../ATFan.lean
```

Checked with Lean 4.19.0 (`6caaee842e94`) and mathlib v4.19.0 (`c44e0c8ee63ca166450922a373c7409c5d26b00b`). All nine declarations printed by the source report only `propext`, `Classical.choice`, and `Quot.sound`. There are no admitted lemmas or solver assumptions.
