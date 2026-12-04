# AT Fan-Collapse verification

Manuscript commit `74e60a3fb4af6104c99b8be89bb2197506dab062`, Section 2. The Lean file proves the batch assertion for the displayed equations. The factory assertion has a verified pointwise comparison and an unsupported universal conclusion.

## Suggested manuscript wording

“Let δ, α > 0, 0 < γ ≤ β and τ = β − γ. For every μ ∈ [0, 1/2], the minimum of (2) subject to (1) is attained. Every feasible point with τ > 0 has strictly greater cost than some feasible point with τ = 0. Consequently the minimum equals the single-field minimum, and every minimizer has τ = 0.”

“At the RAM transition of Dvijotham et al., the linear-algebra term under the stated AT accounting equals (5/4)(14/3)^(1/3) ≈ 2.08887, exceeding the single-key benchmark of approximately 1.97605. This comparison excludes that parameter point from improving the benchmark. The optimal fan exponent as a function of an AT factory precomputation budget remains open.”

Use “numerical estimates of the batch optimum” for the SLSQP caption. The decimals are rounded. The fan exponent is unique at the optimum. Uniqueness of the entire parameter tuple is a different assertion.

## Lean proof

The source uses real variables (a,d,b,g) = (α,δ,β,γ). It substitutes τ = b−g, retains the weak yield inequality and retains all four objective terms. There is no input hypothesis b ≤ 2a, no imposed upper bound on d, and no assumption that yield is tight. The norm exponents, yield inequality and costs are model inputs. All optimization conclusions below are deductions about those inputs.

The single-field witness (a,d,b,g) = (1,7/5,4/5,4/5) has cost ≤ 2 throughout the closed μ interval. Thus only points with b ≤ 4/5 need further comparison. Write s = √a and C = 1/d+da. If C ≤ 3bg, then C ≥ 2s implies g ≥ 5s/6. Also 1/d+C = 2/d+da ≥ (14/5)s by completing the square. From yield, 2a ≥ g+(1/d)/(3b)+C/(3g) ≥ 2s. Thus s ≥ 1, whereas g ≤ 4/5 and g ≥ 5s/6 force s ≤ 24/25. This proves C > 3bg on the sublevel.

For g < b, the gain in yield slack on setting g=b is (b−g)(C/(3bg)−1)>0. Put S=3b(2a−b)−(1/d+C)>0. Replace (a,b,g) by (a−t,b−t,b−t), holding d fixed. Any 0<t<min(a,b,S/(6a)) works. The new slack in the cleared single-field inequality is S+(d−6a)t+3t²>0. All four components of the maximum strictly decrease. Above cost 2 the fixed benchmark gives strict improvement directly.

For existence, tightness is unnecessary. At zero fan the polynomial form of yield is 2+d²a ≤ 3bd(2a−b). The single-field sublevel lies in the compact box [0,2]×[0,8]×[0,1] in coordinates (a,d,b). The polynomial inequality excludes all three zero-coordinate faces. The feasible portion of this closed box is compact, the cost is continuous there, and it contains the benchmark. Its minimizer also minimizes on the entire original region by strict dominance and the sublevel bounds. This justifies attainment despite the open positivity boundaries.

The claimed uniform lower bound √(C/3) ≥ 0.8348 fails even at cost below 1.97605. The checked point is (μ,a,d,b,g)=(1/4,103/100,11/10,79/100,78/100). Its cost is 79/40=1.975 and C=22463/11000. This refutes a step of the sketch only. Moreover, even a strict decrease of one term in a maximum can preserve the maximum. The simultaneous perturbation above resolves precisely this tie issue.

## Source audit and relation to the single-field curve

[Manuscript, Section 2](https://github.com/lhemerly/adelic-batch-nfs/blob/74e60a3fb4af6104c99b8be89bb2197506dab062/paper/adelic_batch_nfs_paper.tex)

[Dvijotham et al., §§2–3 and 5](https://storage.googleapis.com/deepmind-media/papers/Fan_Factories_Multiple_Number_Fields_in_Factorization_Factories_and_Batch_NFS.pdf). Lemma 2.2(iv) gives the norm bounds. H1 supplies heuristic smoothness and independence, H2 is unit-cost RAM, and H3 supplies the square-root/dependency assumptions. Section 3 defines positive α,δ, 0<γ≤β and τ=β−γ. Proposition 3.1 gives exactly the rewritten yield condition; its admissibility also includes β≤2α. Their test exponent β+C/(3γ) agrees with the manuscript's full-stream test exponent at tight yield. With slack the two expressions differ. Their linear-algebra term is 2β. Their RAM objective and budget cannot be transferred as AT conclusions.

[Bernstein and Lange, §§2.2, 2.4–2.6, 2.11 and Table 2.12](https://cr-yp-to.viacache.net/factorization/batchnfs-20141109.pdf). At zero fan their (θ, μ, γ, β) correspond respectively to our (a,1/d,b,m), where m is our batch exponent. Their φ=2a−1/(3db). Their four costs give exactly (2) at zero fan. They account for the rational smoothness tests by ECM in the AT circuit; the label “rational-sieve AT cost” should be understood with that implementation distinction. Their table is from a finite parameter search and they expressly note the limiting value is slightly below 1.704. The additional +τ and the fan-wide AT accounting are model assumptions of the present manuscript. Neither reference proves their applicability to every possible fan circuit.

For comparison with the BL single-field circuit there are two qualifications. BL choose tight yield and impose m ≤ min(2φ−2b,4a−2φ) for their mesh. These are absent from the manuscript feasible set and are absent from the Lean theorem. The following analytic argument matches the single-field optima despite that difference. Starting at the established single-field optimum (cost ≤2), reduce a at fixed b,d to its least feasible value. This is legitimate since yield says a·d(6b−d) ≥ 2+3b²d with positive right side; both a-dependent costs increase with a. This gives tight yield. If d²a>2, replace d by 2/(ad). This preserves 2/d+da, hence tight single-field yield, and weakly decreases the cost since the new d is smaller. Thus we can choose an optimum with d²a ≤2. For every such point,
3a² ≥ 3b(2a−b) = 2/d+da ≥ 2√(2a),
so a³≥8/9 and a>3/4. Since b≤4/5, we have d<5/3 and bd<4/3. Thus 4a−2φ=2/(3bd)>1/2. Also 2φ−2b=2C/(3b)≥4√a/(3b)>1/2. Tight yield gives b<2a and d<6b. This proves both of BL's mesh conditions at a representative optimum and the reverse comparison follows by inclusion. This cross-paper identification is a manuscript-level argument; the Lean statements cover the manuscript model itself.

The five printed objective values at m=0,0.10,0.25,0.40,0.50 each pass the independent rational interval checks in rounding.py. For a reported value v, exact real-arithmetic feasibility with cost ≤ v−0.000005 returns UNSAT and with cost ≤ v+0.000005 returns SAT. This is a separate Z3 4.13.3 calculation, with no solver oracle imported into Lean. These intervals establish the quoted precision up to the upper endpoint convention for rounding. They give no certificate for the table's other parameter columns.

## Factory quantifiers

At the RAM transition, §3 identifies u=d²a=2, g=b and saturated testing, C=3b². Hence b²d=1. Tight yield gives 3bd(2a−b)=4. The Lean lemma ram_transition checks that these three input equalities give (2b)³=14/3 and (5/2)b>197605/100000. In particular the comparison also exceeds 2 (numerically 2.088874...), while the checked benchmark costs at most 2.

A universal AT factory claim requires a feasible set indexed by an AT precomputation budget and a per-target AT objective. Neither appears in the manuscript. A budget larger than the single-key benchmark is also a different inequality from a per-target cost smaller than the benchmark. BL §2.5 illustrates why the distinction matters: collecting results from a stored single-field table of size exponent φ gives a per-target AT lower bound max(1.5φ,2.5b) for the architecture they discuss. Dvijotham et al. use a RAM budget 2a and RAM per-target costs and explicitly leave the AT trade-off open. A bound at the RAM optimizer does not optimize over other points at that same budget, much less over every AT budget. There is no well-defined universal AT factory optimization in Section 2 to prove or disprove as written.

## Reproduction

Lean 4.19.0, x86_64-unknown-linux-gnu, commit 6caaee842e94. Mathlib v4.19.0, commit c44e0c8ee63ca166450922a373c7409c5d26b00b. With the matching Lean toolchain selected and ATFan.lean beside the mathlib directory:

```sh
git clone --depth 1 --branch v4.19.0 https://github.com/leanprover-community/mathlib4.git mathlib
cd mathlib
lake exe cache get Mathlib/Tactic.lean Mathlib/Topology/Instances/Real/Lemmas.lean
lake env lean ../ATFan.lean
```

The exact invocation on the audit machine, from the workspace root, was:

```sh
cd at-fan-audit/mathlib && PATH="$PWD/../lean-4.19.0-linux/bin:$PATH" lake env lean ../ATFan.lean > ../lean-check.log && cat ../lean-check.log
```

Exit code 0. Every printed declaration uses [propext, Classical.choice, Quot.sound]. The verbatim output is in lean-check.log. No sorry, admit, new axiom, or external solver is used by the Lean proofs. SHA-256 of ATFan.lean is 3467c292ef84a54670808a6588c3f965bd83bb89e75ddb1d3ec3a553616e8425. To reproduce the optional interval checks on Linux with libz3.so.4 available, run `python3 rounding.py`.
