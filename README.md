# Adelic-Rotated Batch NFS & Full-GPU Stream-Compacted Early-Abort ECM

**Author:** Luiz Hemerly (December 2026). See the paper for AI-assistance credits.

This repository provides the complete, reproducible **Lean 4 formal proof**, **Z3 exact real-arithmetic certification**, Python theory scripts, Full-GPU CUDA implementation, 1-click Google Colab notebook, and LaTeX manuscript for:

1. **Formally Verified AT Fan-Collapse Theorem (`formal/ATFan.lean`):** Machine-verified in **Lean 4.19.0 + Mathlib** (zero `sorry`, standard axioms `[propext, Classical.choice, Quot.sound]` only). Proves that for every batch exponent $\mu \in [0, 1/2]$, the AT Batch NFS minimum is attained, every feasible point with positive fan ($\tau > 0$) is strictly dominated by a zero-fan feasible point, and every minimizer has $\tau = 0$. All five table optima are independently certified to $\pm 5\times 10^{-6}$ via exact `QF_NRA` real arithmetic in **Z3 4.13.3** (`formal/rounding.py`). Also formally verifies the pointwise exclusion $\frac{5}{4}(14/3)^{1/3} \approx 2.08887 > 1.97605$ at the RAM fan transition of Dvijotham, Heninger, Thomé et al. (Nov 2026), while leaving the general AT factory precomputation trade-off open.
2. **Adelic-Rotated Batch NFS:** Independent per-key rotations $f_i(x) \mapsto f_i(x) + (v_i x + u_i)(x - m)$ that preserve the shared rational polynomial $g(x) = x - m$ identically while boosting verified $B_2$-smooth algebraic yield by **1.74×–1.81×** ($\Delta\alpha = -2.46$ nats).
3. **GPU relation-collection prototype:** The **34.5×** figure covers algebraic ECM and GPU verification on synthetic inputs. The **12.29×** figure is the change in per-instance time across batch sizes 1 to 512, including the shared rational sieve. Neither measures end-to-end factorization.

---

## Verified Live GPU Results (NVIDIA Tesla T4, synthetic degree-4 polynomial fixtures, $B_1=2^{16}$, $B_2=2^{18}$)

### Part 1: 2×2 Head-to-Head ($M = 64$ keys × $80{,}515$ shared rational survivors = $5.15\text{M}$ algebraic norms)

| Pipeline | GPU ECM | GPU VerK3 | ECM + GPU verification | Verified Rels | Rels / GPU-sec | Gain vs. Baseline |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| 1. Bernstein Batch (Raw + Std ECM) | 54,035 ms | 4,866 ms | 58.90 s | 2,207 | 37.5 | 1.00× |
| 2. Raw Base-$m$ + Early-Abort ECM | 1,254 ms | 833 ms | 2.09 s | 1,919 | 919.3 | 24.5× |
| 3. Adelic-Rot + Standard ECM | 57,961 ms | 5,880 ms | 63.84 s | 3,838 | 60.1 | 1.60× |
| **4. Ours: Adelic-Rot + EA-ECM** | **1,558 ms** | **1,128 ms** | **2.69 s** | **3,482** | **1,296.0** | **34.5×** |

*Ground-truth exhaustive audit on Key #0: Standard ECM = **100.0%** (48/48), Early-Abort ECM = **87.5%** (42/48); the batch-wide count ratio, not set recall, is **90.7%** (3,482/3,838).*

### Part 2: Apples-to-Apples Full-GPU Batch Scaling ($M = 1 \to 512$, GPU Rational Sieve = `273.38 ms`)

| Batch Size $M$ | Total Norms | RatGPU / Key | ECM / Key | VerK3 / Key | Full-GPU / Key | Speedup vs. $M=1$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 1 | 0.08M | 273.38 ms | 60.43 ms | 213.56 ms | 547.37 ms | 1.00× |
| 8 | 0.64M | 34.17 ms | 22.48 ms | 25.41 ms | 82.06 ms | 6.67× |
| 32 | 2.58M | 8.54 ms | 27.32 ms | 20.56 ms | 56.42 ms | 9.70× |
| 64 | 5.15M | 4.27 ms | 24.36 ms | 18.26 ms | 46.89 ms | 11.67× |
| 256 | 20.61M | 1.07 ms | 25.50 ms | 18.95 ms | 45.52 ms | 12.02× |
| **512** | **41.22M** | **0.53 ms** | **25.13 ms** | **18.89 ms** | **44.55 ms** | **12.29×** |

---

## Independent Validation & Reproduction

### 1. Verify Formal Lean 4 Proof & Z3 Exact Intervals
See `formal/Verification.md` for full toolchain details (Lean 4.19.0 + Mathlib `v4.19.0`, Z3 4.13.3):
```bash
git clone --depth 1 --branch v4.19.0 https://github.com/leanprover-community/mathlib4.git mathlib
cd mathlib
lake exe cache get Mathlib/Tactic.lean Mathlib/Topology/Instances/Real/Lemmas.lean
lake env lean ../formal/ATFan.lean
python3 ../formal/rounding.py
```

### 2. Verify Python Numerical Theory Scripts (CPU, < 15 seconds)
```bash
python3 theory/at_fan_collapse_proof.py
python3 theory/early_abort_ecm_schedules.py
```

### 3. Run Full-GPU CUDA Benchmark (Local NVIDIA GPU)
```bash
nvcc -O3 -arch=sm_75 src/adelic_batchnfs_v3_1.cu -o adelic_batchnfs_v3_1
./adelic_batchnfs_v3_1
```
*(Or upload `notebooks/Adelic_BatchNFS_FullGPU_v3_1_Colab.ipynb` to Google Colab with a free T4 GPU runtime and run all cells.)*

## Repository Structure
- `formal/ATFan.lean` — Lean 4.19.0 + Mathlib formal proof of the AT Fan-Collapse Theorem (`attained`, `strict_dominance`, `optimal_fan_zero`, `ram_transition`, `factory_point`).
- `formal/Verification.md`, `formal/lean-check.log`, `formal/rounding.py`, `formal/rounding.log` — Formal audit report, axiom logs, and Z3 `QF_NRA` interval checks.
- `src/adelic_batchnfs_v3_1.cu` — Full-GPU CUDA implementation.
- `notebooks/Adelic_BatchNFS_FullGPU_v3_1_Colab.ipynb` — 1-click Google Colab validation notebook.
- `theory/at_fan_collapse_proof.py` & `theory/early_abort_ecm_schedules.py` — Numerical optimization & Monte Carlo schedules.
- `paper/adelic_batch_nfs_paper.tex` & `.pdf` — Complete manuscript updated with the Lean 4 proof.

## License
MIT License — see `LICENSE`.
