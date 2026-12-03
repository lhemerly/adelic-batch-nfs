#!/usr/bin/env python3
"""
Billingsley-Dickman Monte Carlo Optimizer for 2-Stage Early-Abort ECM Schedules
===============================================================================
Fast, reproducible Monte Carlo evaluation of 2-stage Early-Abort ECM cascades
vs. Standard ECM across RSA-512, RSA-768, and RSA-1024 algebraic norms.

Authors: Luiz Hemerly & Google Neon (2026)
"""
import math
import numpy as np

# Precompute Dickman-rho on [0, 12] with step h = 0.01 (takes < 5 ms)
_H = 0.01
_N = 1200
_RHO = np.zeros(_N + 1)
for _i in range(_N + 1):
    _t = _i * _H
    if _t <= 1.0:
        _RHO[_i] = 1.0
    elif _t <= 2.0:
        _RHO[_i] = 1.0 - math.log(_t)
    else:
        _i0 = max(0, _i - 100)
        _RHO[_i] = np.trapezoid(_RHO[_i0:_i], dx=_H) / _t

def dickman_rho(u: float) -> float:
    if u <= 1.0:
        return 1.0
    if u >= 12.0:
        return float(_RHO[-1])
    idx = int(u / _H)
    frac = (u / _H) - idx
    return float(_RHO[idx] * (1.0 - frac) + _RHO[min(idx + 1, _N)] * frac)

def ecm_prime_hit_prob(p_bits: float, B1: int) -> float:
    """Single Suyama torsion-12 ECM curve Stage-1 detection probability."""
    eff_bits = max(1.0, p_bits - 2.0)
    u = eff_bits / math.log2(B1)
    return min(1.0, max(1e-12, dickman_rho(u)))

def curve_muls(B1: int) -> float:
    """Projective Montgomery ladder modular multiplications for lcm(1..B1)."""
    return (B1 / math.log(2.0)) * 11.0

def sample_billingsley(norm_bits: float, n_samples: int, rng):
    """Exact Billingsley (GEM(1)) stick-breaking prime-factor bit-lengths."""
    samples = []
    for _ in range(n_samples):
        rem = norm_bits
        facs = []
        while rem > 2.0:
            f = rem * rng.random()
            if f < 2.0:
                break
            facs.append(f)
            rem -= f
        samples.append(facs)
    return samples

def sample_smooth(norm_bits: float, smooth_bits: float, n_samples: int, rng):
    """Conditioned smooth norm factorizations (all prime factors <= smooth_bits)."""
    samples = []
    for _ in range(n_samples):
        rem = norm_bits
        facs = []
        while rem > 4.0:
            hi = min(rem, smooth_bits)
            f = 2.0 + (hi - 2.0) * (rng.random() ** 1.15)
            if rem - f < 2.0:
                if rem <= smooth_bits:
                    facs.append(rem)
                    rem = 0.0
                else:
                    facs.append(hi * 0.7)
                    rem -= hi * 0.7
            else:
                facs.append(f)
                rem -= f
        samples.append(facs)
    return samples

def eval_schedule(rand_norms, smooth_norms, B1_std, k_std, B1_1, k1, cut1, B1_2, k2, cut2, rng):
    m_std = k_std * curve_muls(B1_std)
    m1 = k1 * curve_muls(B1_1)
    m2 = k2 * curve_muls(B1_2)

    def run_set(norms):
        s1_cnt = 0
        s2_cnt = 0
        for facs in norms:
            rem1 = 0.0
            for f in facs:
                p1 = 1.0 - (1.0 - ecm_prime_hit_prob(f, B1_1)) ** k1
                if rng.random() >= p1:
                    rem1 += f
            if rem1 <= cut1:
                s1_cnt += 1
                rem2 = 0.0
                for f in facs:
                    p12 = 1.0 - ((1.0 - ecm_prime_hit_prob(f, B1_1)) ** k1) * ((1.0 - ecm_prime_hit_prob(f, B1_2)) ** k2)
                    if rng.random() >= p12:
                        rem2 += f
                if rem2 <= cut2:
                    s2_cnt += 1
        return s1_cnt / len(norms), s2_cnt / len(norms)

    r_s1, r_s2 = run_set(rand_norms)
    _, s_s2 = run_set(smooth_norms)
    avg_muls = m1 + r_s1 * m2 + r_s2 * m_std
    net_speedup = (m_std / avg_muls) * s_s2
    return m_std, avg_muls, r_s2 * 100.0, s_s2 * 100.0, net_speedup

if __name__ == "__main__":
    rng = np.random.default_rng(20261203)
    N_MC = 20000
    configs = [
        ("RSA-512",  140.0, 20.0,  71, 17, 32, 1,  96.0, 256, 4,  61.0),
        ("RSA-768",  180.0, 24.0, 125, 28, 32, 1, 136.0, 512, 2, 101.0),
        ("RSA-1024", 220.0, 28.0, 213, 46, 32, 1, 176.0, 256, 2, 141.0),
    ]
    print(f"=== 2-STAGE EARLY-ABORT ECM SCHEDULES (Billingsley-Dickman MC, N={N_MC:,}) ===")
    print(f"{'Target':<9} | {'Std Muls':>9} | {'EA Muls':>8} | {'Rand Surv':>9} | {'Recall':>7} | {'Net Speedup':>11}")
    print("-" * 68)
    for name, nb, sb, bs, ks, b1, k1, c1, b2, k2, c2 in configs:
        r_norms = sample_billingsley(nb, N_MC, rng)
        s_norms = sample_smooth(nb, sb, N_MC, rng)
        m_std, m_ea, r_surv, rec, sp = eval_schedule(r_norms, s_norms, bs, ks, b1, k1, c1, b2, k2, c2, rng)
        print(f"{name:<9} | {m_std:9.0f} | {m_ea:8.0f} | {r_surv:8.2f}% | {rec:6.1f}% | {sp:10.2f}x")
