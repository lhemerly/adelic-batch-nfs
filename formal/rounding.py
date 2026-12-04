
"""Exact rational interval checks for Section 2, using the system libz3."""
from ctypes import CDLL, c_void_p, c_char_p
from fractions import Fraction as Q

z = CDLL("libz3.so.4")
for name, args, ret in [
    ("Z3_mk_config", [], c_void_p),
    ("Z3_mk_context", [c_void_p], c_void_p),
    ("Z3_eval_smtlib2_string", [c_void_p, c_char_p], c_char_p),
    ("Z3_get_full_version", [], c_char_p),
    ("Z3_del_context", [c_void_p], None),
    ("Z3_del_config", [c_void_p], None),
]:
    fn = getattr(z, name)
    fn.argtypes, fn.restype = args, ret

def smt(x):
    return f"(/ {x.numerator} {x.denominator})"

def possible(m, t):
    # g=b suffices by the checked strict dominance and attainment theorems.
    query = f"""
(set-logic QF_NRA)
(define-fun t () Real {smt(t)})
(define-fun m () Real {smt(m)})
(declare-const b Real)
(declare-const d Real)
(define-fun u () Real (+ 2 (* 3 b b d)))
(define-fun v () Real (* d (- (* 6 b) d)))
(assert (and (> b 0) (> d 0) (> v 0)))
; Yield is a*v >= u, so the least permissible a is u/v.
; Both objective constraints involving a increase with a.
(assert (<= (* 2 u) (* (+ m t) v)))
(assert (<= (* 5 b) (* 2 t)))
(assert (<= (* 3 b d (- (* 2 u) (* t v))) v))
(assert (<= (+ m (* 3 b)) (* 2 t)))
(check-sat-using qfnra-nlsat)
"""
    cfg = z.Z3_mk_config()
    ctx = z.Z3_mk_context(cfg)
    result = z.Z3_eval_smtlib2_string(ctx, query.encode()).decode().strip()
    z.Z3_del_context(ctx)
    z.Z3_del_config(cfg)
    return result

if __name__ == "__main__":
    print(z.Z3_get_full_version().decode(), flush=True)
    for m, v in [("0","1.97605"),(".10","1.90057"),(".25","1.79578"),
                 (".40","1.71037"),(".50","1.70400")]:
        delta = Q(1,200000)
        bounds = [possible(Q(m), Q(v)+sign*delta) for sign in [-1,1]]
        print(m, v, *bounds, flush=True)
