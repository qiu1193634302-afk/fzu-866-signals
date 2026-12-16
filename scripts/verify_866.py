#!/usr/bin/env python3
"""
Fuzhou University 866 Signals & Systems Symbolic Verification Helper (SymPy)
Used by the fzu-866-signals skill to guarantee zero arithmetic errors in tutoring,
partial fraction expansion, Laplace/Z inverse transforms, pole/stability checks,
and sinusoidal steady-state frequency response calculations.
"""
import argparse
import sys
import sympy as sp


def cmd_apart(args):
    var = sp.Symbol(args.var)
    expr = sp.sympify(args.expr)
    if args.z_mode:
        res = sp.apart(expr / var, var)
        print(f"F({var})/{var} = {res}")
        print(f"F({var})     = {sp.simplify(res * var)}")
    else:
        res = sp.apart(expr, var)
        print(f"apart({args.expr}) = {res}")


def cmd_ilaplace(args):
    s = sp.Symbol('s')
    t = sp.Symbol('t', positive=True)
    expr = sp.sympify(args.expr)
    pf = sp.apart(expr, s)
    inv = sp.inverse_laplace_transform(expr, s, t)
    print(f"Partial fractions: {pf}")
    print(f"Causal f(t) (t>0): {sp.simplify(inv)}")


def cmd_poles(args):
    var = sp.Symbol(args.var)
    expr = sp.sympify(args.expr)
    num, den = sp.fraction(sp.cancel(expr))
    zeros = sp.roots(num, var)
    poles = sp.roots(den, var)
    print(f"Simplified H({var}) = {sp.factor(num)} / {sp.factor(den)}")
    print(f"Zeros (root: mult) : {zeros}")
    print(f"Poles (root: mult) : {poles}")
    if args.var == 's':
        stable = all(sp.re(p.evalf()) < 0 for p in poles)
        print(f"Causal continuous BIBO stable? {stable}")
    elif args.var == 'z':
        stable = all(abs(p.evalf()) < 1 for p in poles)
        print(f"Causal discrete BIBO stable? {stable}")


def cmd_freq(args):
    w_val = sp.sympify(args.omega)
    if args.domain == 's':
        s = sp.Symbol('s')
        H = sp.sympify(args.expr)
        val = sp.simplify(H.subs(s, sp.I * w_val))
    else:
        z = sp.Symbol('z')
        H = sp.sympify(args.expr)
        val = sp.simplify(H.subs(z, sp.exp(sp.I * w_val)))
    mag = sp.simplify(sp.Abs(val))
    ang = sp.simplify(sp.arg(val))
    print(f"H(w={w_val}) = {val}")
    print(f"Magnitude   = {mag}  (~ {float(mag.evalf()):.6f})")
    print(f"Phase (rad) = {ang}  (~ {float(ang.evalf()):.6f} rad, {float(ang.evalf())*180/3.141592653589793:.3f} deg)")


def main():
    parser = argparse.ArgumentParser(description="FZU 866 Signals & Systems SymPy Verifier")
    sub = parser.add_subparsers(dest="cmd", required=True)

    p_apart = sub.add_parser("apart", help="Partial fraction expansion in s or z")
    p_apart.add_argument("expr", help="Rational expression, e.g. '(s+1)/((s+4)*(s-1))'")
    p_apart.add_argument("--var", default="s", choices=["s", "z"])
    p_apart.add_argument("--z-mode", action="store_true", help="Expand F(z)/z for inverse Z-transform")
    p_apart.set_defaults(func=cmd_apart)

    p_ilap = sub.add_parser("ilaplace", help="Causal unilateral inverse Laplace transform")
    p_ilap.add_argument("expr", help="Expression in s")
    p_ilap.set_defaults(func=cmd_ilaplace)

    p_poles = sub.add_parser("poles", help="Find zeros, poles, and causal stability")
    p_poles.add_argument("expr", help="System function H(s) or H(z)")
    p_poles.add_argument("--var", default="s", choices=["s", "z"])
    p_poles.set_defaults(func=cmd_poles)

    p_freq = sub.add_parser("freq", help="Evaluate frequency response H(jw) or H(e^jw)")
    p_freq.add_argument("expr", help="System function H(s) or H(z)")
    p_freq.add_argument("omega", help="Frequency value, e.g. 'pi/2' or 'sqrt(3)'")
    p_freq.add_argument("--domain", default="s", choices=["s", "z"])
    p_freq.set_defaults(func=cmd_freq)

    args = parser.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
