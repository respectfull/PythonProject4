from cmath import exp as complex_exp
from math import exp

from Numerical_Methods import bisection, false_position, fixed_point, Newton_Raphson, secant, muller

from row_maker import make_row

f = lambda x: exp(-x) - 5 * x
f_complex = lambda x: complex_exp(-x) - 5 * x
g = lambda x: exp(-x) / 5
f_der = lambda x: -exp(-x) - 5


u, v, w = 4, 5, 6
a, b = 0, 1
x_0 = .5

def run():
    rows = []
    rows.append(make_row("P2", "Bisection", f, bisection(a, b, f)))
    rows.append(make_row("P2", "False position", f, false_position(f, a, b)))
    rows.append(make_row("P2", "Fixed point", f, fixed_point(f, g, x_0)))
    rows.append(make_row("P2", "Newton-Raphson", f, Newton_Raphson(f, f_der, x_0)))
    rows.append(make_row("P2", "Secant", f, secant(f, a, b)))
    rows.append(make_row("P2", "Muller", f_complex, muller(u, v, w, f_complex)))

    return rows