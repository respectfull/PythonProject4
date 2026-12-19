from cmath import atan as complex_atan
from math import atan

from Numerical_Methods import bisection, false_position, fixed_point, Newton_Raphson, secant, muller

from row_maker import make_row

f = lambda x: atan(x - 2)
f_complex = lambda x: complex_atan(x - 2)
g = lambda x: x - atan(x - 2)
f_der = lambda x: 1 / (1 + pow((x - 2), 2))


u, v, w = 4, 5, 6
a, b = -2, 8
x_0 = 0

def run():
    rows, traces = [], {}

    t = []
    rows.append(make_row("P4", "Bisection", f, bisection(a, b, f, t)))
    traces["Bisection"] = t

    t = []
    rows.append(make_row("P4", "False position", f, false_position(f, a, b, t)))
    traces["False position"] = t

    t = []
    rows.append(make_row("P4", "Fixed point", f, fixed_point(f, g, x_0, t)))
    traces["Fixed point"] = t

    t = []
    rows.append(make_row("P4", "Newton-Raphson", f, Newton_Raphson(f, f_der, x_0, t)))
    traces["Newton-Raphson"] = t

    t = []
    rows.append(make_row("P4", "Secant", f, secant(f, a, b, t)))
    traces["Secant"] = t

    t = []
    rows.append(make_row("P4", "Muller", f_complex, muller(u, v, w, f_complex, t)))
    traces["Muller"] = t

    return rows, traces