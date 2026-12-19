from Numerical_Methods import bisection, false_position, fixed_point, Newton_Raphson, secant, muller

from row_maker import make_row

f = lambda x: pow((x - 5), 3)
g = lambda x: x - f(x)
f_der = lambda x: 3 * pow((x - 5), 2)


u, v, w = 4, 5, 6
a, b = 4, 6.5
x_0 = 6.5

def run():
    rows, traces = [], {}

    t = []
    rows.append(make_row("P3    ", "Bisection", f, bisection(a, b, f, t)))
    traces["Bisection"] = t

    t = []
    rows.append(make_row("P3", "False position", f, false_position(f, a, b, t)))
    traces["False position"] = t

    t = []
    rows.append(make_row("P3", "Fixed point", f, fixed_point(f, g, x_0, t)))
    traces["Fixed point"] = t

    t = []
    rows.append(make_row("P3", "Newton-Raphson", f, Newton_Raphson(f, f_der, x_0, t)))
    traces["Newton-Raphson"] = t

    t = []
    rows.append(make_row("P3", "Secant", f, secant(f, a, b, t)))
    traces["Secant"] = t

    t = []
    rows.append(make_row("P3", "Muller", f, muller(u, v, w, f, t)))
    traces["Muller"] = t

    return rows, traces