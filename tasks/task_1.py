from Numerical_Methods import bisection, false_position, fixed_point, Newton_Raphson, secant, muller
from row_maker import make_row

f = lambda x: pow(x, 3) - 7 * pow(x, 2) + 20 * x - 24
g = lambda x: x - f(x) / 5
f_der = lambda x: 3 * pow(x, 2) - 14 * x + 20

a, b = 1.5, 5
x_0 = 4.2
u, v, w = 4, 5, 6

def run():
    rows, traces = [], {}

    t = []
    rows.append(make_row("P1", "Bisection", f, bisection(a, b, f, t)))
    traces["Bisection"] = t

    t = []
    rows.append(make_row("P1", "False position", f, false_position(f, a, b, t)))
    traces["False position"] = t

    t = []
    rows.append(make_row("P1", "Fixed point", f, fixed_point(f, g, x_0, t)))
    traces["Fixed point"] = t

    t = []
    rows.append(make_row("P1", "Newton-Raphson", f, Newton_Raphson(f, f_der, x_0, t)))
    traces["Newton-Raphson"] = t

    t = []
    rows.append(make_row("P1", "Secant", f, secant(f, a, b, t)))
    traces["Secant"] = t

    t = []
    rows.append(make_row("P1", "Muller_1", f, muller(a, (a + b) / 2, b, f, t)))
    traces["Muller 1"] = t

    t = []
    rows.append(make_row("P1", "Muller_2", f, muller(u, v, w, f, t)))
    traces["Muller 2"] = t

    return rows, traces



# bisection = nm.bisection(a, b, f)
# false_position = nm.false_position(f, a, b)
# fixed_point = nm.fixed_point(g, x_0)
# Newton_Raphson = nm.Newton_Raphson(f, f_der, x_0)
# secant = nm.secant(f, a, b)
# muller1 = nm.muller(a, (a + b) / 2, b, f)
# muller2 = nm.muller(u, v, w, f)
#
# print(f"Bisection: x = {bisection[0]}, iterations: {bisection[1]}")
# print(f"False position: x = {false_position[0]}, iterations: {false_position[1]}")
# print(f"Fixed point: x = {fixed_point[0]}, iterations: {fixed_point[1]}")
# print(f"Newton-Raphson: x = {Newton_Raphson[0]}, iterations: {Newton_Raphson[1]}")
# print(f"Secant: x = {secant[0]}, iterations: {secant[1]}")
# print(f"1st run of Muller: x = {muller1[0]}, iterations: {muller1[1]}")
# print(f"2st run of Muller: x = {muller2[0]}, iterations: {muller2[1]}")
