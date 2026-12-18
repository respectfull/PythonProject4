import Numerical_Methods as nm

f = lambda x: pow(x, 3) - 7 * pow(x, 2) + 20 * x - 24
g = lambda x: x - f(x) / 5
f_der = lambda x: 3 * pow(x, 2) - 14 * x + 20

a, b = 1.5, 5
x_0 = 4.2
u, v, w = 4, 5, 6

bisection = nm.bisection(a, b, f)
false_position = nm.false_position(f, a, b)
fixed_point = nm.fixed_point(g, x_0)
Newton_Raphson = nm.Newton_Raphson(f, f_der, x_0)
secant = nm.secant(f, a, b)
# muller = nm.muller(u, v, w, f)


print(f"Bisection: x = {bisection[0]}, iterations: {bisection[1]}")
print(f"False position: x = {false_position[0]}, iterations: {false_position[1]}")
print(f"Fixed point: x = {fixed_point[0]}, iterations: {fixed_point[1]}")
print(f"Newton-Raphson: x = {Newton_Raphson[0]}, iterations: {Newton_Raphson[1]}")
print(f"Secant: x = {secant[0]}, iterations: {secant[1]}")
# print(f"Muller: x = {muller[0]}, iterations: {muller[1]}")
