import Numerical_Methods as nm

f = lambda x: pow(x, 3) - 7 * pow(x, 2) + 20 * x - 24
g = lambda x: x - f(x) / 5
f_der = lambda x: 3 * pow(x, 2) - 14 * x + 20

a, b = 1.5, 5
x_0 = 4.2

print(f"Bisection: x = {nm.bisection(a, b, f)[0]}, iterations: {nm.bisection(a, b, f)[1]}")
print(f"Newton-Raphson: x = {nm}")