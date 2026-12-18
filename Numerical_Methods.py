MAX_ITERATIONS = 200
tol = 1e-9

def bisection(a, b, f, i = 1):
    if f(a) * f(b) > 0: raise TypeError("f(a) and f(b) have the same sign")

    c = (b + a) / 2
    if abs(f(c)) < tol:
        return c, i

    if f(c) * f(a) < 0: return bisection(a, c, f, i + 1)
    else: return bisection(c, b, f, i + 1)

def fixed_point(g, x_0):
    x = x_0
    if g(x) == 0: return x, 0
    for i in range(1, MAX_ITERATIONS + 1):
        try:
            p = g(x)
        except OverflowError:
            raise RuntimeError(f"Diverged at iteration {i}, x = {x}")
        if g(p) == 0 or abs(p - x) < tol: return p, i
        x = p
    raise RuntimeError("Iteration limit reached")

def Newton_Raphson(f, f_der, x_0):
    if f(x_0) == 0: return x_0, 0
    x = x_0
    for i in range(1, MAX_ITERATIONS + 1):
        p = x - f(x) / f_der(x)
        if abs(f(p)) < tol: return p, i
        x = p
    raise RuntimeError("Iteration limit reached")

def secant(f, u_, v_):
    u, v = u_, v_
    if f(u) == 0 or f(v) == 0: return u + v, 1
    if u == v: raise RuntimeError("u and v value should not be the same value")

    for i in range(1, MAX_ITERATIONS + 1):
        p = v - f(v) * (v - u) / (f(v) - f(u))
        if f(p) == 0 or abs(p - v) < tol: return p, i
        u, v = v, p

    raise RuntimeError("Iteration limit reached")