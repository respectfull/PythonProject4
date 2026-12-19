import cmath

MAX_ITERATIONS = 200
tol = 1e-9

def bisection(a, b, f, i = 1):
    if f(a) * f(b) > 0: raise RuntimeError("f(a) and f(b) have the same sign")
    if i > 200: raise RuntimeError("Iteration limit reached")

    c = (b + a) / 2
    if abs(f(c)) < tol: return c, i

    if f(c) * f(a) < 0: return bisection(a, c, f, i + 1)
    else: return bisection(c, b, f, i + 1)

def false_position(f, a, b, i = 1):
    for p in (a, b):
        if f(p) < tol: return p, 0
    if f(a) * f(b) > 0: raise RuntimeError("f(a) and f(b) have the same sign")
    if i > 200: raise RuntimeError("Iteration limit reached")

    p = b - f(b) * f(b - a) / (f(b) - f(a))
    if abs(f(p)) < tol: return p, i

    if f(p) * f(a) < 0: return false_position(f, a, p, i + 1)
    else: return false_position(f, p, b, i + 1)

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

def muller(u, v, w, f):
    for x in (u, v, w):
        if f(x) == 0: return x, 0

    for i in range(1, MAX_ITERATIONS + 1):
        h_1, h_2 = v - u, w - v
        if 0 in (h_1, h_2, h_2 + h_1): raise RuntimeError("Repeated points")
        s_1, s_2 = (f(v) - f(u)) / h_1, (f(w) - f(v)) / h_2
        A = (s_2 - s_1) / (h_1 + h_2)
        B = s_2 + h_2 * A
        D = cmath.sqrt(B * B - 4 * A * f(w))
        E = max((B+D, B-D), key=abs)
        p = w - 2 * f(w) / E
        if f(p) == 0 or abs(p - w) < tol: return w, i
        u, v, w = v, w, p

    raise RuntimeError("Iteration limit reached")