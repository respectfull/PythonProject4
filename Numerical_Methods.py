import cmath
import math

MAX_ITERATIONS = 200
tol = 1e-9
MAX_ITERATE_MAGNITUDE = 1e12

def _is_diverged(x):
    magnitude = abs(x)
    try:
        return not math.isfinite(magnitude) or magnitude > MAX_ITERATE_MAGNITUDE
    except OverflowError:
        return True

def bisection(a, b, f, trace = None):
    fa, fb = f(a), f(b)
    if fa == 0: return a, 0, None, "converged"
    if fb == 0: return b, 0, None, "converged"
    if fa * fb > 0: return a, 0, None, "no_bracket"

    prev = None
    for i in range(1, MAX_ITERATIONS + 1):
        c = (a + b) / 2
        step = None if prev is None else abs(c - prev)

        if trace is not None and step is not None:
            trace.append((i, step))

        if _is_diverged(c): return c, i, step, "diverged"
        fc = f(c)
        if fc == 0: return c, i, step, "converged"
        if step is not None and step < tol: return c, i, step, "converged"

        if fa * fc < 0: b = c
        else: a, fa = c, fc
        prev = c
    return c, MAX_ITERATIONS, step, "max_iter"

def false_position(f, a, b, trace = None):
    fa, fb = f(a), f(b)
    if fa == 0: return a, 0, None, "converged"
    if fb == 0: return b, 0, None, "converged"
    if fa * fb > 0: return a, 0, None, "no_bracket"
    previous = None
    step = None
    for i in range(1, MAX_ITERATIONS + 1):
        p = b - fb*(b-a)/(fb-fa)
        step = None if previous is None else abs(p - previous)
        if trace is not None and step is not None:
            trace.append((i, step))
        if _is_diverged(p): return p, i, step, "diverged"
        fp = f(p)
        if fp == 0 or (step is not None and step < tol):
            return p, i, step, "converged"
        if fa * fp > 0:
            a, fa = p, fp
        else:
            b, fb = p, fp
        previous = p
    return p, MAX_ITERATIONS, step, "max_iter"

def fixed_point(f, g, x0, trace = None):
    x = x0
    if _is_diverged(x): return x, 0, None, "diverged"
    if f(x) == 0: return x, 0, None, "converged"
    step = None
    for i in range(1, MAX_ITERATIONS + 1):
        try:
            p = g(x)
        except OverflowError:
            return x, i, step, "diverged"
        except ZeroDivisionError:
            return x, i, step, "failed"

        step = abs(p - x)

        if trace is not None and step is not None:
            trace.append((i, step))

        if _is_diverged(p):
            return p, i, step, "diverged"
        if f(p) == 0 or step < tol:
            return p, i, step, "converged"
        x = p
    return x, MAX_ITERATIONS, step, "max_iter"

def Newton_Raphson(f, f_der, x_0, trace = None):
    if _is_diverged(x_0): return x_0, 0, None, "diverged"
    if f(x_0) == 0: return x_0, 0, None, "converged"
    x = x_0
    step = None
    for i in range(1, MAX_ITERATIONS + 1):
        try:
            p = x - f(x) / f_der(x)
        except OverflowError:
            return x, i, step, "diverged"

        step = None if x is None else abs(p - x)

        if trace is not None and step is not None:
            trace.append((i, step))

        if _is_diverged(p): return p, i, step, "diverged"
        if step < tol: return p, i, step, "converged"
        x = p
    return x, MAX_ITERATIONS, step, "max_iter"

def secant(f, u_, v_, trace = None):
    u, v = u_, v_
    if _is_diverged(u): return u, 0, None, "diverged"
    if _is_diverged(v): return v, 0, None, "diverged"
    if f(u) == 0: return u, 0, None, "converged"
    if f(v) == 0: return v, 0, None, "converged"
    if u == v: return u, 0, None, "no_bracket"

    step = None
    for i in range(1, MAX_ITERATIONS + 1):
        try:
            p = v - f(v) * (v - u) / (f(v) - f(u))
        except ZeroDivisionError:
            return v, i, step, "failed"
        step = None if p is None else abs(p - v)

        if trace is not None and step is not None:
            trace.append((i, step))

        if _is_diverged(p): return p, i, step, "diverged"
        if f(p) == 0 or step < tol: return p, i, step, "converged"
        u, v = v, p

    return p, MAX_ITERATIONS, step, "max_iter"

def muller(u, v, w, f, trace = None):
    for x in (u, v, w):
        if _is_diverged(x): return x, 0, None, "diverged"
        if f(x) == 0: return x, 0, None, "converged"

    for i in range(1, MAX_ITERATIONS + 1):
        h_1, h_2 = v - u, w - v
        if 0 in (h_1, h_2, h_2 + h_1): return u, 0, None, "no_bracket"
        s_1, s_2 = (f(v) - f(u)) / h_1, (f(w) - f(v)) / h_2
        A = (s_2 - s_1) / (h_1 + h_2)
        B = s_2 + h_2 * A
        D = cmath.sqrt(B * B - 4 * A * f(w))
        E = max((B+D, B-D), key=abs)
        p = w - 2 * f(w) / E
        step = None if p is None else abs(p - w)

        if trace is not None and step is not None:
            trace.append((i, step))

        if _is_diverged(p): return p, i, step, "diverged"
        if f(p) == 0 or step < tol: return p, i, step, "converged"
        u, v, w = v, w, p

    return p, MAX_ITERATIONS, step, "max_iter"