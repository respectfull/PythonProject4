def make_row(problem, method, f, result):
    x, n, step, status = result
    return {
        "problem": problem,
        "method": method,
        "approximation": x,
        "iterations": n,
        "final_step": "-" if step is None else step,
        "residual": "-" if x is None else abs(f(x)),
        "status": status,
    }