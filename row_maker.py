def make_row(problem, method, f, result):
    x, n, step, status = result
    if x is None:
        residual = "-"
    else:
        try:
            residual = abs(f(x))
        except OverflowError:
            residual = "overflow"

    return {
        "problem": problem,
        "method": method,
        "approximation": x,
        "iterations": n,
        "final_step": "-" if step is None else step,
        "residual": residual,
        "status": status,
    }