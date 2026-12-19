import math
import matplotlib.pyplot as plt

def plot_problem(title, traces, filename):
    fig, ax = plt.subplots(figsize=(7, 4.5))
    for method, tr in traces.items():
        pts = [(i, s) for i, s in tr if math.isfinite(s) and s > 0]
        if not pts:
            continue
        xs, ys = zip(*pts)
        ax.semilogy(xs, ys, marker="o", markersize=3, label=method)

    ax.axhline(1e-9, linestyle=":", color="gray")
    ax.set_xlabel("Iteration")
    ax.set_ylabel("Step size |x_n - x_{n-1}|")
    ax.set_title(title)
    ax.legend()
    ax.grid(True, which="both", alpha=0.3)
    fig.tight_layout()
    fig.savefig(filename, dpi=200)
    plt.close(fig)