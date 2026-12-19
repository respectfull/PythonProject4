import csv
from pathlib import Path

from tasks import task_1, task_2, task_3, task_4
from plots.plot import plot_problem

if __name__ == "__main__":
    output_dir = Path("results")
    output_dir.mkdir(parents=True, exist_ok=True)

    rows = []
    for name, mod in [("P1", task_1), ("P2", task_2), ("P3", task_3), ("P4", task_4)]:
        r, traces = mod.run()
        rows += r
        plot_problem(
            f"{name}: step size vs iteration",
            traces,
            output_dir / f"{name}_steps.png",
        )

    fields = ["problem", "method", "approximation", "iterations", "final_step", "residual", "status"]

    with (output_dir / "results.csv").open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)