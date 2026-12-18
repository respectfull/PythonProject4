import csv

import task_1

if __name__ == "__main__":
    rows = task_1.run()
    fields = ["problem", "method", "approximation", "iterations", "final_step", "residual", "status"]

    with open("results.csv", "w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)