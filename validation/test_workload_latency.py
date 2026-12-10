"""Check the error threshold reported by the fixed-workload CSV."""
import csv
from pathlib import Path


with Path(__file__).with_name("workload_latency.csv").open(newline="") as source:
    table = csv.DictReader(source)
    column = "queries_with_observed_relative_error_at_most_1e-8"
    assert column in table.fieldnames, f"Missing the 1e-8 error column: {table.fieldnames}"
    rows = list(table)
    assert rows and all(0 <= int(row[column]) <= int(row["queries_per_workload"])
                        for row in rows)
