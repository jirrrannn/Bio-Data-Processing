#!/usr/bin/env python3
"""Display the relative frequency of every cell population in every sample."""

from __future__ import annotations

import sqlite3
from collections.abc import Iterator
from pathlib import Path


ROOT = Path(__file__).resolve().parent
DB_PATH = ROOT / "cell_counts.db"

FREQUENCY_QUERY = """
SELECT sample, total_count, population, count, percentage
FROM cell_frequencies
ORDER BY sample, CASE population
    WHEN 'b_cell' THEN 1
    WHEN 'cd8_t_cell' THEN 2
    WHEN 'cd4_t_cell' THEN 3
    WHEN 'nk_cell' THEN 4
    WHEN 'monocyte' THEN 5
    ELSE 6
END
"""


def get_cell_frequencies(
    connection: sqlite3.Connection,
) -> Iterator[sqlite3.Row]:
    """Return one relative-frequency row per sample and cell population."""
    connection.row_factory = sqlite3.Row
    return iter(connection.execute(FREQUENCY_QUERY))


def display_cell_frequencies(connection: sqlite3.Connection) -> None:
    """Print the cell-frequency summary as an aligned table."""
    header = (
        f"{'sample':<14} {'total_count':>11}  {'population':<12} "
        f"{'count':>10} {'percentage':>11}"
    )
    print(header)
    print("-" * len(header))
    for row in get_cell_frequencies(connection):
        print(
            f"{row['sample']:<14} {row['total_count']:>11}  "
            f"{row['population']:<12} {row['count']:>10} "
            f"{row['percentage']:>10.2f}%"
        )


def main() -> None:
    if not DB_PATH.is_file():
        raise FileNotFoundError(
            f"Database not found: {DB_PATH}. Run 'python load_data.py' first."
        )

    with sqlite3.connect(DB_PATH) as connection:
        display_cell_frequencies(connection)


if __name__ == "__main__":
    main()
