"""Tests for the CSV-to-SQLite loader."""

from __future__ import annotations

import csv
import io
import sqlite3
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import analysis
import load_data


HEADERS = [
    "project",
    "subject",
    "condition",
    "age",
    "sex",
    "treatment",
    "response",
    "sample",
    "sample_type",
    "time_from_treatment_start",
    *load_data.POPULATIONS,
]

ROWS = [
    [
        "prj1",
        "sbj001",
        "melanoma",
        "57",
        "F",
        "miraclib",
        "yes",
        "sample001",
        "PBMC",
        "0",
        "10",
        "20",
        "30",
        "40",
        "50",
    ],
    [
        "prj1",
        "sbj001",
        "melanoma",
        "57",
        "F",
        "miraclib",
        "yes",
        "sample002",
        "PBMC",
        "7",
        "11",
        "21",
        "31",
        "41",
        "51",
    ],
]


class LoadDataTests(unittest.TestCase):
    def setUp(self) -> None:
        self.temporary_directory = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary_directory.cleanup)
        temporary_root = Path(self.temporary_directory.name)
        self.csv_path = temporary_root / "cell-count.csv"
        self.db_path = temporary_root / "cell_counts.db"

        self.csv_patch = patch.object(load_data, "CSV_PATH", self.csv_path)
        self.db_patch = patch.object(load_data, "DB_PATH", self.db_path)
        self.csv_patch.start()
        self.db_patch.start()
        self.addCleanup(self.csv_patch.stop)
        self.addCleanup(self.db_patch.stop)

    def write_csv(
        self,
        rows: list[list[str]],
        headers: list[str] | None = None,
    ) -> None:
        with self.csv_path.open("w", newline="", encoding="utf-8") as csv_file:
            writer = csv.writer(csv_file)
            writer.writerow(headers or HEADERS)
            writer.writerows(rows)

    def run_loader(self) -> str:
        output = io.StringIO()
        with patch("sys.stdout", output):
            load_data.main()
        return output.getvalue()

    def scalar(self, query: str) -> object:
        with sqlite3.connect(self.db_path) as connection:
            return connection.execute(query).fetchone()[0]

    def test_loads_normalized_tables_and_wide_view(self) -> None:
        self.write_csv(ROWS)

        output = self.run_loader()

        self.assertIn("Loaded 2 samples", output)
        self.assertEqual(self.scalar("SELECT COUNT(*) FROM projects"), 1)
        self.assertEqual(self.scalar("SELECT COUNT(*) FROM subjects"), 1)
        self.assertEqual(self.scalar("SELECT COUNT(*) FROM samples"), 2)
        self.assertEqual(self.scalar("SELECT COUNT(*) FROM cell_populations"), 5)
        self.assertEqual(self.scalar("SELECT COUNT(*) FROM cell_counts"), 10)

        with sqlite3.connect(self.db_path) as connection:
            row = connection.execute(
                """
                SELECT indication, gender, time_from_treatment_start,
                       b_cell, cd8_t_cell, cd4_t_cell, nk_cell, monocyte
                FROM sample_cell_counts
                WHERE sample_id = 'sample001'
                """
            ).fetchone()
            foreign_key_errors = connection.execute(
                "PRAGMA foreign_key_check"
            ).fetchall()

        self.assertEqual(
            row,
            ("melanoma", "F", 0.0, 10, 20, 30, 40, 50),
        )
        self.assertEqual(foreign_key_errors, [])

    def test_rerun_rebuilds_database_without_duplicates(self) -> None:
        self.write_csv(ROWS)

        self.run_loader()
        self.run_loader()

        self.assertEqual(self.scalar("SELECT COUNT(*) FROM samples"), 2)
        self.assertEqual(self.scalar("SELECT COUNT(*) FROM cell_counts"), 10)

    def test_cell_frequency_view_has_correct_totals_and_percentages(self) -> None:
        self.write_csv(ROWS)
        self.run_loader()

        with sqlite3.connect(self.db_path) as connection:
            rows = connection.execute(
                """
                SELECT sample, total_count, population, count, percentage
                FROM cell_frequencies
                WHERE sample = 'sample001'
                ORDER BY population
                """
            ).fetchall()

        self.assertEqual(len(rows), 5)
        self.assertTrue(all(row[1] == 150 for row in rows))
        self.assertAlmostEqual(sum(row[4] for row in rows), 100.0)
        b_cell = next(row for row in rows if row[2] == "b_cell")
        self.assertEqual(b_cell[3], 10)
        self.assertAlmostEqual(b_cell[4], 100 * 10 / 150)

    def test_analysis_query_returns_requested_columns_and_population_order(
        self,
    ) -> None:
        self.write_csv(ROWS)
        self.run_loader()

        with sqlite3.connect(self.db_path) as connection:
            rows = list(analysis.get_cell_frequencies(connection))

        self.assertEqual(
            rows[0].keys(),
            ["sample", "total_count", "population", "count", "percentage"],
        )
        self.assertEqual(len(rows), 10)
        self.assertEqual(
            [row["population"] for row in rows[:5]],
            list(load_data.POPULATIONS),
        )

    def test_rejects_csv_with_missing_required_column(self) -> None:
        headers = [header for header in HEADERS if header != "monocyte"]
        rows = [row[:-1] for row in ROWS]
        self.write_csv(rows, headers)

        with self.assertRaisesRegex(
            ValueError, "CSV is missing required columns: monocyte"
        ):
            self.run_loader()

    def test_rejects_inconsistent_subject_metadata(self) -> None:
        inconsistent_rows = [row.copy() for row in ROWS]
        inconsistent_rows[1][3] = "58"
        self.write_csv(inconsistent_rows)

        with self.assertRaisesRegex(
            ValueError, "Inconsistent metadata for subject 'sbj001'"
        ):
            self.run_loader()

    def test_rejects_non_numeric_cell_count_with_line_number(self) -> None:
        invalid_rows = [row.copy() for row in ROWS]
        invalid_rows[0][10] = "not-a-number"
        self.write_csv(invalid_rows)

        with self.assertRaisesRegex(
            ValueError, "Invalid integer in column 'b_cell' on CSV line 2"
        ):
            self.run_loader()


if __name__ == "__main__":
    unittest.main()
