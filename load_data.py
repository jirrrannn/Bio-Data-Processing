#!/usr/bin/env python3
"""Create and populate the SQLite database from cell-count.csv."""

from __future__ import annotations

import csv
import sqlite3
from pathlib import Path


ROOT = Path(__file__).resolve().parent
CSV_PATH = ROOT / "cell-count.csv"
DB_PATH = ROOT / "cell_counts.db"

POPULATIONS = ("b_cell", "cd8_t_cell", "cd4_t_cell", "nk_cell", "monocyte")
REQUIRED_COLUMNS = {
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
    *POPULATIONS,
}

SCHEMA = """
PRAGMA foreign_keys = ON;

DROP VIEW IF EXISTS cell_frequencies;
DROP VIEW IF EXISTS sample_cell_counts;
DROP TABLE IF EXISTS cell_counts;
DROP TABLE IF EXISTS cell_populations;
DROP TABLE IF EXISTS samples;
DROP TABLE IF EXISTS subjects;
DROP TABLE IF EXISTS projects;

CREATE TABLE projects (
    project_id TEXT PRIMARY KEY
);

CREATE TABLE subjects (
    subject_pk INTEGER PRIMARY KEY,
    project_id TEXT NOT NULL REFERENCES projects(project_id),
    subject_id TEXT NOT NULL,
    indication TEXT NOT NULL,
    age INTEGER NOT NULL CHECK (age >= 0),
    gender TEXT NOT NULL,
    treatment TEXT NOT NULL,
    response TEXT NOT NULL,
    UNIQUE (project_id, subject_id)
);

CREATE TABLE samples (
    sample_id TEXT PRIMARY KEY,
    subject_pk INTEGER NOT NULL REFERENCES subjects(subject_pk),
    sample_type TEXT NOT NULL,
    time_from_treatment_start REAL NOT NULL
);

CREATE TABLE cell_populations (
    population_id INTEGER PRIMARY KEY,
    name TEXT NOT NULL UNIQUE
);

CREATE TABLE cell_counts (
    sample_id TEXT NOT NULL REFERENCES samples(sample_id) ON DELETE CASCADE,
    population_id INTEGER NOT NULL
        REFERENCES cell_populations(population_id),
    cell_count INTEGER NOT NULL CHECK (cell_count >= 0),
    PRIMARY KEY (sample_id, population_id)
);

CREATE INDEX idx_subjects_indication ON subjects(indication);
CREATE INDEX idx_subjects_treatment_response
    ON subjects(treatment, response);
CREATE INDEX idx_samples_subject_time
    ON samples(subject_pk, time_from_treatment_start);
CREATE INDEX idx_cell_counts_population
    ON cell_counts(population_id);

CREATE VIEW sample_cell_counts AS
SELECT
    s.sample_id,
    p.project_id,
    su.subject_id,
    su.indication,
    su.age,
    su.gender,
    su.treatment,
    su.response,
    s.sample_type,
    s.time_from_treatment_start,
    MAX(CASE WHEN cp.name = 'b_cell' THEN cc.cell_count END) AS b_cell,
    MAX(CASE WHEN cp.name = 'cd8_t_cell' THEN cc.cell_count END) AS cd8_t_cell,
    MAX(CASE WHEN cp.name = 'cd4_t_cell' THEN cc.cell_count END) AS cd4_t_cell,
    MAX(CASE WHEN cp.name = 'nk_cell' THEN cc.cell_count END) AS nk_cell,
    MAX(CASE WHEN cp.name = 'monocyte' THEN cc.cell_count END) AS monocyte
FROM samples AS s
JOIN subjects AS su ON su.subject_pk = s.subject_pk
JOIN projects AS p ON p.project_id = su.project_id
JOIN cell_counts AS cc ON cc.sample_id = s.sample_id
JOIN cell_populations AS cp ON cp.population_id = cc.population_id
GROUP BY s.sample_id;

CREATE VIEW cell_frequencies AS
SELECT
    cc.sample_id AS sample,
    SUM(cc.cell_count) OVER (PARTITION BY cc.sample_id) AS total_count,
    cp.name AS population,
    cc.cell_count AS count,
    100.0 * cc.cell_count
        / SUM(cc.cell_count) OVER (PARTITION BY cc.sample_id) AS percentage
FROM cell_counts AS cc
JOIN cell_populations AS cp ON cp.population_id = cc.population_id;
"""


def require_int(row: dict[str, str], column: str, line_number: int) -> int:
    """Parse a required integer and report the source row on failure."""
    try:
        return int(row[column])
    except (TypeError, ValueError) as exc:
        raise ValueError(
            f"Invalid integer in column {column!r} on CSV line {line_number}"
        ) from exc


def require_float(row: dict[str, str], column: str, line_number: int) -> float:
    """Parse a required number and report the source row on failure."""
    try:
        return float(row[column])
    except (TypeError, ValueError) as exc:
        raise ValueError(
            f"Invalid number in column {column!r} on CSV line {line_number}"
        ) from exc


def load_data(connection: sqlite3.Connection) -> int:
    """Load the CSV into the initialized database and return the sample count."""
    with CSV_PATH.open(newline="", encoding="utf-8-sig") as csv_file:
        reader = csv.DictReader(csv_file)
        missing = REQUIRED_COLUMNS.difference(reader.fieldnames or ())
        if missing:
            raise ValueError(
                "CSV is missing required columns: " + ", ".join(sorted(missing))
            )

        connection.executemany(
            "INSERT INTO cell_populations(name) VALUES (?)",
            ((name,) for name in POPULATIONS),
        )
        population_ids = dict(
            connection.execute("SELECT name, population_id FROM cell_populations")
        )

        subject_cache: dict[tuple[str, str], tuple[int, tuple[object, ...]]] = {}
        sample_count = 0

        for line_number, row in enumerate(reader, start=2):
            project_id = row["project"].strip()
            subject_id = row["subject"].strip()
            sample_id = row["sample"].strip()
            if not project_id or not subject_id or not sample_id:
                raise ValueError(
                    f"Blank project, subject, or sample identifier on CSV line "
                    f"{line_number}"
                )

            connection.execute(
                "INSERT OR IGNORE INTO projects(project_id) VALUES (?)",
                (project_id,),
            )

            subject_key = (project_id, subject_id)
            subject_metadata = (
                row["condition"].strip(),
                require_int(row, "age", line_number),
                row["sex"].strip(),
                row["treatment"].strip(),
                row["response"].strip(),
            )
            cached_subject = subject_cache.get(subject_key)
            if cached_subject is None:
                cursor = connection.execute(
                    """
                    INSERT INTO subjects(
                        project_id, subject_id, indication, age, gender,
                        treatment, response
                    ) VALUES (?, ?, ?, ?, ?, ?, ?)
                    """,
                    (*subject_key, *subject_metadata),
                )
                subject_pk = int(cursor.lastrowid)
                subject_cache[subject_key] = (subject_pk, subject_metadata)
            else:
                subject_pk, previous_metadata = cached_subject
                if subject_metadata != previous_metadata:
                    raise ValueError(
                        f"Inconsistent metadata for subject {subject_id!r} "
                        f"on CSV line {line_number}"
                    )

            connection.execute(
                """
                INSERT INTO samples(
                    sample_id, subject_pk, sample_type,
                    time_from_treatment_start
                ) VALUES (?, ?, ?, ?)
                """,
                (
                    sample_id,
                    subject_pk,
                    row["sample_type"].strip(),
                    require_float(row, "time_from_treatment_start", line_number),
                ),
            )
            connection.executemany(
                """
                INSERT INTO cell_counts(sample_id, population_id, cell_count)
                VALUES (?, ?, ?)
                """,
                (
                    (
                        sample_id,
                        population_ids[population],
                        require_int(row, population, line_number),
                    )
                    for population in POPULATIONS
                ),
            )
            sample_count += 1

    return sample_count


def main() -> None:
    if not CSV_PATH.is_file():
        raise FileNotFoundError(f"Input file not found: {CSV_PATH}")

    with sqlite3.connect(DB_PATH) as connection:
        connection.executescript(SCHEMA)
        sample_count = load_data(connection)

    print(f"Loaded {sample_count:,} samples into {DB_PATH.name}")


if __name__ == "__main__":
    main()
