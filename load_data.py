"""
Part 1: Initialize SQLite database and load cell-count.csv.

Schema design:
  projects  – one row per project (deduplicates project metadata)
  subjects  – one row per subject (demographics + treatment + response)
  samples   – one row per sample (links subject + sample-level metadata)
  cell_counts – one row per sample with raw counts for the five populations

Normalizing into four tables means:
  - Subject-level facts (age, sex, condition, treatment, response) are stored
    once and not repeated across every sample.
  - Project-level metadata can be extended (e.g. PI, institution) without
    touching the cell-count table.
  - Aggregations at any granularity (project / subject / sample / time-point)
    are straightforward JOINs rather than GROUP-BY gymnastics on a flat table.
  - At scale (hundreds of projects, thousands of subjects, millions of samples)
    this keeps storage efficient and avoids update anomalies.
"""

import csv
import sqlite3
import os

CSV_PATH = os.path.join(os.path.dirname(__file__), "cell-count.csv")
DB_PATH  = os.path.join(os.path.dirname(__file__), "clinical_trial.db")

SCHEMA = """
CREATE TABLE IF NOT EXISTS projects (
    project_id   TEXT PRIMARY KEY
);

CREATE TABLE IF NOT EXISTS subjects (
    subject_id   TEXT PRIMARY KEY,
    project_id   TEXT NOT NULL REFERENCES projects(project_id),
    condition    TEXT,
    age          INTEGER,
    sex          TEXT,
    treatment    TEXT,
    response     TEXT
);

CREATE TABLE IF NOT EXISTS samples (
    sample_id                  TEXT PRIMARY KEY,
    subject_id                 TEXT NOT NULL REFERENCES subjects(subject_id),
    sample_type                TEXT,
    time_from_treatment_start  REAL
);

CREATE TABLE IF NOT EXISTS cell_counts (
    sample_id   TEXT PRIMARY KEY REFERENCES samples(sample_id),
    b_cell      INTEGER,
    cd8_t_cell  INTEGER,
    cd4_t_cell  INTEGER,
    nk_cell     INTEGER,
    monocyte    INTEGER
);
"""


def init_db(cnn: sqlite3.Connection) -> None:
    cnn.executescript(SCHEMA)
    cnn.commit()


def load_csv(conn: sqlite3.Connection, csv_path: str) -> None:
    projects: set[str] = set()
    subjects: dict[str, dict] = {}
    samples: list[dict] = []
    counts: list[dict] = []

    with open(csv_path, newline="") as fh:
        for row in csv.DictReader(fh):
            pid = row["project"]
            sid = row["subject"]
            sam = row["sample"]

            projects.add(pid)

            if sid not in subjects:
                subjects[sid] = {
                    "subject_id": sid,
                    "project_id": pid,
                    "condition":  row["condition"],
                    "age":        int(row["age"]) if row["age"] else None,
                    "sex":        row["sex"],
                    "treatment":  row["treatment"],
                    "response":   row["response"] if row["response"] else None,
                }

            samples.append({
                "sample_id":                 sam,
                "subject_id":                sid,
                "sample_type":               row["sample_type"],
                "time_from_treatment_start": float(row["time_from_treatment_start"])
                                             if row["time_from_treatment_start"] else None,
            })

            counts.append({
                "sample_id":  sam,
                "b_cell":     int(row["b_cell"])     if row["b_cell"]     else None,
                "cd8_t_cell": int(row["cd8_t_cell"]) if row["cd8_t_cell"] else None,
                "cd4_t_cell": int(row["cd4_t_cell"]) if row["cd4_t_cell"] else None,
                "nk_cell":    int(row["nk_cell"])    if row["nk_cell"]    else None,
                "monocyte":   int(row["monocyte"])   if row["monocyte"]   else None,
            })

    cur = conn.cursor()

    cur.executemany("INSERT OR IGNORE INTO projects VALUES (?)",
                    [(p,) for p in sorted(projects)])

    cur.executemany(
        "INSERT OR IGNORE INTO subjects "
        "(subject_id, project_id, condition, age, sex, treatment, response) "
        "VALUES (:subject_id, :project_id, :condition, :age, :sex, :treatment, :response)",
        subjects.values(),
    )

    cur.executemany(
        "INSERT OR IGNORE INTO samples "
        "(sample_id, subject_id, sample_type, time_from_treatment_start) "
        "VALUES (:sample_id, :subject_id, :sample_type, :time_from_treatment_start)",
        samples,
    )

    cur.executemany(
        "INSERT OR IGNORE INTO cell_counts "
        "(sample_id, b_cell, cd8_t_cell, cd4_t_cell, nk_cell, monocyte) "
        "VALUES (:sample_id, :b_cell, :cd8_t_cell, :cd4_t_cell, :nk_cell, :monocyte)",
        counts,
    )

    conn.commit()
    print(f"Loaded {len(projects)} projects, {len(subjects)} subjects, "
          f"{len(samples)} samples into {DB_PATH}")


if __name__ == "__main__":
    if os.path.exists(DB_PATH):
        os.remove(DB_PATH)
    conn = sqlite3.connect(DB_PATH)
    try:
        init_db(conn)
        load_csv(conn, CSV_PATH)
    finally:
        conn.close()
    print("Database ready:", DB_PATH)
