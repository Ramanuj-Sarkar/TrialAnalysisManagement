# Clinical Trial Immune Cell Analysis

A Python pipeline and interactive dashboard for analysing immune cell population data from a clinical trial.

---

## Running the project

> **Tested with Python 3.11+.** All commands below assume you are in the repository root.

### 1. Install dependencies

```bash
make setup
# equivalent to: pip install -r requirements.txt
```

### 2. Run the full pipeline (Parts 1-4)

```bash
make pipeline
# equivalent to:
#   python load_data.py   → creates clinical_trial.db
#   python analysis.py    → writes outputs/ directory
```

Generated artefacts:

| File                              | Description                   |
|-----------------------------------|-------------------------------|
| `clinical_trial.db`               | SQLite database               |
| `outputs/frequency_table.csv`     | Part 2 summary table          |
| `outputs/stats_report.csv`        | Part 3 Mann-Whitney U results |
| `outputs/boxplot_responders.png`  | Part 3 boxplot                |
| `outputs/part4_subset_counts.csv` | Part 4 subset summary         |

### 3. Launch the dashboard

```bash
make dashboard
# equivalent to: python dashboard.py
```

Open **http://127.0.0.1:8050** in your browser.

---

## Database schema

```
projects
  project_id  TEXT  PK

subjects
  subject_id  TEXT  PK
  project_id  TEXT  FK → projects
  condition   TEXT
  age         INT
  sex         TEXT
  treatment   TEXT
  response    TEXT  (yes | no | NULL)

samples
  sample_id                  TEXT  PK
  subject_id                 TEXT  FK → subjects
  sample_type                TEXT  (PBMC | WB)
  time_from_treatment_start  REAL

cell_counts
  sample_id   TEXT  PK FK → samples
  b_cell      INT
  cd8_t_cell  INT
  cd4_t_cell  INT
  nk_cell     INT
  monocyte    INT
```

### Design rationale

The raw CSV is a wide, flat file with every piece of information in one row. Normalising it into four tables brings several advantages:

**Avoids redundancy.** Subject demographics (`age`, `sex`, `condition`, `treatment`, `response`) are stored once per subject instead of duplicated across every time-point sample. With 10 500 samples across 3 500 subjects, the raw file repeats each subject's demographics ~3 times on average. At thousands-of-subjects scale this redundancy compounds.

**Separates concerns.** `projects` holds project-level metadata (extensible with PI, institution, etc.). `subjects` holds patient facts. `samples` holds sample-level facts (type, time-point). `cell_counts` holds measurements. Each table can evolve independently.

**Scales cleanly.**
- *Hundreds of projects* → `projects` grows linearly; joins remain O(log n) with indexed FKs.
- *Thousands of subjects* → same join pattern, index on `subjects.project_id` for project-level aggregations.
- *New cell populations* → add columns to `cell_counts` (or pivot to a long `cell_counts (sample_id, population, count)` schema if populations are truly open-ended).
- *New analytics* → frequency computations, survival modelling, mixed-effects models — all start from the same four tables without denormalisation.
- *Concurrent writes* → SQLite handles this workload; swap for PostgreSQL without schema changes if write concurrency becomes a bottleneck.

---

## Code structure

```
TrialAnalysisManagement/
├── load_data.py     Part 1 – schema init + CSV → SQLite
├── analysis.py      Parts 2-4 – frequency table, stats, subset analysis
├── dashboard.py     Interactive Dash app
├── requirements.txt Python dependencies
├── Makefile         setup / pipeline / dashboard targets
├── cell-count.csv   Input data
├── clinical_trial.db  SQLite database (generated)
└── outputs/         Generated CSVs and plots
```

**`load_data.py`** — self-contained script. Creates the four-table schema, streams through the CSV once, and batch-inserts using `executemany`. No third-party dependencies beyond the standard library.

**`analysis.py`** — reads from the database via pandas `read_sql_query`, computes the long-format frequency table (one row per sample × population), runs Mann-Whitney U tests per population, and writes all artefacts. Keeping analysis separate from loading makes it easy to re-run analytics without re-ingesting data.

**`dashboard.py`** — a Plotly Dash single-page app with three sections mirroring Parts 2-4. Data is loaded from the database once at startup. The app is stateless (no server-side session), so it works in GitHub Codespaces with port forwarding.

---

## Statistical findings (Part 3)

Comparing melanoma patients on miraclib (PBMC samples, responders vs non-responders) using a two-sided Mann-Whitney U test:

| Population     | Median % (resp.) | Median % (non-resp.) | p-value   | Significant |
|----------------|------------------|----------------------|-----------|-------------|
| B Cell         | 9.43             | 9.79                 | 0.056     | No          |
| CD8 T Cell     | 24.73            | 24.60                | 0.639     | No          |
| **CD4 T Cell** | **30.22**        | **29.66**            | **0.013** | **Yes**     |
| NK Cell        | 14.51            | 14.80                | 0.121     | No          |
| Monocyte       | 19.61            | 19.94                | 0.163     | No          |

**CD4 T cell** relative frequency is significantly higher in responders (p = 0.013), suggesting it may be a predictive biomarker for miraclib response.

---

## Dashboard link

Run `make dashboard` and open **http://127.0.0.1:8050** (GitHub Codespaces will provide a forwarded URL automatically).
