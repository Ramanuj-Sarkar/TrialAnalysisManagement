"""
Parts 2-4: analysis pipeline.

Outputs (written to outputs/):
  - frequency_table.csv          Part 2 summary table
  - boxplot_responders.png       Part 3 visualisation
  - stats_report.csv             Part 3 statistical results
  - part4_subset_counts.csv      Part 4 summary counts
"""

import os
import sqlite3

import pandas as pd
from scipy import stats

DB_PATH     = os.path.join(os.path.dirname(__file__), "clinical_trial.db")
OUTPUT_DIR  = os.path.join(os.path.dirname(__file__), "outputs")
POPULATIONS = ["b_cell", "cd8_t_cell", "cd4_t_cell", "nk_cell", "monocyte"]

os.makedirs(OUTPUT_DIR, exist_ok=True)


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def get_connection() -> sqlite3.Connection:
    return sqlite3.connect(DB_PATH)


def load_frequency_table(conn: sqlite3.Connection) -> pd.DataFrame:
    """
    Return the Part-2 summary table: one row per (sample, population).
    Columns: sample, total_count, population, count, percentage
    """
    query = """
        SELECT
            s.sample_id   AS sample,
            sub.subject_id,
            sub.condition,
            sub.treatment,
            sub.response,
            sub.sex,
            sub.project_id AS project,
            s.sample_type,
            s.time_from_treatment_start,
            cc.b_cell,
            cc.cd8_t_cell,
            cc.cd4_t_cell,
            cc.nk_cell,
            cc.monocyte
        FROM samples s
        JOIN subjects sub ON s.subject_id = sub.subject_id
        JOIN cell_counts cc ON s.sample_id = cc.sample_id
    """
    df_wide = pd.read_sql_query(query, conn)

    df_wide["total_count"] = df_wide[POPULATIONS].sum(axis=1)

    rows = []
    for _, row in df_wide.iterrows():
        for pop in POPULATIONS:
            rows.append({
                "sample":                    row["sample"],
                "subject_id":                row["subject_id"],
                "condition":                 row["condition"],
                "treatment":                 row["treatment"],
                "response":                  row["response"],
                "sex":                       row["sex"],
                "project":                   row["project"],
                "sample_type":               row["sample_type"],
                "time_from_treatment_start": row["time_from_treatment_start"],
                "total_count":               int(row["total_count"]),
                "population":                pop,
                "count":                     int(row[pop]),
                "percentage":                round(row[pop] / row["total_count"] * 100, 4),
            })

    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# Part 2
# ---------------------------------------------------------------------------

def run_part2(df: pd.DataFrame) -> None:
    out = df[["sample", "total_count", "population", "count", "percentage"]]
    path = os.path.join(OUTPUT_DIR, "frequency_table.csv")
    out.to_csv(path, index=False)
    print(f"[Part 2] Frequency table saved → {path}  ({len(out)} rows)")


# ---------------------------------------------------------------------------
# Part 3
# ---------------------------------------------------------------------------

def run_part3(df: pd.DataFrame) -> None:
    # Filter: melanoma, miraclib, PBMC only
    mask = (
        (df["condition"]   == "melanoma") &
        (df["treatment"]   == "miraclib") &
        (df["sample_type"] == "PBMC")     &
        (df["response"].isin(["yes", "no"]))
    )
    subset = df[mask].copy()

    if subset.empty:
        print("[Part 3] No matching data found.")
        return

    # Statistical test (Mann-Whitney U – non-parametric, no normality assumption)
    stat_rows = []
    for pop in POPULATIONS:
        pop_data = subset[subset["population"] == pop]
        resp     = pop_data.loc[pop_data["response"] == "yes", "percentage"]
        non_resp = pop_data.loc[pop_data["response"] == "no",  "percentage"]
        u_stat, p_val = stats.mannwhitneyu(resp, non_resp, alternative="two-sided")
        stat_rows.append({
            "population":          pop,
            "n_responders":        len(resp),
            "n_non_responders":    len(non_resp),
            "median_responders":   round(resp.median(), 4),
            "median_non_responders": round(non_resp.median(), 4),
            "mann_whitney_u":      round(u_stat, 4),
            "p_value":             round(p_val, 6),
            "significant_p05":     p_val < 0.05,
        })

    stats_df = pd.DataFrame(stat_rows)
    stats_path = os.path.join(OUTPUT_DIR, "stats_report.csv")
    stats_df.to_csv(stats_path, index=False)
    print(f"[Part 3] Stats report saved → {stats_path}")

    sig = stats_df[stats_df["significant_p05"]]["population"].tolist()
    print(f"[Part 3] Significant populations (p < 0.05): {sig if sig else 'none'}")

    # Boxplot saved as PNG using plotly (no display needed during pipeline)
    import plotly.graph_objects as go
    from plotly.subplots import make_subplots

    fig = make_subplots(
        rows=1, cols=len(POPULATIONS),
        subplot_titles=[p.replace("_", " ").title() for p in POPULATIONS],
        shared_yaxes=True,
    )

    colors = {"yes": "#2196F3", "no": "#FF5722"}
    labels = {"yes": "Responders", "no": "Non-responders"}

    for col_idx, pop in enumerate(POPULATIONS, start=1):
        for resp_val in ["yes", "no"]:
            pop_data = subset[subset["population"] == pop]
            data = pop_data.loc[pop_data["response"] == resp_val, "percentage"]
            fig.add_trace(
                go.Box(
                    y=data,
                    name=labels[resp_val],
                    marker_color=colors[resp_val],
                    showlegend=(col_idx == 1),
                    boxmean=True,
                ),
                row=1, col=col_idx,
            )

    fig.update_layout(
        title="Cell Population Relative Frequencies: Responders vs Non-responders<br>"
              "<sup>Melanoma patients receiving miraclib (PBMC samples)</sup>",
        yaxis_title="Relative Frequency (%)",
        height=550,
        width=1200,
        legend_title="Response",
        boxmode="group",
    )

    plot_path = os.path.join(OUTPUT_DIR, "boxplot_responders.png")
    fig.write_image(plot_path)
    print(f"[Part 3] Boxplot saved → {plot_path}")


# ---------------------------------------------------------------------------
# Part 4
# ---------------------------------------------------------------------------

def run_part4(conn: sqlite3.Connection) -> None:
    # Melanoma PBMC baseline (time=0) miraclib samples
    query = """
        SELECT
            s.sample_id,
            sub.subject_id,
            sub.project_id  AS project,
            sub.response,
            sub.sex
        FROM samples s
        JOIN subjects sub ON s.subject_id = sub.subject_id
        WHERE sub.condition              = 'melanoma'
          AND s.sample_type              = 'PBMC'
          AND s.time_from_treatment_start = 0
          AND sub.treatment              = 'miraclib'
    """
    subset = pd.read_sql_query(query, conn)

    print(f"\n[Part 4] Baseline melanoma PBMC miraclib samples: {len(subset)}")

    # 1. Samples per project
    by_project = subset.groupby("project")["sample_id"].count().reset_index()
    by_project.columns = ["project", "sample_count"]
    print("\nSamples per project:")
    print(by_project.to_string(index=False))

    # Unique subjects for the remaining counts
    subjects = subset.drop_duplicates("subject_id")

    # 2. Subjects by response (de-duplicated at subject level)
    by_response = subjects.groupby("response")["subject_id"].count().reset_index()
    by_response.columns = ["response", "subject_count"]
    print("\nSubjects by response:")
    print(by_response.to_string(index=False))

    # 3. Subjects by sex
    by_sex = subjects.groupby("sex")["subject_id"].count().reset_index()
    by_sex.columns = ["sex", "subject_count"]
    print("\nSubjects by sex:")
    print(by_sex.to_string(index=False))

    # Save combined output
    out_path = os.path.join(OUTPUT_DIR, "part4_subset_counts.csv")
    with open(out_path, "w") as fh:
        fh.write("# Samples per project\n")
        by_project.to_csv(fh, index=False)
        fh.write("\n# Subjects by response\n")
        by_response.to_csv(fh, index=False)
        fh.write("\n# Subjects by sex\n")
        by_sex.to_csv(fh, index=False)

    print(f"\n[Part 4] Results saved → {out_path}")


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------

if __name__ == "__main__":
    conn = get_connection()
    try:
        print("Loading frequency table …")
        df = load_frequency_table(conn)

        run_part2(df)
        run_part3(df)
        run_part4(conn)
    finally:
        conn.close()

    print("\nAnalysis complete.")
