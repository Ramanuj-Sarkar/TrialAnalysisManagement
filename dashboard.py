"""
Interactive Dash dashboard displaying results from Parts 2-4.

Run:
    python dashboard.py
Then open http://127.0.0.1:8050 in your browser.
"""

import os
import sqlite3

import pandas as pd
from scipy import stats
import plotly.graph_objects as go
import plotly.express as px
from plotly.subplots import make_subplots

import dash
from dash import dcc, html, dash_table, Input, Output
import dash_bootstrap_components as dbc

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------

BASE_DIR   = os.path.dirname(__file__)
DB_PATH    = os.path.join(BASE_DIR, "clinical_trial.db")
OUTPUT_DIR = os.path.join(BASE_DIR, "outputs")

POPULATIONS  = ["b_cell", "cd8_t_cell", "cd4_t_cell", "nk_cell", "monocyte"]
POP_LABELS   = {p: p.replace("_", " ").title() for p in POPULATIONS}

# ---------------------------------------------------------------------------
# Data loading (runs once at startup)
# ---------------------------------------------------------------------------

def _load_frequency_table() -> pd.DataFrame:
    conn = sqlite3.connect(DB_PATH)
    try:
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
                cc.b_cell, cc.cd8_t_cell, cc.cd4_t_cell, cc.nk_cell, cc.monocyte
            FROM samples s
            JOIN subjects sub ON s.subject_id = sub.subject_id
            JOIN cell_counts cc ON s.sample_id = cc.sample_id
        """
        df_wide = pd.read_sql_query(query, conn)
    finally:
        conn.close()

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


def _load_part4() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    conn = sqlite3.connect(DB_PATH)
    try:
        query = """
            SELECT
                s.sample_id,
                sub.subject_id,
                sub.project_id AS project,
                sub.response,
                sub.sex
            FROM samples s
            JOIN subjects sub ON s.subject_id = sub.subject_id
            WHERE sub.condition               = 'melanoma'
              AND s.sample_type               = 'PBMC'
              AND s.time_from_treatment_start  = 0
              AND sub.treatment               = 'miraclib'
        """
        subset = pd.read_sql_query(query, conn)
    finally:
        conn.close()

    by_project  = subset.groupby("project")["sample_id"].count().reset_index()
    by_project.columns = ["Project", "Sample Count"]

    subjects = subset.drop_duplicates("subject_id")
    by_response = subjects.groupby("response")["subject_id"].count().reset_index()
    by_response.columns = ["Response", "Subject Count"]

    by_sex = subjects.groupby("sex")["subject_id"].count().reset_index()
    by_sex.columns = ["Sex", "Subject Count"]

    return by_project, by_response, by_sex


DF            = _load_frequency_table()
P4_PROJECT, P4_RESPONSE, P4_SEX = _load_part4()

# ---------------------------------------------------------------------------
# Figures
# ---------------------------------------------------------------------------

def part3_boxplot() -> go.Figure:
    mask = (
        (DF["condition"]   == "melanoma") &
        (DF["treatment"]   == "miraclib") &
        (DF["sample_type"] == "PBMC")     &
        (DF["response"].isin(["yes", "no"]))
    )
    subset = DF[mask]

    fig = make_subplots(
        rows=1, cols=len(POPULATIONS),
        subplot_titles=[POP_LABELS[p] for p in POPULATIONS],
        shared_yaxes=True,
    )

    colors = {"yes": "#2196F3", "no": "#FF5722"}
    label_map = {"yes": "Responders", "no": "Non-responders"}

    for col_idx, pop in enumerate(POPULATIONS, start=1):
        for resp_val in ["yes", "no"]:
            pop_data = subset[subset["population"] == pop]
            data = pop_data.loc[pop_data["response"] == resp_val, "percentage"]
            fig.add_trace(
                go.Box(
                    y=data,
                    name=label_map[resp_val],
                    marker_color=colors[resp_val],
                    showlegend=(col_idx == 1),
                    boxmean=True,
                ),
                row=1, col=col_idx,
            )

    fig.update_layout(
        yaxis_title="Relative Frequency (%)",
        height=450,
        legend_title="Response",
        boxmode="group",
        margin=dict(t=60, b=40),
    )
    return fig


def part3_stats_table() -> pd.DataFrame:
    mask = (
        (DF["condition"]   == "melanoma") &
        (DF["treatment"]   == "miraclib") &
        (DF["sample_type"] == "PBMC")     &
        (DF["response"].isin(["yes", "no"]))
    )
    subset = DF[mask]

    rows = []
    for pop in POPULATIONS:
        pop_data = subset[subset["population"] == pop]
        resp     = pop_data.loc[pop_data["response"] == "yes", "percentage"]
        non_resp = pop_data.loc[pop_data["response"] == "no",  "percentage"]
        u_stat, p_val = stats.mannwhitneyu(resp, non_resp, alternative="two-sided")
        rows.append({
            "Population":            POP_LABELS[pop],
            "N (responders)":        len(resp),
            "N (non-responders)":    len(non_resp),
            "Median % (resp.)":      round(resp.median(), 2),
            "Median % (non-resp.)":  round(non_resp.median(), 2),
            "Mann-Whitney U":        round(u_stat, 1),
            "p-value":               round(p_val, 6),
            "Significant (p<0.05)":  "Yes" if p_val < 0.05 else "No",
        })
    return pd.DataFrame(rows)


STATS_DF = part3_stats_table()


def part2_bar(selected_samples: list[str] | None = None) -> go.Figure:
    df = DF[["sample", "total_count", "population", "count", "percentage"]].copy()
    if selected_samples:
        df = df[df["sample"].isin(selected_samples)]

    # Show top 20 samples for readability
    top_samples = (
        df.drop_duplicates("sample")
          .nlargest(20, "total_count")["sample"]
          .tolist()
    )
    df = df[df["sample"].isin(top_samples)]

    fig = px.bar(
        df,
        x="sample",
        y="percentage",
        color="population",
        barmode="stack",
        color_discrete_sequence=px.colors.qualitative.Set2,
        labels={"percentage": "Relative Frequency (%)", "population": "Population"},
        title="Cell Population Frequencies per Sample (top 20 by total count)",
    )
    fig.update_layout(height=450, xaxis_tickangle=-45, margin=dict(b=120))
    return fig


# ---------------------------------------------------------------------------
# Layout helpers
# ---------------------------------------------------------------------------

def _table(df: pd.DataFrame, table_id: str, page_size: int = 15) -> dash_table.DataTable:
    return dash_table.DataTable(
        id=table_id,
        columns=[{"name": c, "id": c} for c in df.columns],
        data=df.to_dict("records"),
        page_size=page_size,
        style_table={"overflowX": "auto"},
        style_header={"backgroundColor": "#1a1a2e", "color": "white", "fontWeight": "bold"},
        style_cell={"textAlign": "left", "padding": "6px 12px", "fontSize": "13px"},
        style_data_conditional=[
            {
                "if": {"filter_query": '{Significant (p<0.05)} = "Yes"'},
                "backgroundColor": "#e8f5e9",
                "fontWeight": "bold",
            }
        ],
    )


# ---------------------------------------------------------------------------
# App
# ---------------------------------------------------------------------------

app = dash.Dash(
    __name__,
    external_stylesheets=[dbc.themes.FLATLY],
    title="Clinical Trial Dashboard",
)
server = app.server  # expose for deployment

SIDEBAR_STYLE = {
    "position": "fixed",
    "top": 0,
    "left": 0,
    "bottom": 0,
    "width": "220px",
    "padding": "2rem 1rem",
    "backgroundColor": "#1a1a2e",
    "color": "white",
}

CONTENT_STYLE = {
    "marginLeft": "240px",
    "padding": "2rem",
}

sidebar = html.Div(
    [
        html.H4("Biology", className="text-white fw-bold"),
        html.Hr(style={"borderColor": "#555"}),
        html.P("Clinical Trial Analysis", style={"fontSize": "12px", "color": "#aaa"}),
        dbc.Nav(
            [
                dbc.NavLink("Overview",            href="#part2", external_link=True, className="text-white"),
                dbc.NavLink("Responder Analysis",  href="#part3", external_link=True, className="text-white"),
                dbc.NavLink("Baseline Subset",     href="#part4", external_link=True, className="text-white"),
            ],
            vertical=True,
            pills=True,
        ),
    ],
    style=SIDEBAR_STYLE,
)

content = html.Div(
    [
        # ---- Part 2 --------------------------------------------------------
        html.Div(id="part2", children=[
            html.H3("Part 2: Cell Population Frequencies"),
            html.P(
                "Relative frequency of each immune cell population per sample. "
                "Stacked bar shows top 20 samples by total cell count.",
                className="text-muted",
            ),
            dcc.Graph(id="part2-bar", figure=part2_bar()),
            html.H5("Frequency Table", className="mt-3"),
            _table(
                DF[["sample", "total_count", "population", "count", "percentage"]]
                  .round({"percentage": 2}),
                "part2-table",
                page_size=15,
            ),
        ]),

        html.Hr(),

        # ---- Part 3 --------------------------------------------------------
        html.Div(id="part3", children=[
            html.H3("Part 3: Responder vs Non-responder Analysis"),
            html.P(
                "Melanoma patients receiving miraclib · PBMC samples only · "
                "Mann-Whitney U test (two-sided)",
                className="text-muted",
            ),
            dcc.Graph(id="part3-box", figure=part3_boxplot()),
            html.H5("Statistical Summary", className="mt-3"),
            _table(STATS_DF, "stats-table", page_size=10),
            dbc.Alert(
                [
                    html.Strong("Significant populations (p < 0.05): "),
                    html.Span(
                        ", ".join(
                            STATS_DF.loc[
                                STATS_DF["Significant (p<0.05)"] == "Yes", "Population"
                            ].tolist()
                        ) or "None"
                    ),
                ],
                color="success",
                className="mt-3",
            ),
        ]),

        html.Hr(),

        # ---- Part 4 --------------------------------------------------------
        html.Div(id="part4", children=[
            html.H3("Part 4: Baseline Subset Analysis"),
            html.P(
                "Melanoma PBMC samples at baseline (time = 0) from patients treated with miraclib.",
                className="text-muted",
            ),
            dbc.Row([
                dbc.Col([
                    html.H5("Samples per Project"),
                    _table(P4_PROJECT, "p4-project-table", page_size=10),
                ], width=4),
                dbc.Col([
                    html.H5("Subjects by Response"),
                    _table(P4_RESPONSE, "p4-response-table", page_size=10),
                ], width=4),
                dbc.Col([
                    html.H5("Subjects by Sex"),
                    _table(P4_SEX, "p4-sex-table", page_size=10),
                ], width=4),
            ]),
            dbc.Row([
                dbc.Col(dcc.Graph(
                    figure=px.bar(
                        P4_PROJECT, x="Project", y="Sample Count",
                        title="Samples per Project",
                        color="Project",
                        color_discrete_sequence=px.colors.qualitative.Set2,
                    )
                ), width=4),
                dbc.Col(dcc.Graph(
                    figure=px.pie(
                        P4_RESPONSE, names="Response", values="Subject Count",
                        title="Subjects by Response",
                        color_discrete_sequence=["#2196F3", "#FF5722"],
                    )
                ), width=4),
                dbc.Col(dcc.Graph(
                    figure=px.pie(
                        P4_SEX, names="Sex", values="Subject Count",
                        title="Subjects by Sex",
                        color_discrete_sequence=px.colors.qualitative.Pastel,
                    )
                ), width=4),
            ], className="mt-3"),
        ]),
    ],
    style=CONTENT_STYLE,
)

app.layout = html.Div([sidebar, content])


if __name__ == "__main__":
    app.run(debug=False, host="0.0.0.0", port=8050)
