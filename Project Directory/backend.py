"""Read the twelve LE4 exports and prepare display summaries and Plotly figures."""
from __future__ import annotations

import html
import math
import textwrap
import warnings
from pathlib import Path

import pandas as pd
import plotly.graph_objects as go
import streamlit as st

DATA = Path(__file__).resolve().parent.parent / "Dashboard Data"
METHODS = {"collapsed": "Collapse repeated samples", "separate": "Keep repeated samples separate"}
GROUPS = ("OCD", "CTRL")
LABELS = {0: "0 (CTRL)", 1: "1 (OCD)"}
UP, DOWN, NS = "Upregulated", "Downregulated", "Not significant"
VOTING = "Voting Classifier"
MODELS = ("Logistic Regression", "Decision Tree", "KNN", "Random Forest",
          "Gradient Boosting", VOTING)
PAIRS = tuple(f"P{i:02d}" for i in range(1, 13))
METRICS = {
    "accuracy": "Accuracy", "precision": "Precision", "recall": "Recall",
    "specificity": "Specificity", "f1": "F1-score", "balanced_accuracy": "Balanced accuracy",
    "roc_auc": "ROC-AUC", "mcc": "MCC", "kappa": "Cohen’s kappa",
}
SIGNED = {"mcc", "kappa"}
PERCENT = set(METRICS) - SIGNED - {"roc_auc"}
COLUMNS = {
    "groups": "group n_participants n_profiles",
    "gene_results": ("gene_id mean_cpm_ocd mean_cpm_ctrl mean_log2_cpm log2fc "
                     "p_value fdr significance significant_rank"),
    "rules": "fdr_threshold abs_log2fc_threshold contrast",
    "heatmap": "set_type set_name group mean_log2_cpm mapped_genes coverage",
    "variance": "pc explained_variance_ratio cumulative_variance_ratio retained",
    "scores": "class split pc1 pc2",
    "pair_metrics": "pair_id is_original model " + " ".join(METRICS),
    "predictions": "pair_id is_original model actual predicted ocd_probability",
}
CATEGORIES = {
    "group": GROUPS, "significance": (UP, DOWN, NS), "set_type": ("Module", "Pathway"),
    "split": ("Train", "Test"), "model": MODELS, "pair_id": PAIRS,
}
TEXT = {"gene_id", "set_name", "contrast", *CATEGORIES}
INTEGERS = {"pc", "n_participants", "n_profiles", "mapped_genes", "significant_rank",
            "actual", "predicted", "class"}
FRACTIONS = {"fdr", "p_value", "fdr_threshold", "coverage", "ocd_probability",
             "explained_variance_ratio", "cumulative_variance_ratio", *METRICS}
OPTIONAL = {"pc2", "significant_rank", *METRICS}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def _convert(frame, name):
    """Allow only known export fields. Never send extra CSV columns to a download."""
    cols = COLUMNS[name].split()
    missing = [c for c in cols if c not in frame]
    require(not missing, "Missing columns " + ", ".join(missing) + ".")
    require(not frame.empty or name == "heatmap", "No data rows found.")
    df = frame[cols].copy()
    for col in cols:
        s = df[col]
        if col not in OPTIONAL:
            require(s.notna().all(), f"Missing values in {col}.")
        if col in TEXT:
            s = s.astype(str).str.strip()
            require(s.ne("").all(), f"Blank text in {col}.")
            if col in CATEGORIES:
                require(s.isin(CATEGORIES[col]).all(), f"Unexpected category in {col}.")
        elif col in ("is_original", "retained"):
            flags = {"true": True, "false": False, "1": True, "0": False}
            s = s.astype(str).str.strip().str.lower().map(flags)
            require(s.notna().all(), f"Use True or False in {col}.")
        else:
            require(not pd.api.types.is_bool_dtype(s), f"Expected numbers in {col}.")
            try:
                s = pd.to_numeric(s, errors="raise")
            except (TypeError, ValueError, OverflowError) as exc:
                raise ValueError(f"Invalid numbers in {col}.") from exc
            valid = s.dropna()
            require(valid.map(math.isfinite).all(), f"Nonfinite values in {col}.")
            if col in FRACTIONS:
                lower = -1 if col in SIGNED else 0
                upper = 1 + 1e-10 if col == "cumulative_variance_ratio" else 1
                require(valid.between(lower, upper).all(), f"{col} must fall between {lower} and 1.")
            if col in INTEGERS:
                require(valid.mod(1).eq(0).all(), f"Expected integers in {col}.")
                s = s.astype("Int64" if col == "significant_rank" else "int64")
                if col in ("actual", "predicted", "class"):
                    require(s.isin([0, 1]).all(), f"Use 0 or 1 in {col}.")
                else:
                    require(valid.gt(0).all(), f"Expected positive counts or ranks in {col}.")
        df[col] = s
    return df


def original_pair(df):
    return df.loc[df.is_original, "pair_id"].iloc[0]


def _check_pairs(df, predictions):
    require(set(df.pair_id) == set(PAIRS), "Expected pairs P01 through P12.")
    require(set(df.model) == set(MODELS), "Expected the six Prompt 2 classifiers.")
    sizes = df.groupby(["pair_id", "model"]).size()
    require(len(sizes) == 72 and sizes.eq(2 if predictions else 1).all(),
            "Each model needs two predictions per pair." if predictions
            else "Each model needs one metrics row per pair.")
    require(df.groupby("pair_id").is_original.nunique().eq(1).all()
            and df.loc[df.is_original, "pair_id"].nunique() == 1,
            "Flag exactly one original pair across all models.")
    if predictions:
        require(df.groupby(["pair_id", "model"]).actual.nunique().eq(2).all(),
                "Each model and pair needs one actual OCD and one actual CTRL row.")


def _validate(df, name, folder):
    if name == "groups":
        require(len(df) == 2 and set(df.group) == set(GROUPS), "Expected one row per diagnosis.")
        counts = df.set_index("group").loc[list(GROUPS)]
        profiles = [3, 4] if folder == "collapsed" else [4, 6]
        require(counts.n_participants.tolist() == [3, 4] and counts.n_profiles.tolist() == profiles,
                f"Check the participant and profile counts for {folder}.")
    elif name == "gene_results":
        require(df.gene_id.is_unique, "Gene IDs must be unique.")
        require(df[["mean_cpm_ocd", "mean_cpm_ctrl"]].ge(0).all().all(), "CPM must be nonnegative.")
        sig = df.significance.ne(NS)
        require(sig.equals(df.significant_rank.notna()) and
                sorted(df.significant_rank.dropna()) == list(range(1, int(sig.sum()) + 1)),
                "Only significant genes need unique ranks starting at 1.")
        require(df.loc[df.significance == UP, "log2fc"].gt(0).all()
                and df.loc[df.significance == DOWN, "log2fc"].lt(0).all(),
                "Direction labels disagree with log2FC.")
    elif name == "rules":
        require(len(df) == 1 and df.iloc[0].contrast.replace(" ", "") == "OCD-CTRL",
                "Expected one OCD - CTRL contrast.")
        require(df.iloc[0].abs_log2fc_threshold > 0 and df.iloc[0].fdr_threshold > 0,
                "Both thresholds must be positive.")
    elif name == "heatmap" and not df.empty:
        keys = ["set_type", "set_name"]
        require(not df.duplicated(keys + ["group"]).any()
                and df.groupby(keys).group.nunique().eq(2).all(),
                "Each mapped set needs one row per diagnosis.")
        require(df.groupby(keys)[["mapped_genes", "coverage"]].nunique().eq(1).all().all(),
                "Both diagnoses need the same mapped genes and coverage.")
    elif name == "variance":
        df = df.sort_values("pc").reset_index(drop=True)
        require(len(df) <= 4 and df.pc.tolist() == list(range(1, len(df) + 1)),
                "Expected consecutive PCs starting at 1, up to PC4.")
        cumulative = df.cumulative_variance_ratio
        require((df.explained_variance_ratio.cumsum() - cumulative).abs().lt(1e-8).all()
                and cumulative.is_monotonic_increasing, "Check cumulative variance.")
        require(df.retained.eq(cumulative.shift(fill_value=0) < .90).all(),
                "Retention flags disagree with the 90% threshold.")
    elif name == "scores":
        require(df.groupby(["split", "class"]).size().to_dict() ==
                {("Train", 0): 3, ("Train", 1): 2, ("Test", 0): 1, ("Test", 1): 1},
                "Expected five training rows and one test row per diagnosis.")
        require(df.pc2.isna().all() or df.pc2.notna().all(),
                "PC2 must be present for every profile or blank for all.")
    elif name in ("pair_metrics", "predictions"):
        _check_pairs(df, name == "predictions")
    return df


@st.cache_data(show_spinner=False, max_entries=32)
def _read(path, modified_ns, file_size):
    # The modification time and size are part of the cache key.
    with warnings.catch_warnings():
        warnings.simplefilter("error", pd.errors.ParserWarning)
        raw = pd.read_csv(path, encoding="utf-8-sig", float_precision="round_trip",
                          keep_default_na=False, na_values=[""], index_col=False,
                          dtype={k: str for k in TEXT | {"is_original", "retained"}})
    return _validate(_convert(raw, path.stem), path.stem, path.parent.name)


def load(name, method=None):
    """Return a frame and a local error message. Other sections load independently."""
    if name in ("variance", "scores"):
        folder = Path("pca_ml")
    elif name in ("pair_metrics", "predictions"):
        folder = Path("ensemble_ml")
    else:
        folder = Path("transcriptomics") / method
    relative = folder / f"{name}.csv"
    path = DATA / relative
    try:
        stat = path.stat()
        return _read(path, stat.st_mtime_ns, stat.st_size), None
    except FileNotFoundError:
        reason = "File missing."
    except (pd.errors.EmptyDataError, pd.errors.ParserError, pd.errors.ParserWarning, UnicodeError):
        reason = "Empty file or invalid UTF-8 CSV structure."
    except (OSError, OverflowError, TypeError):
        reason = "Check file access and numeric fields."
    except ValueError as exc:
        reason = str(exc)
    prompt = 1 if method else 2
    return None, f"{relative.as_posix()} · {reason} Restore the Prompt {prompt} export in Dashboard Data."


def check_rules(genes, rules):
    if genes is None or rules is None:
        return False
    rule = rules.iloc[0]
    mask = genes.fdr.lt(rule.fdr_threshold) & genes.log2fc.abs().ge(rule.abs_log2fc_threshold)
    return mask.equals(genes.significance.ne(NS))


def filter_genes(genes, query="", significance="All genes", direction="Both directions"):
    result = genes
    if query.strip():
        result = result[result.gene_id.str.contains(query.strip(), regex=False, case=False)]
    if significance == "Significant":
        result = result[result.significance != NS]
    elif significance != "All genes":
        result = result[result.significance == significance]
    if direction == "Higher in OCD":
        result = result[result.log2fc > 0]
    elif direction == "Lower in OCD":
        result = result[result.log2fc < 0]
    return result


def expression_table(genes, query, order):
    cols = ["gene_id", "mean_cpm_ocd", "mean_cpm_ctrl"]
    return filter_genes(genes, query)[cols].sort_values(
        [f"mean_cpm_{order.lower()}", "gene_id"], ascending=[False, True])


def rank_comparison(collapsed, separate):
    """Use the union of significant IDs so method-specific discoveries stay visible."""
    tables = []
    for key, frame in zip(METHODS, (collapsed, separate)):
        sig = frame.loc[frame.significance.ne(NS), ["gene_id", "significant_rank", "significance"]]
        tables.append(sig.rename(columns={"significant_rank": key + "_rank",
                                          "significance": key + "_direction"}))
    both = tables[0].merge(tables[1], how="outer", on="gene_id")
    return both.sort_values(["collapsed_rank", "separate_rank", "gene_id"])


def pc_count(df, target):
    hit = df.loc[df.cumulative_variance_ratio.ge(target), "pc"]
    return int(hit.iloc[0]) if not hit.empty else None


def model_summary(metrics):
    grouped = metrics.groupby("model")[list(METRICS)]
    means = grouped.mean().reindex(MODELS)
    counts = grouped.count().reindex(MODELS)
    individual = means.drop(VOTING).balanced_accuracy.dropna()
    best = individual.max()
    tied = individual.index[(individual - best).abs() < 1e-12].tolist()
    voting = means.loc[VOTING, "balanced_accuracy"]
    return means, counts, tied, best, voting


def model_table(metrics, pair, metric):
    if pair:
        table = metrics.loc[metrics.pair_id == pair].set_index("model")
    else:
        table, counts, *_ = model_summary(metrics)
        for key in METRICS:
            if counts[key].lt(len(PAIRS)).any():
                table[key + "_valid_pairs"] = counts[key]
    return table.sort_values(metric, ascending=False, kind="stable").reset_index()


def diagnostic_points(rows):
    """One held-out pair only. Combine probability ties before advancing the ROC."""
    require(len(rows) == 2 and rows.model.nunique() == rows.pair_id.nunique() == 1
            and set(rows.actual) == {0, 1}, "Select one model and one complete pair.")
    matrix = pd.crosstab(rows.actual, rows.predicted).reindex(index=[0, 1], columns=[0, 1], fill_value=0)
    by_score = rows.groupby("ocd_probability", sort=True).actual.agg(["sum", "size"]).iloc[::-1]
    positives = by_score["sum"]
    negatives = by_score["size"] - positives
    tpr = [0.0] + (positives.cumsum() / positives.sum()).tolist()
    fpr = [0.0] + (negatives.cumsum() / negatives.sum()).tolist()
    return matrix, fpr, tpr


# Shared Plotly styling. The page controls width and charts adapt to their container.
TEXT_COLOR, MUTED, GRID = "#E6EDF5", "#B1C1D3", "#2A3C52"
PANEL, HOVER, ZERO_LINE, DARK_LABEL = "#111E2F", "#24364B", "#496079", "#0B1421"
ORANGE, BLUE, TEAL = "#F3AB64", "#83B8F7", "#64D9C4"
NEUTRAL, GRAY = "#86A2BF", "#91A4BB"
COLORS = {"OCD": ORANGE, "CTRL": BLUE, UP: ORANGE, DOWN: BLUE, NS: GRAY}
SCALE = [[0, "#243C53"], [.5, "#53A4AB"], [1, "#8AE3D6"]]


def figure(x="", y="", height=365):
    fig = go.Figure()
    fig.update_layout(
        template="none", height=height, autosize=True,
        font=dict(family="Arial, sans-serif", size=13, color=TEXT_COLOR),
        paper_bgcolor="rgba(0,0,0,0)", plot_bgcolor=PANEL,
        margin=dict(l=6, r=12, t=12, b=6), hovermode="closest",
        hoverlabel=dict(bgcolor=HOVER, bordercolor=ZERO_LINE, font_size=13,
                        font_color=TEXT_COLOR, namelength=-1),
        modebar=dict(bgcolor="rgba(0,0,0,0)", color=MUTED, activecolor=TEAL),
        legend=dict(orientation="h", x=0, y=1.02, yanchor="bottom", font_size=12),
    )
    common = dict(automargin=True, gridcolor=GRID, zeroline=False, tickfont_color=MUTED,
                  title_font_size=13, title_standoff=10, nticks=6)
    fig.update_xaxes(title_text=x, **common)
    fig.update_yaxes(title_text=y, **common)
    return fig


def expression_plot(table, limit):
    top = table.head(limit)
    fig = figure("Mean CPM", height=max(300, 98 + 43 * len(top)))
    for group in GROUPS:
        fig.add_bar(name=group, x=top[f"mean_cpm_{group.lower()}"].tolist(), y=top.gene_id.tolist(),
                    orientation="h", marker_color=COLORS[group],
                    hovertemplate=group + " · %{x:,.3f} CPM<extra></extra>")
    fig.update_yaxes(autorange="reversed", type="category", showgrid=False, dtick=1, tickfont_size=12, ticklabelstandoff=6)
    fig.update_xaxes(rangemode="tozero", tickformat="~s", nticks=5)
    fig.update_layout(barmode="group", bargap=.28, bargroupgap=.09, barcornerradius=2,
                      legend_traceorder="normal", hovermode="y unified")
    return fig


def _wrap(text, n=23):
    return "<br>".join(html.escape(t) for t in textwrap.wrap(text, n))


def heatmap_plot(rows):
    data = rows.pivot(index="set_name", columns="group", values="mean_log2_cpm")[list(GROUPS)]
    labels = [_wrap(s, 19) for s in data.index]
    height = max(300, 110 + sum(max(42, 18 * (1 + s.count("<br>")) + 10) for s in labels))
    fig = figure(height=height)
    fig.add_heatmap(z=data.values.tolist(), x=list(GROUPS), y=list(range(len(labels))),
                    colorscale="Viridis", xgap=3, ygap=3,
                    colorbar=dict(title="Mean log₂ CPM", orientation="h", thickness=10, y=-.15),
                    customdata=[[s, s] for s in labels],
                    hovertemplate="<b>%{customdata}</b><br>%{x} · %{z:.3f} mean log₂ CPM<extra></extra>")
    fig.update_yaxes(tickmode="array", tickvals=list(range(len(labels))), ticktext=labels,
                     autorange="reversed", showgrid=False)
    fig.update_xaxes(side="top", showgrid=False)
    return fig


def differential_plot(genes, cutoff, volcano):
    if volcano:
        fig = figure("log₂ fold change", "−log₁₀ (raw p-value)")
    else:
        fig = figure("Mean log₂ CPM", "log₂ fold change")
    # Substituting the smallest positive float only affects the plotted coordinate.
    floor = math.nextafter(0., 1.)
    for category, symbol in ((NS, "circle"), (UP, "triangle-up"), (DOWN, "triangle-down")):
        g = genes.loc[genes.significance == category]
        if g.empty:
            continue
        x = g.log2fc if volcano else g.mean_log2_cpm
        y = g.p_value.map(lambda p: -math.log10(max(p, floor))) if volcano else g.log2fc
        fig.add_scattergl(
            name=category, mode="markers", x=x.tolist(), y=y.tolist(), text=g.gene_id.tolist(),
            marker=dict(symbol=symbol, size=5 if category == NS else 9, color=COLORS[category],
                        opacity=.58 if category == NS else .94),
            customdata=g[["log2fc", "p_value", "fdr", "mean_log2_cpm"]].values.tolist(),
            hovertemplate=("<b>%{text}</b><br>" + category + "<br>log₂FC  %{customdata[0]:.3f}"
                           "<br>Raw p  %{customdata[1]:.4g}<br>FDR  %{customdata[2]:.4g}"
                           "<br>Mean log₂ CPM  %{customdata[3]:.3f}<extra></extra>"))
    fig.update_layout(showlegend=True)
    for val in (-cutoff, cutoff):
        if volcano:
            fig.add_vline(x=val, line_color=MUTED, line_width=1, line_dash="dash")
        else:
            fig.add_hline(y=val, line_color=MUTED, line_width=1, line_dash="dash")
    if volcano:
        fig.update_yaxes(rangemode="tozero")
    return fig


def variance_plot(df):
    fig = figure("Principal component", "Training variance")
    for retained, label, color in ((True, "Retained", BLUE), (False, "Excluded", "#526981")):
        part = df.loc[df.retained == retained]
        if not part.empty:
            fig.add_bar(x=part.pc.tolist(), y=part.explained_variance_ratio.tolist(),
                        name=label, marker_color=color, width=.6,
                        hovertemplate="PC%{x} · " + label + "<br>Individual  %{y:.2%}<extra></extra>")
    fig.add_scatter(x=df.pc.tolist(), y=df.cumulative_variance_ratio.tolist(),
                    mode="lines+markers", name="Cumulative", line_color=TEAL, marker_size=8,
                    hovertemplate="PC%{x}<br>Cumulative  %{y:.2%}<extra></extra>")
    fig.add_hline(y=.9, line_dash="dot", line_color=MUTED, line_width=1.4,
                  annotation_text="90%", annotation_position="top left")
    fig.update_xaxes(tickvals=df.pc.tolist(), ticktext=[f"PC{i}" for i in df.pc], showgrid=False,
                     range=[.45, len(df) + .55])
    fig.update_yaxes(tickformat=".0%", range=[0, 1.07])
    return fig


def scores_plot(df, variance):
    two = df.pc2.notna().all()
    def axis(i):
        if variance is None or len(variance) < i:
            return f"PC{i}"
        return f"PC{i} ({variance.iloc[i-1].explained_variance_ratio:.1%})"

    fig = figure(axis(1), axis(2) if two else "Diagnosis")
    for code, group in ((1, "OCD"), (0, "CTRL")):
        for split, symbol in (("Train", "circle"), ("Test", "diamond")):
            part = df[(df["class"] == code) & (df.split == split)]
            label = f"{group} · {split}"
            fig.add_scatter(mode="markers", x=part.pc1.tolist(),
                            y=part.pc2.tolist() if two else [group] * len(part),
                            marker=dict(color=COLORS[group], size=13, symbol=symbol,
                                        line=dict(color=TEXT_COLOR, width=1.3)), name=label,
                            hovertemplate=label + "<br>PC1  %{x:.3f}" +
                            ("<br>PC2  %{y:.3f}" if two else "") + "<extra></extra>")
    fig.update_xaxes(zeroline=True, zerolinecolor=ZERO_LINE)
    if two:
        fig.update_yaxes(zeroline=True, zerolinecolor=ZERO_LINE)
    return fig


def metric_text(metric, value):
    if pd.isna(value):
        return "Undefined"
    return f"{value:.2%}" if metric in PERCENT else f"{value:.3f}"


SHORT = {"Logistic Regression": "Logistic reg.", "Decision Tree": "Decision tree",
         "KNN": "KNN", "Gradient Boosting": "Grad. boosting", "Random Forest": "Random forest",
         VOTING: "<b>Voting</b>"}


def ranking_plot(table, metric):
    fig = figure(METRICS[metric])
    signed = metric in SIGNED
    names = [SHORT[m] for m in table.model]
    for label, model, value in zip(names, table.model, table[metric]):
        color = TEAL if model == VOTING else NEUTRAL
        hint = f"<b>{model}</b><br>{METRICS[metric]} · {metric_text(metric, value)}<extra></extra>"
        if pd.notna(value):
            fig.add_bar(x=[value], y=[label], orientation="h", marker_color=color, width=.52,
                        name=model, hovertemplate=hint)
        if pd.isna(value) or value == 0:
            fig.add_scatter(x=[0], y=[label], mode="markers", name=model,
                            marker=dict(color=GRAY if pd.isna(value) else color, size=8,
                                        symbol="x" if pd.isna(value) else "circle"),
                            hovertemplate=hint)
        val = 0 if pd.isna(value) else value
        # Place labels for small negative values outside the bar to preserve its length.
        inside = val < -.85
        fig.add_annotation(x=val, y=label, showarrow=False,
                           xanchor="left" if inside or val >= 0 else "right",
                           xshift=7 if inside or val >= 0 else -4,
                           text="N/A" if pd.isna(value) else metric_text(metric, value),
                           font=dict(size=11, color=DARK_LABEL if inside else TEXT_COLOR))
    fig.update_layout(showlegend=False, barmode="overlay", barcornerradius=3)
    fig.update_xaxes(range=[-1.1, 1.75] if signed else [-.07, 1.49],
                     tickvals=[-1, 0, 1] if signed else [0, .5, 1],
                     tickformat=".0%" if metric in PERCENT else ".1f",
                     zeroline=True, zerolinecolor=ZERO_LINE)
    fig.update_yaxes(categoryorder="array", categoryarray=names, autorange="reversed",
                     showgrid=False, tickfont_size=12)
    return fig


def variation_plot(metrics, order, metric, pair):
    """Every cell is one exported score. Missing scores stay distinct from zero."""
    data = metrics.pivot(index="model", columns="pair_id", values=metric).loc[order, list(PAIRS)]
    labels = [SHORT[m] for m in order]
    signed = metric in SIGNED
    fig = figure("Held-out pair")
    ticks = [f"{i:02}" for i in range(1, 13)]
    hints = [[f"<b>{model}</b><br>{pid} · {metric_text(metric, data.at[model, pid])}"
              for pid in PAIRS] for model in order]
    fig.add_heatmap(
        x=list(range(1, 13)), y=labels, z=data.values.tolist(),
        zmin=-1 if signed else 0, zmax=1, xgap=2, ygap=3, customdata=hints,
        hovertemplate="%{customdata}<extra></extra>", hoverongaps=True,
        colorscale=[[0, "#E49569"], [.5, "#364B64"], [1, "#8AE3D6"]] if signed else SCALE,
        text=[["×" if pd.isna(v) else "" for v in row] for row in data.values],
        texttemplate="%{text}", textfont=dict(color=MUTED, size=12),
        colorbar=dict(orientation="h", y=-.25, yanchor="middle", thickness=9, len=.94,
                      tickvals=[-1, 0, 1] if signed else [0, .5, 1],
                      tickformat=".0%" if metric in PERCENT else ".1f"))
    fig.update_layout(margin_b=78)
    fig.update_yaxes(autorange="reversed", showgrid=False, tickfont_size=12)
    fig.update_xaxes(tickmode="array", tickvals=list(range(1, 13)), ticktext=ticks,
                     tickfont_size=10, tickangle=-90, showgrid=False, range=[.5, 12.5])
    if pair:
        j = PAIRS.index(pair) + 1
        fig.add_vrect(x0=j-.47, x1=j+.47, line_color=TEXT_COLOR, line_width=2, fillcolor="rgba(0,0,0,0)")
    return fig


def matrix_plot(matrix):
    fig = figure("Predicted diagnosis", "Actual diagnosis", 335)
    labels = list(LABELS.values())
    fig.add_heatmap(z=matrix.values.tolist(), x=labels, y=labels, zmin=0, zmax=2,
                    colorscale=SCALE, showscale=False, xgap=4, ygap=4,
                    hovertemplate="Actual  %{y}<br>Predicted  %{x}<br>Count  %{z}<extra></extra>")
    for i, row in enumerate(labels):
        for j, col in enumerate(labels):
            fig.add_annotation(x=col, y=row, text=str(matrix.iat[i, j]),
                               font=dict(size=26, color=DARK_LABEL if matrix.iat[i, j] >= 1 else TEXT_COLOR),
                               showarrow=False)
    fig.update_yaxes(autorange="reversed", showgrid=False, tickangle=0)
    fig.update_xaxes(showgrid=False, tickangle=0)
    return fig


def roc_plot(fpr, tpr, auc):
    fig = figure("False positive rate", "True positive rate", 335)
    fig.add_scatter(x=[0, 1], y=[0, 1], mode="lines", name="Chance",
                    line=dict(dash="dash", color=GRAY, width=2), hoverinfo="skip")
    fig.add_scatter(x=fpr, y=tpr, mode="lines+markers", line=dict(color=TEAL, width=3),
                    marker_size=9, name="AUC " + metric_text("roc_auc", auc),
                    hovertemplate="FPR  %{x:.1%}<br>TPR  %{y:.1%}<extra></extra>")
    fig.update_layout(legend_entrywidth=102)
    fig.update_xaxes(range=[-.045, 1.045], tickformat=".0%", dtick=.25)
    fig.update_yaxes(range=[-.045, 1.045], tickformat=".0%", dtick=.25)
    return fig

