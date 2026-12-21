"""LE4 Hackathon | Run with python -m streamlit run "Project Directory/app.py"."""
from html import escape

import pandas as pd
import streamlit as st

import backend as b


TITLE = "OCD Transcriptomics & Machine Learning"
PAGES = ("Gene Expression", "Differential Analysis", "PCA", "Model Comparison", "Model Diagnostics")
MEAN, ORIGINAL, INDIVIDUAL = "Mean across 12 pairs", "Original split", "Individual held-out pair"
KEEP = {"persist_state": "session"}
st.set_page_config(page_title=TITLE, layout="wide", initial_sidebar_state="auto")

# The native dark theme in .streamlit/config.toml covers tables, widgets and alerts.
# These styles match the dashboard cards and charts to that theme.
st.html("""
<style>
:root {
  --dashboard-page: #0B1421;
  --dashboard-panel: #111E2F;
  --dashboard-sidebar: #111F30;
  --dashboard-text: #E6EDF5;
  --dashboard-muted: #B1C1D3;
  --dashboard-border: #33465D;
  --dashboard-accent: #81E2CF;
}
.stApp, [data-testid="stHeader"] {background:var(--dashboard-page); color:var(--dashboard-text)}
[data-testid="stMainBlockContainer"] {padding:3.5rem 4% 3rem; max-width:100rem}
[data-testid="stSidebar"] {background:var(--dashboard-sidebar); border-right:1px solid var(--dashboard-border)}
[data-testid="stSidebarNavLink"] {padding:.52rem .7rem; margin:.08rem 0; border-radius:.5rem}
[data-testid="stSidebarNavLink"][aria-current="page"] {background:#1B3C43; color:var(--dashboard-accent)}
[data-testid="stSidebarNavLink"][aria-current="page"] span {color:var(--dashboard-accent); font-weight:600}
[data-testid="stNavSectionHeader"], .project-label {color:var(--dashboard-accent); font-size:.79rem;
    letter-spacing:.065em; font-weight:700; text-transform:uppercase}
.page-name {font-size:clamp(1.75rem,2.6vw,2.25rem); font-weight:700; letter-spacing:-.025em;
    color:var(--dashboard-text); margin:.18rem 0 .12rem; line-height:1.22}
.context {font-size:.96rem; color:var(--dashboard-muted); margin-bottom:.38rem}
[data-testid="stMetric"] {background:var(--dashboard-panel); border-color:var(--dashboard-border); padding:.85rem 1.1rem}
[data-testid="stVerticalBlock"][class*="st-key-panel_"] {background:var(--dashboard-panel)}
[data-testid="stMetric"] > div {padding:.15rem}
[data-testid="stMetricLabel"] p {font-weight:550; color:var(--dashboard-muted); white-space:normal; line-height:1.25}
[data-testid="stMetricValue"] {font-size:1.92rem; font-weight:650; color:var(--dashboard-text)}
.st-key-cohort [data-testid="stColumn"]:nth-child(2) [data-testid="stMetricValue"] {color:#F3AB64}
.st-key-cohort [data-testid="stColumn"]:nth-child(3) [data-testid="stMetricValue"] {color:#83B8F7}
.st-key-means [data-testid="stColumn"]:first-child [data-testid="stMetricValue"] {color:var(--dashboard-accent)}
[data-testid="stHeading"] h3 {font-size:1.15rem; padding:.1rem 0; line-height:1.3; color:var(--dashboard-text)}
[data-testid="stCaptionContainer"] {opacity:1}
[data-testid="stCaptionContainer"] p {color:var(--dashboard-muted); line-height:1.45}
[data-testid="stSidebar"] button[data-selected="true"] {
    color:var(--dashboard-accent) !important; background:#1B3C43 !important; border-color:#64D9C4 !important}
[data-testid="stSliderThumbValue"] {color:var(--dashboard-accent)}
[data-testid="stDownloadButton"] button {
    color:var(--dashboard-accent); background:#162F37; border-color:#40636C}
[data-testid="stDownloadButton"] button:hover {
    color:#BAFFF1; background:#20444B; border-color:#64D9C4}
@media(min-width:761px) and (max-width:1010px) {
 [data-testid="stHorizontalBlock"]:has(.stPlotlyChart) {flex-wrap:wrap}
 [data-testid="stHorizontalBlock"]:has(.stPlotlyChart) > [data-testid="stColumn"] {flex-basis:100%}
 [data-testid="stMetric"] {padding:.55rem}
 [data-testid="stMetricValue"] {font-size:1.45rem}
}
@media(max-width:760px) {
 [data-testid="stMainBlockContainer"] {padding:3.8rem .9rem 2rem}
 [data-testid="stMetric"] {padding:.55rem .9rem}
 [data-testid="stMetricValue"] {font-size:1.5rem}
 .project-label {font-size:.7rem}
}
</style>
""")


def header(page, subtitle):
    st.html(f"""<div class="project-label">{escape(TITLE)}</div>
    <div role="heading" aria-level="1" class="page-name">{escape(page)}</div>
    <div class="context">{escape(subtitle)}</div>""")


def section(title):
    st.subheader(title, anchor=False)


def cards(items, key):
    with st.container(key=key):
        for col, (label, value) in zip(st.columns(len(items)), items):
            col.metric(label, value, border=True)


def chart(fig):
    st.plotly_chart(fig, width="stretch", theme=None, config={
        "displaylogo": False, "responsive": True, "scrollZoom": False,
        "modeBarButtonsToRemove": ["lasso2d", "select2d", "autoScale2d"],
    })


def chart_card(col, title, fig, description=None):
    with col.container(border=True, key="panel_" + title.lower().replace(" ", "_")):
        section(title)
        if description:
            st.caption(description)
        chart(fig)


def problem(message):
    if message:
        st.warning(message)


def show_table(frame, filename, labels=None, formats=None, percent=(), max_rows=10):
    """Format a display copy only. Download the filtered rows at source precision."""
    if frame.empty:
        st.info("No rows match the current filters. Clear the search or widen the selection.")
        return
    view = frame.copy()
    # Use readable words instead of the dim, disabled checkboxes in a data table.
    for c in view.columns:
        if pd.api.types.is_bool_dtype(view[c]):
            view[c] = view[c].map({True: "Yes", False: "No"})
    labels = labels or {}
    config = {}
    for c in percent:
        view[c] = view[c] * 100
        config[c] = st.column_config.NumberColumn(labels.get(c, c), format="%.2f%%")
    for c, fmt in (formats or {}).items():
        config[c] = st.column_config.NumberColumn(labels.get(c, c), format=fmt)
    for c, label in labels.items():
        if c == "model":
            config[c] = st.column_config.TextColumn(label, pinned=True)
        else:
            config.setdefault(c, label)
    st.dataframe(view, hide_index=True, width="stretch", placeholder="N/A",
                 column_config=config, height=38 + 35 * min(len(view), max_rows))
    st.download_button("Download CSV", frame.to_csv(index=False).encode("utf-8"),
                       file_name=filename + ".csv", mime="text/csv", key="csv_" + filename,
                       icon=":material/download:", on_click="ignore")


def gene_search(key):
    return st.sidebar.text_input("Gene search", placeholder="Ensembl ID or part of an ID",
                                 icon=":material/search:", key=key, **KEEP)


def method_text(method):
    if method == "collapsed":
        return "Repeated samples collapsed · One profile per participant"
    return "Repeated samples kept separate · One profile per sample"


def expression():
    method = st.session_state.method
    query = gene_search("expression_search")
    with st.sidebar:
        order = st.segmented_control("Rank by mean CPM", b.GROUPS, default="OCD",
                                     required=True, width="stretch", key="rank_by", **KEEP)
        limit = st.select_slider("Top genes", [5, 8, 10, 15, 20, 25], value=8, key="limit", **KEEP)
        kind = st.selectbox("Heatmap sets", ["Module", "Pathway"], key="kind", **KEEP)

    groups, err = b.load("groups", method)
    context = method_text(method)
    if groups is not None:
        n = groups.set_index("group").n_participants
        context += f" · {n['OCD']} OCD participants and {n['CTRL']} neurological controls"
    header(PAGES[0], context)
    problem(err)
    if groups is not None:
        groups = groups.set_index("group")
        cards([("Total participants", int(n.sum())),
               ("OCD profiles", int(groups.at["OCD", "n_profiles"])),
               ("CTRL profiles", int(groups.at["CTRL", "n_profiles"]))],
              "cohort")

    genes, err = b.load("gene_results", method)
    problem(err)
    if genes is not None:
        table = b.expression_table(genes, query, order)
        with st.container(border=True, key="panel_gene_expression"):
            section("Top genes by mean expression")
            if table.empty:
                st.info("No gene IDs match your search. Try a shorter Ensembl ID.")
            else:
                st.caption(f"Top {min(limit, len(table))} of {len(table):,} genes by {order} mean CPM"
                           " · TMM-normalized counts per million")
                chart(b.expression_plot(table, limit))
                if method == "separate":
                    st.caption("Each sample has equal weight. Participants with two samples contribute twice.")
                else:
                    st.caption("Each participant contributes once to the group mean.")
        if not table.empty:
            with st.container(border=True, key="panel_gene_expression_table"):
                section("Gene expression table")
                st.caption(f"{len(table):,} matching {'gene' if len(table) == 1 else 'genes'} · "
                           "The chart limit only changes the plot.")
                show_table(table, f"{method}_expression_{order.lower()}",
                           {"gene_id": "Gene ID", "mean_cpm_ocd": "OCD CPM",
                            "mean_cpm_ctrl": "CTRL CPM"},
                           {"mean_cpm_ocd": "%.4f", "mean_cpm_ctrl": "%.4f"})

    heat, err = b.load("heatmap", method)
    with st.container(border=True, key="panel_gene_heatmap"):
        section(f"{kind} expression")
        problem(err)
        if heat is None:
            return
        rows = heat.loc[heat.set_type == kind].sort_values(["set_name", "group"])
        if rows.empty:
            reason = ("contains headers only" if heat.empty else f"has no {kind.lower()} rows")
            st.info(f"Mapping results unavailable. {method}/heatmap.csv {reason}. "
                    "A populated Prompt 1 heatmap export supplies expression and coverage.")
            return
        st.caption("Mean log₂ CPM across mapped genes by diagnosis. Gene set averages measure expression only.")
        # Limit the coverage table and its download to the visible sets.
        names = rows.set_name.unique().tolist()
        if len(names) > 15:
            starts = list(range(0, len(names), 15))
            start = st.selectbox("Sets shown in chart", starts,
                                 format_func=lambda n: f"{n+1} to {min(n+15, len(names))} of {len(names)}",
                                 key=f"heat_{method}_{kind}", **KEEP)
            rows = rows[rows.set_name.isin(names[start:start+15])]
        chart(b.heatmap_plot(rows))
        section("Mapped gene coverage")
        show_table(rows, f"{method}_{kind.lower()}_coverage",
                   {"set_name": "Set", "group": "Diagnosis", "set_type": "Type",
                    "mapped_genes": "Mapped genes", "coverage": "Coverage",
                    "mean_log2_cpm": "Mean log₂ CPM"}, {"mean_log2_cpm": "%.3f"}, ["coverage"])


def method_comparison(method, genes, query, status, direction):
    with st.container(border=True, key="panel_significant_overlap"):
        section("Significant genes across approaches")
        other = "separate" if method == "collapsed" else "collapsed"
        second, err = b.load("gene_results", other)
        problem(err)
        other_rules, err = b.load("rules", other)
        problem(err)
        if second is None or other_rules is None:
            return
        if not b.check_rules(second, other_rules):
            st.warning(f"Check Prompt 1 {other}/rules.csv and gene_results.csv. Significance labels disagree.")
            return
        if set(genes.gene_id) != set(second.gene_id):
            st.warning("The Prompt 1 gene_results.csv files cover different gene IDs. Check both exports.")
            return
        selected = {k: b.filter_genes(v, query, status, direction)
                    for k, v in ((method, genes), (other, second))}
        ranks = b.rank_comparison(selected["collapsed"], selected["separate"])
        a, z = ranks.collapsed_rank.notna(), ranks.separate_rank.notna()
        counts = pd.DataFrame([{"Collapsed": int(a.sum()), "Separate": int(z.sum()),
                                "Shared IDs": int((a & z).sum()), "Collapsed only": int((a & ~z).sum()),
                                "Separate only": int((z & ~a).sum())}])
        st.caption("Each approach uses its own results and the same sidebar filters. Shared IDs meet both selections.")
        st.dataframe(counts, hide_index=True, width="stretch")
        if ranks.empty:
            st.caption("No significant genes to rank for this selection.")
        else:
            show_table(ranks, "significant_gene_overlap",
                       {"gene_id": "Gene ID", "collapsed_rank": "Collapsed rank",
                        "separate_rank": "Separate rank", "collapsed_direction": "Collapsed direction",
                        "separate_direction": "Separate direction"})


def differential():
    method = st.session_state.method
    query = gene_search("differential_search")
    status = st.sidebar.selectbox("Significance", ["All genes", "Significant", b.UP, b.DOWN, b.NS],
                                  key="significance", **KEEP)
    direction = st.sidebar.selectbox("Direction", ["Both directions", "Higher in OCD", "Lower in OCD"],
                                     key="direction", **KEEP)
    header(PAGES[1], method_text(method) + " · OCD versus CTRL")
    genes, err = b.load("gene_results", method)
    problem(err)
    if genes is None:
        return
    rules, err = b.load("rules", method)
    problem(err)
    valid = b.check_rules(genes, rules)
    if rules is not None and not valid:
        st.warning(f"Check Prompt 1 {method}/rules.csv and gene_results.csv. Significance labels disagree.")
    counts = genes.significance.value_counts()
    up, down = int(counts.get(b.UP, 0)), int(counts.get(b.DOWN, 0))
    cards([("Tested genes", f"{len(genes):,}"), ("Significant", f"{up+down:,}"),
           ("Upregulated", f"{up:,}"), ("Downregulated", f"{down:,}")], "gene_totals")
    data = b.filter_genes(genes, query, status, direction)
    summary = f"Full analysis · {len(genes)-up-down:,} nonsignificant genes"
    if valid:
        rule = rules.iloc[0]
        cutoff = rule.abs_log2fc_threshold
        summary += f" · FDR < {rule.fdr_threshold:g} and |log₂FC| ≥ {cutoff:g}"
    st.caption(summary)
    if valid:
        if data.empty:
            st.info("No genes match these filters. Choose All genes and Both directions to view the full analysis.")
        else:
            left, right = st.columns(2)
            chart_card(left, "Volcano plot", b.differential_plot(data, cutoff, True))
            chart_card(right, "MA plot", b.differential_plot(data, cutoff, False))
            st.caption(f"{len(data):,} genes shown · Dashed lines mark the fold-change cutoffs. "
                       "The volcano plot shows raw p-values. Significance uses FDR.")
            if data.p_value.eq(0).any():
                st.caption("Zero p-values use the smallest positive float for plotting. CSV values stay zero.")
        method_comparison(method, genes, query, status, direction)
    with st.container(border=True, key="panel_tested_genes"):
        section("Tested genes")
        st.caption(f"{len(data):,} of {len(genes):,} genes · Positive log₂FC indicates higher expression in OCD. "
                   "Only significant genes receive ranks.")
        cols = ["gene_id", "log2fc", "p_value", "fdr", "significance", "significant_rank", "mean_log2_cpm"]
        result = data[cols].sort_values(["significant_rank", "p_value", "gene_id"])
        show_table(result, f"{method}_tested_genes",
                   {"gene_id": "Gene ID", "log2fc": "log₂FC", "p_value": "Raw p-value",
                    "fdr": "FDR", "significance": "Significance", "significant_rank": "Rank",
                    "mean_log2_cpm": "Mean log₂ CPM"},
                   {"log2fc": "%.4f", "p_value": "%.4e", "fdr": "%.4e", "mean_log2_cpm": "%.4f"})


def pca():
    header(PAGES[2], "Original split · 5 training participants and 2 test participants")
    variance, var_error = b.load("variance")
    scores, score_error = b.load("scores")
    problem(var_error)
    problem(score_error)
    if variance is not None:
        cards([(f"PCs for {t}% variance", b.pc_count(variance, t / 100) or "Unreached")
               for t in (80, 90, 95)], "pc_counts")
        kept = variance[variance.retained]
        pcs = ", ".join("PC" + str(i) for i in kept.pc)
        retained = kept.cumulative_variance_ratio.iloc[-1]
        st.caption(f"Retained for modeling · {pcs} explain {retained:.2%} of training variance. "
                   "Variance describes expression patterns. See Model Comparison for accuracy.")
    if scores is not None and scores.pc2.isna().all():
        st.caption("PC2 scores are unavailable. The score plot shows PC1 by diagnosis.")
    elif scores is not None and variance is not None and 2 not in set(variance.loc[variance.retained, "pc"]):
        st.caption("PC2 appears for visualization only. The model uses PC1.")
    if variance is not None or scores is not None:
        left, right = st.columns(2) if variance is not None and scores is not None else (st, st)
        if variance is not None:
            chart_card(left, "Explained variance", b.variance_plot(variance))
        if scores is not None:
            chart_card(right, "Participant scores", b.scores_plot(scores, variance))
    if variance is not None:
        with st.container(border=True, key="panel_component_variance"):
            section("Component variance")
            show_table(variance, "original_variance",
                       {"pc": "Component", "explained_variance_ratio": "Individual",
                        "cumulative_variance_ratio": "Cumulative", "retained": "Retained"},
                       percent=["explained_variance_ratio", "cumulative_variance_ratio"])
    if scores is not None:
        with st.container(border=True, key="panel_original_scores"):
            section("Original split scores")
            table = scores.assign(diagnosis=scores["class"].map(b.LABELS))
            cols = ["class", "diagnosis", "split", "pc1", "pc2"]
            show_table(table[cols], "original_scores", {"class": "Class", "diagnosis": "Diagnosis",
                       "split": "Split", "pc1": "PC1", "pc2": "PC2"}, {"pc1": "%.4f", "pc2": "%.4f"})


def pick_pair(original, key):
    return st.sidebar.selectbox("Held-out pair", b.PAIRS, index=b.PAIRS.index(original), key=key,
                                format_func=lambda p: p + " · Original" if p == original else p, **KEEP)


def comparison():
    metrics, err = b.load("pair_metrics")
    if metrics is None:
        header(PAGES[3], "Six classifiers · 12 held-out pairs")
        problem(err)
        return
    original = b.original_pair(metrics)
    scope = st.sidebar.selectbox("Evaluation scope", [MEAN, ORIGINAL, INDIVIDUAL], key="scope", **KEEP)
    pair = None
    if scope == ORIGINAL:
        pair = original
    elif scope == INDIVIDUAL:
        pair = pick_pair(original, "compare_pair")
    options = list(b.METRICS)
    metric = st.sidebar.selectbox("Metric", options, index=options.index("balanced_accuracy"),
                                  format_func=b.METRICS.get, key="metric", **KEEP)
    scope_text = MEAN if not pair else ("Original split" if pair == original else "Held-out pair") + f" · {pair}"
    header(PAGES[3], scope_text + " · " + b.METRICS[metric])
    _, _, leaders, best, voting = b.model_summary(metrics)
    difference = (voting - best) * 100
    section("Mean balanced accuracy across 12 pairs")
    cards([("Voting Classifier", b.metric_text("balanced_accuracy", voting)),
           ("Best individual model", b.metric_text("balanced_accuracy", best)),
           ("Voting minus best", "Undefined" if pd.isna(difference) else f"{difference:+.2f} pp")], "means")
    lead_in = "Tied leaders" if len(leaders) > 1 else "Best individual model"
    st.caption(f"{lead_in} · {', '.join(leaders) if leaders else 'Undefined'}"
               " · pp means percentage points. These summaries always use all 12 pairs.")
    table = b.model_table(metrics, pair, metric)
    left, right = st.columns(2)
    chart_card(left, "Model ranking", b.ranking_plot(table, metric), scope_text + " · " + b.METRICS[metric])
    chart_card(right, "Variation across 12 pairs", b.variation_plot(metrics, table.model.tolist(), metric, pair),
               b.METRICS[metric] + (" · " + pair + " outlined" if pair else " · P01 to P12"))
    if metrics[metric].isna().any():
        st.caption("N/A and × mark undefined scores. A dot at zero represents a measured zero.")
    with st.container(border=True, key="panel_evaluation_metrics"):
        section("All evaluation metrics")
        st.caption(f"{scope_text} · Ranked by {b.METRICS[metric]}. "
                   + ("Each mean excludes undefined scores. Valid pair counts appear for incomplete metrics."
                      if not pair else "N/A marks an undefined score."))
        labels = {"model": "Model", "pair_id": "Pair", "is_original": "Original", **b.METRICS}
        labels.update({m + "_valid_pairs": f"{b.METRICS[m]} · valid pairs" for m in b.METRICS})
        # Keep the selected metric beside the model name, even on a phone.
        first = ["model", metric]
        if metric + "_valid_pairs" in table:
            first.append(metric + "_valid_pairs")
        table = table[first + [c for c in table if c not in first]]
        show_table(table, "model_metrics_" + (pair or "mean"), labels,
                   {"mcc": "%.3f", "kappa": "%.3f", "roc_auc": "%.3f"}, b.PERCENT)
    st.caption("Seven participants form 12 overlapping test pairs. Each split tests one OCD participant "
               "and one neurological control. Treat these estimates as exploratory.")


def diagnostics():
    metrics, metric_error = b.load("pair_metrics")
    predictions, pred_error = b.load("predictions")
    if predictions is None and metrics is None:
        header(PAGES[4], "One held-out pair per diagnostic view")
        problem(metric_error)
        problem(pred_error)
        return
    original = b.original_pair(predictions if predictions is not None else metrics)
    model = st.sidebar.selectbox("Model", b.MODELS, index=b.MODELS.index(b.VOTING),
                                 key="diagnostic_model", **KEEP)
    pair = pick_pair(original, "diagnostic_pair")
    kind = "Original split" if pair == original else "Held-out pair"
    header(PAGES[4], f"{model} · {kind} {pair} · 2 test participants")
    problem(metric_error)
    problem(pred_error)
    if metrics is not None and predictions is not None and b.original_pair(metrics) != original:
        st.warning("Prompt 2 pair_metrics.csv and predictions.csv flag different original pairs. "
                   "Showing predictions only. Restore matching exports for the metrics.")
        metrics = None
    auc = None
    if metrics is not None:
        row = metrics.loc[(metrics.model == model) & (metrics.pair_id == pair)].iloc[0]
        auc = row.roc_auc
        cards([(b.METRICS[k], b.metric_text(k, row[k])) for k in ("accuracy", "f1", "roc_auc")],
              "diagnostic_metrics")
    st.caption("This split holds out one OCD participant and one neurological control. The 12 pairs reuse "
               "the same seven participants. Two test cases do not establish clinical performance.")
    if predictions is None:
        return
    rows = predictions.loc[(predictions.model == model) & (predictions.pair_id == pair)].copy()
    matrix, fpr, tpr = b.diagnostic_points(rows)
    left, right = st.columns(2)
    chart_card(left, "Confusion matrix", b.matrix_plot(matrix))
    chart_card(right, "ROC curve", b.roc_plot(fpr, tpr, auc))
    with st.container(border=True, key="panel_predictions"):
        section("Actual and predicted diagnoses")
        st.caption(f"{model} · {pair} · OCD is the positive class. Probabilities come from the selected split.")
        rows["actual_label"] = rows.actual.map(b.LABELS)
        rows["predicted_label"] = rows.predicted.map(b.LABELS)
        cols = ["actual_label", "predicted_label", "ocd_probability", "model", "pair_id",
                "actual", "predicted", "is_original"]
        # Small, distinct probabilities need more precision than the summary cards.
        view = rows[cols].copy()
        view["ocd_probability"] = rows.ocd_probability.map(lambda x: f"{x:.8g}")
        st.dataframe(view[cols[:3]], hide_index=True, width="stretch",
                     column_config={"actual_label": "Actual", "predicted_label": "Predicted",
                                    "ocd_probability": "OCD probability (0 to 1)"})
        st.download_button("Download CSV", rows[cols].to_csv(index=False).encode("utf-8"),
                           file_name=f"{pair}_{model.lower().replace(' ', '_')}_predictions.csv",
                           mime="text/csv", icon=":material/download:", on_click="ignore")


functions = [expression, differential, pca, comparison, diagnostics]
icons = ["bar_chart", "scatter_plot", "bubble_chart", "leaderboard", "grid_view"]
navigation = [st.Page(func, title=title, icon=f":material/{icon}:", default=i == 0,
                      url_path=title.lower().replace(" ", "-"))
              for i, (title, func, icon) in enumerate(zip(PAGES, functions, icons))]
active = st.navigation({"LE4 Hackathon": navigation}, expanded=True)
if active.title in PAGES[:2]:
    st.sidebar.segmented_control("Replicate approach", list(b.METHODS), default="collapsed",
                                 format_func=str.title, required=True, width="stretch",
                                 help="Collapsed combines repeated samples per participant. Separate retains each sample.",
                                 key="method", **KEEP)
active.run()

