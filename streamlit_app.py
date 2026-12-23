"""Sorbent • small-library Streamlit client. Runs the published Python engine in-process."""

import hashlib
import json
from dataclasses import asdict
from html import escape
from pathlib import Path
from typing import Any

import altair as alt
import pandas as pd
import streamlit as st
from rdkit import Chem
from rdkit.Chem import Draw
from sorbent.schemas.filters import RuleSet

from app.library_io import (
    DESCRIPTORS,
    Run,
    csv_header,
    decode,
    export_csv,
    export_sdf,
    issues,
    read_library,
    run_triage,
    select_rows,
    status,
)

ROOT = Path(__file__).resolve().parent / "app"
REPO = "https://github.com/yboulaamane/sorbent"
TEAL, VIOLET, GOLD, CORAL = "#078879", "#8263d2", "#db8423", "#d95959"
DEFAULTS = dict(rules=["veber"], catalogs=["pains", "brenk"])
WORKFLOW = {
    "Overview": "space_dashboard",
    "Compounds": "biotech",
    "Quality checks": "fact_check",
    "Export": "download",
}

st.set_page_config(
    page_title="Sorbent · Compound triage",
    page_icon=":material/filter_alt:",
    layout="wide",
    initial_sidebar_state="auto",
)
st.html("<style>" + (ROOT / "style.css").read_text(encoding="utf-8") + "</style>")


def html(markup: str) -> None:
    st.html(f'<div class="sorb">{markup}</div>')


def heading(title: str, tag: str = "", tone: str = "") -> None:
    badge = f'<span class="pill {tone}">{escape(tag)}</span>' if tag else ""
    html(f'<div class="heading"><h2>{escape(title)}</h2>{badge}</div>')


def example() -> list[tuple[str, str]]:
    return read_library((ROOT / "example.smi").read_text(encoding="utf-8"))


def replace_run(name: str, records: list[tuple[str, str]], **options: Any) -> None:
    # Commit only after a successful run. No global cache of user submissions.
    with st.spinner("Standardizing structures and ranking compounds…"):
        result = run_triage(name, records, **options)
    st.session_state.run = result
    st.session_state.revision = st.session_state.get("revision", 0) + 1
    st.session_state.pop("sdf", None)


def first_column(names: list[str], preferred: set[str]) -> int:
    return next((i for i, n in enumerate(names) if n.casefold() in preferred), 0)


@st.dialog("New library", width="large")
def new_library() -> None:
    source = st.radio("Source", ["Upload file", "Paste SMILES", "Example"], horizontal=True)
    name, text, smiles_col, id_col = "Pasted library", "", None, None
    try:
        if source == "Upload file":
            file = st.file_uploader("SMILES or CSV", type=["smi", "txt", "csv"])
            if file is not None:
                name, text = file.name, decode(file.getvalue())
                if name.lower().endswith(".csv"):
                    names = csv_header(text)
                    left, right = st.columns(2)
                    smiles_col = left.selectbox(
                        "SMILES column",
                        names,
                        index=first_column(names, {"smiles", "canonical_smiles"}),
                    )
                    choices = [None] + [n for n in names if n != smiles_col]
                    index = first_column(
                        [x or "" for x in choices], {"id", "name", "identifier", "compound_id"}
                    )
                    id_col = right.selectbox(
                        "ID column", choices, index=index, format_func=lambda x: x or "Generate IDs"
                    )
        elif source == "Paste SMILES":
            text = st.text_area(
                "One SMILES per line, optionally followed by an ID",
                placeholder="CCO Ethanol\nCC(=O)O Acetic acid",
                height=155,
            )
        else:
            name = "Example library"
            text = (ROOT / "example.smi").read_text(encoding="utf-8")
            st.download_button(
                "Download example", text, "sorbent-example.smi", "text/plain", on_click="ignore"
            )
        st.caption(
            "Up to 1,000 rows · 2 MB · UTF-8. Use public structures on a hosted instance. "
            "Submitting a library replaces this session’s results and resets the filters."
        )
        if st.button(
            "Run triage", type="primary", disabled=not text.strip(), icon=":material/play_arrow:"
        ):
            records = read_library(text, smiles_col, id_col)
            replace_run(name, records, **DEFAULTS)
            st.rerun()
    except (ValueError, RuntimeError) as err:
        st.error(str(err))


@st.dialog("Triage settings")
def settings(run: Run) -> None:
    cfg = run.config
    with st.form("triage"):
        rules = st.multiselect(
            "Property rules", [v.value for v in RuleSet], default=cfg["rule_sets"]
        )
        catalogs = st.multiselect(
            "Structural alert catalogs",
            ["pains", "brenk", "nih", "zinc"],
            default=cfg["alert_catalogs"],
            format_func=str.upper,
        )
        dedup = st.checkbox("Collapse duplicate structures", value=cfg["deduplicate"])
        cluster = st.checkbox(
            "Group similar compounds",
            value=cfg["cluster"],
            help="Butina clustering on Morgan fingerprints, Tanimoto distance cutoff 0.35.",
        )
        st.caption(
            "Rules are reported independently. Alert hits affect the score. "
            "Neither automatically excludes a compound."
        )
        if st.form_submit_button("Recalculate", type="primary"):
            if not catalogs:
                st.error("Choose at least one alert catalog.")
            else:
                try:
                    replace_run(
                        run.name,
                        run.submitted,
                        rules=rules,
                        catalogs=catalogs,
                        deduplicate=dedup,
                        cluster=cluster,
                    )
                except (ValueError, RuntimeError) as exc:
                    st.error(str(exc))
                else:
                    st.rerun()


def sidebar(run: Run) -> str:
    with st.sidebar:
        html("""<div class="brand">
        <svg class="mark" viewBox="0 0 36 38" aria-hidden="true" fill="none" stroke-width="2.4">
          <path d="M17 3 31 11 31 27 17 35 3 27 3 11Z" stroke="#0a897a"/>
          <path d="M9 14h16m-13 5h10m-7 5h4" stroke="#805ac8" stroke-linecap="round"/>
          <circle cx="30" cy="10" r="4.3" stroke="#f4f2fa" fill="#ec9651"/>
        </svg><span>Sor<b>bent</b></span></div><div class="brand-sub">Compound triage</div>""")
        page = st.radio(
            "Workflow",
            list(WORKFLOW),
            key="workflow",
            format_func=lambda name: f":material/{WORKFLOW[name]}:  {name}",
        )
        st.divider()
        html(
            f'<div class="eyebrow">Current library</div><div class="file">{escape(run.name)}</div>'
            f"<small>{run.counts['submitted']:,} rows · {run.counts['retained']:,} retained</small>"
        )
        if st.button("New library", icon=":material/add:", type="primary", width="stretch"):
            new_library()
        if st.button("Triage settings", icon=":material/tune:", width="stretch"):
            settings(run)
        st.caption(
            " · ".join(
                [
                    *(x.title() for x in run.config["rule_sets"]),
                    *(x.upper() for x in run.config["alert_catalogs"]),
                ]
            )
        )
        if run.name != "Example library" or run.submitted != example():
            if st.button("Clear and load example", type="tertiary", icon=":material/restart_alt:"):
                replace_run("Example library", example(), **DEFAULTS)
                st.rerun()
        st.divider()
        st.markdown(f"[GitHub ↗]({REPO})　 [Methods ↗]({REPO}#the-science-layer)")
        st.caption(" · ".join(f"{key} {value}" for key, value in run.versions.items()))
    return page


def stats(items: list[tuple[str, str | int, str]]) -> None:
    html(
        '<div class="stats">'
        + "".join(
            '<div class="stat"><small>'
            f'<i class="dot" style="background:{color}"></i>{label}</small>'
            f"<b>{value}</b></div>"
            for label, value, color in items
        )
        + "</div>"
    )


def diagram(row: dict) -> None:
    mol = Chem.MolFromSmiles(row["standard_smiles"])
    if mol is not None:
        # Alert atom indices refer to the engine's original atom order. A SMILES
        # round trip can reorder atoms, so no unverified highlights are drawn.
        picture = Draw.MolToImage(mol, size=(680, 380))
        st.image(picture, width=340)
    else:
        st.info("Structure depiction unavailable.")


def identity(row: dict) -> None:
    d = row["descriptors"]
    html(
        f'<div class="heading"><div class="compound">{escape(row["identifier"])}</div>'
        f'<span class="pill">Score {row["score"]:.3f}</span></div>'
    )
    diagram(row)
    facts = [
        ("MW (Da)", f"{d['molecular_weight']:.1f}"),
        ("cLogP", f"{d['clogp']:.2f}"),
        ("TPSA (Å²)", f"{d['tpsa']:.1f}"),
    ]
    html(
        '<div class="facts">'
        + "".join(f"<div><small>{k}</small><b>{v}</b></div>" for k, v in facts)
        + "</div>"
    )


def table(rows: list[dict], key: str, selectable: bool = True) -> dict:
    frame = pd.DataFrame(
        [
            {
                "Compound": r["identifier"],
                "Score": r["score"],
                "MW (Da)": r["descriptors"]["molecular_weight"],
                "cLogP": r["descriptors"]["clogp"],
                "TPSA (Å²)": r["descriptors"]["tpsa"],
                "Alerts": len(r["alerts"]),
                "Cluster": r["cluster_id"],
                "Representative": r["is_cluster_representative"],
            }
            for r in rows
        ]
    )
    if frame["Cluster"].isna().all():
        frame = frame.drop(columns=["Cluster", "Representative"])
    cols = {
        k: st.column_config.NumberColumn(format=fmt)
        for k, fmt in {
            "Score": "%.3f",
            "MW (Da)": "%.1f",
            "cLogP": "%.2f",
            "TPSA (Å²)": "%.1f",
        }.items()
    }
    event = st.dataframe(
        frame,
        hide_index=True,
        width="stretch",
        height=min(365, 40 + 35 * len(rows)),
        column_config=cols,
        key=key,
        on_select="rerun" if selectable else "ignore",
        selection_mode="single-row",
    )
    if selectable and event.selection.rows:
        return rows[event.selection.rows[0]]
    return rows[0]


def overview(run: Run, rev: int) -> None:
    rows, counts = run.kept, run.counts
    stats(
        [
            ("Submitted", f"{counts['submitted']:,}", VIOLET),
            ("Retained", len(rows), TEAL),
            ("Duplicates", counts["duplicates_removed"], GOLD),
            ("With alerts", sum(bool(r["alerts"]) for r in rows), CORAL),
        ]
    )
    if not rows:
        st.warning(
            "No structures could be ranked. Open Quality checks to inspect the submitted rows."
        )
        return
    left, right = st.columns([1.7, 1], gap="medium")
    with left, st.container(key="map"):
        heading(
            "Chemical space",
            f"{counts['clusters']} clusters" if run.config["cluster"] else "Clustering off",
            "violet",
        )
        xcol, ycol = st.columns(2)
        keys = list(DESCRIPTORS)
        x = xcol.selectbox(
            "X axis", keys, format_func=DESCRIPTORS.get, index=0, label_visibility="collapsed"
        )
        y = ycol.selectbox(
            "Y axis", keys, format_func=DESCRIPTORS.get, index=1, label_visibility="collapsed"
        )
        data = pd.DataFrame(
            [
                {
                    "compound": r["identifier"],
                    "x": r["descriptors"][x],
                    "y": r["descriptors"][y],
                    "score": r["score"],
                    "status": "Flagged" if r["alerts"] else "Unflagged",
                }
                for r in rows
            ]
        )
        point = alt.selection_point(name="picked", fields=["compound"], on="click", toggle=False)
        chart = (
            alt.Chart(data)
            .mark_point(filled=True, size=105, stroke="white", strokeWidth=1)
            .encode(
                x=alt.X("x:Q", title=DESCRIPTORS[x], scale=alt.Scale(zero=False)),
                y=alt.Y("y:Q", title=DESCRIPTORS[y], scale=alt.Scale(zero=False)),
                color=alt.Color(
                    "status:N",
                    legend=None,
                    scale=alt.Scale(domain=["Unflagged", "Flagged"], range=[TEAL, GOLD]),
                ),
                shape=alt.Shape(
                    "status:N",
                    legend=None,
                    scale=alt.Scale(domain=["Unflagged", "Flagged"], range=["circle", "diamond"]),
                ),
                opacity=alt.condition(point, alt.value(0.94), alt.value(0.28)),
                tooltip=[
                    alt.Tooltip("compound:N", title="Compound"),
                    alt.Tooltip("x:Q", title=DESCRIPTORS[x], format=".2f"),
                    alt.Tooltip("y:Q", title=DESCRIPTORS[y], format=".2f"),
                    alt.Tooltip("score:Q", title="Score", format=".3f"),
                    alt.Tooltip("status:N", title="Alerts"),
                ],
            )
            .add_params(point)
            .properties(height=240)
            .configure_view(stroke=None)
            .configure_axis(
                gridColor="#eeecf5",
                domain=False,
                tickColor="#ddd9eb",
                titleColor="#615d76",
                labelColor="#615d76",
            )
        )
        event = st.altair_chart(
            chart,
            theme=None,
            width="stretch",
            on_select="rerun",
            key=f"scatter-{rev}-{x}-{y}",
            selection_mode="picked",
        )
        picked = event.selection.get("picked", [])
        name = picked[0].get("compound") if isinstance(picked, list) and picked else None
        row = next((r for r in rows if r["identifier"] == name), rows[0])
        html(
            f'<div class="legend"><span style="color:{TEAL}">● Unflagged</span>'
            f'<span style="color:{GOLD}">◆ Flagged</span><span>Select a point</span></div>'
        )
    with right, st.container(key="spotlight"):
        heading(
            "Selected compound" if name else "Highest score",
            "Flagged" if row["alerts"] else "Unflagged",
            "warn" if row["alerts"] else "",
        )
        identity(row)
        st.caption("The triage score reflects preferences. It does not measure activity or safety.")
    with st.container(key="table"):
        heading("Ranked shortlist", f"{len(rows):,} compounds")
        table(rows, f"ranks-{rev}", selectable=False)
    with st.container(key="distribution"):
        heading("Property distribution")
        prop = st.selectbox(
            "Property", keys, format_func=DESCRIPTORS.get, index=2, label_visibility="collapsed"
        )
        hist = (
            alt.Chart(pd.DataFrame({"value": [r["descriptors"][prop] for r in rows]}))
            .mark_bar(color=VIOLET, cornerRadiusTopLeft=3, cornerRadiusTopRight=3)
            .encode(
                x=alt.X("value:Q", bin=alt.Bin(maxbins=22), title=DESCRIPTORS[prop]),
                y=alt.Y("count():Q", title="Compounds"),
                tooltip=["count():Q"],
            )
            .properties(height=160)
        )
        st.altair_chart(hist, width="stretch")


def compounds(run: Run, rev: int) -> None:
    if not run.kept:
        st.info("Open Quality checks to inspect the invalid entries.")
        return
    with st.container(key="table"):
        heading("Compound explorer", f"{len(run.kept)} retained", "violet")
        left, right = st.columns([1.5, 1])
        query = left.text_input(
            "Search compounds", placeholder="ID, SMILES or InChIKey", key=f"query-{rev}"
        )
        flag = right.selectbox(
            "Structural alerts", ["All", "Flagged", "Unflagged"], key=f"filter-{rev}"
        )
        reps = st.checkbox(
            "Cluster representatives only",
            disabled=not run.config["cluster"],
            key=f"representatives-{rev}",
        )
        rows = select_rows(run.rows, query, flag, reps)
        if not rows:
            st.info("No matching compounds. Try widening the filters.")
            return
        st.caption(
            f"{len(rows):,} matches · Select a row to inspect the structure and score below."
        )
        scope = hashlib.sha256(json.dumps([query, flag, reps]).encode()).hexdigest()[:16]
        row = table(rows, f"explore-{rev}-{scope}")
        st.download_button(
            "Download matches", export_csv(rows), "matches.csv", "text/csv", on_click="ignore"
        )
    with st.container(key="detail"):
        structure, info = st.columns([1, 1.25], gap="large")
        with structure:
            identity(row)
            st.caption("Standardized SMILES")
            st.code(row["standard_smiles"], language=None, wrap_lines=True)
            st.caption("InChIKey")
            st.code(row["inchikey"] or "Unavailable", language=None, wrap_lines=True)
        with info:
            heading("Score breakdown")
            weights = run.config["score_weights"]
            markup = ""
            for key, value in row["score_breakdown"].items():
                label = key.replace("_", " ").capitalize()
                markup += (
                    f'<div class="breakdown"><span>{escape(label)} · {weights[key]:g}×</span>'
                    f'<div class="track"><i style="width:{100 * value:.2f}%"></i></div>'
                    f"<b>{value:.3f}</b></div>"
                )
            html(markup)
            st.caption(
                "Weighted geometric mean. Low component values can strongly reduce the score. "
                "Property rules are displayed separately."
            )
            heading("Rule checks")
            if not row["rules"]:
                st.caption("No property rules selected.")
            for rule in row["rules"]:
                verdict = "Pass" if rule["passed"] else "Review"
                html(
                    f"<b>{escape(rule['name'].title())}</b> · {verdict} "
                    f"<small>{escape(' · '.join(rule['violations']))}</small>"
                )
            heading("Structural alerts", str(len(row["alerts"])), "warn" if row["alerts"] else "")
            if not row["alerts"]:
                st.caption("No matches in the selected catalogs.")
            for alert in row["alerts"]:
                html(f"<b>{escape(str(alert['catalog']))}</b> · {escape(str(alert['name']))}")
            st.caption(
                "A match warrants review. It does not establish assay interference or toxicity."
            )
        with st.expander("Full record"):
            st.json(row)


def quality(run: Run) -> None:
    c = run.counts
    stats(
        [
            ("Submitted", c["submitted"], VIOLET),
            ("Parsed", c["parsed"], TEAL),
            ("Duplicates", c["duplicates_removed"], GOLD),
            ("Invalid", c["parse_failed"], CORAL),
        ]
    )
    with st.container(key="audit"):
        heading("Library audit")
        st.caption(
            "Records are shown in input order. The first occurrence of a standardized structure "
            "is kept when deduplication is enabled. Alerts are reported for review."
        )
        view = st.radio(
            "Show", ["Findings", "Duplicates", "Invalid", "Flagged", "All"], horizontal=True
        )
        rows = []
        for r in sorted(run.rows, key=lambda x: x["input_order"]):
            state = status(r)
            note = issues(r)
            if not {
                "Findings": bool(note) or state != "Retained",
                "Duplicates": state == "Duplicate",
                "Invalid": state == "Invalid",
                "Flagged": bool(r["alerts"]),
                "All": True,
            }[view]:
                continue
            rows.append(
                {
                    "Row": r["input_order"],
                    "Compound": r["identifier"],
                    "Status": state,
                    "Finding": note,
                    "Input SMILES": r["input_smiles"],
                }
            )
        if rows:
            st.dataframe(pd.DataFrame(rows), hide_index=True, width="stretch")
        else:
            st.info("No records in this category.")
        st.download_button(
            "Download full audit",
            export_csv(sorted(run.rows, key=lambda r: r["input_order"])),
            "sorbent-audit.csv",
            "text/csv",
            on_click="ignore",
        )


def downloads(run: Run, rev: int) -> None:
    with st.container(key="downloads"):
        heading("Build a shortlist")
        st.caption(
            "Export controls apply to all retained compounds. Use Download matches in Compounds "
            "to save a filtered search."
        )
        if run.kept:
            reps = st.checkbox(
                "One representative per cluster",
                disabled=not run.config["cluster"],
                key=f"reps-{rev}",
            )
            population = select_rows(run.rows, representatives=reps)
            limit = st.number_input(
                "Keep the top ranked compounds",
                min_value=1,
                max_value=len(population),
                value=len(population),
                key=f"limit-{rev}-{reps}",
            )
            rows = population[:limit]
            st.caption(f"{len(rows):,} structures · descending Sorbent score")
            csv_col, sdf_col = st.columns(2)
            csv_col.download_button(
                "Download CSV",
                export_csv(rows),
                "sorbent-shortlist.csv",
                "text/csv",
                type="primary",
                width="stretch",
                on_click="ignore",
            )
            signature = (rev, reps, limit)
            with sdf_col:
                if st.session_state.get("sdf", (None,))[0] != signature:
                    if st.button("Prepare 2D SDF", width="stretch"):
                        try:
                            with st.spinner("Drawing structures…"):
                                st.session_state.sdf = (signature, export_sdf(rows))
                        except (ValueError, RuntimeError) as err:
                            st.error(str(err))
                        else:
                            st.rerun()
                else:
                    st.download_button(
                        "Download SDF",
                        st.session_state.sdf[1],
                        "sorbent-shortlist.sdf",
                        "chemical/x-mdl-sdfile",
                        width="stretch",
                        on_click="ignore",
                    )
        else:
            st.info("No retained compounds. The full report includes the input errors.")
        st.divider()
        heading("Full analysis")
        st.caption("Includes inputs, exclusions, score components, settings and engine versions.")
        st.download_button(
            "Download JSON report",
            json.dumps(asdict(run), indent=2, ensure_ascii=False),
            "sorbent-run.json",
            "application/json",
            on_click="ignore",
        )
        with st.expander("Analysis settings"):
            st.json(run.config)


if "run" not in st.session_state:
    replace_run("Example library", example(), **DEFAULTS)

current = st.session_state.run
page = sidebar(current)
html(
    f'<div class="heading"><div><div class="eyebrow">Sorbent &nbsp; / &nbsp; Compound triage</div>'
    f'<h1>{escape(page)}</h1></div><span class="pill">● {escape(current.name[:45])}</span></div>'
)
if page == "Overview":
    overview(current, st.session_state.revision)
elif page == "Compounds":
    compounds(current, st.session_state.revision)
elif page == "Quality checks":
    quality(current)
else:
    downloads(current, st.session_state.revision)
