from pathlib import Path
from contextlib import closing
import os
import sqlite3
import pandas as pd
import streamlit as st

from asconrps_release_config import PORTABLE_DB as DB

st.set_page_config(
    page_title="AscoNRPS v1.0",
    page_icon="🔬",
    initial_sidebar_state="expanded",
    layout="wide"
)

def query(sql, parameters=()):
    with closing(sqlite3.connect(
        DB.as_uri() + "?mode=ro&immutable=1",
        uri=True
    )) as con:
        con.execute("PRAGMA query_only=ON")
        return pd.read_sql_query(sql, con, params=parameters)

if not DB.is_file():
    st.error("AscoNRPS database not found.")
    st.stop()

for suffix in ("-wal", "-shm", "-journal"):
    if Path(str(DB) + suffix).exists():
        st.error("Unexpected SQLite sidecar detected.")
        st.stop()


st.html("""
<style>
.block-container {
    max-width: 1250px;
    padding-top: 2rem;
    padding-bottom: 3rem;
}

[data-testid="stSidebar"] {
    background-color: #EAE6DA;
}

[data-testid="stSidebar"] [data-testid="stMetricValue"] {
    color: #394B36;
    font-size: 1.55rem;
    font-weight: 650;
}

[data-testid="stSidebar"] [data-testid="stMetricLabel"] {
    color: #52634A;
}

[data-testid="stSidebar"] [data-testid="stMetricLabel"] p {
    font-size: 0.78rem;
    white-space: normal;
}

.asco-header {
    background: linear-gradient(
        110deg, #30243E 0%, #493650 100%
    );
    padding: 32px 38px;
    border-radius: 12px;
    border-bottom: 5px solid #B6D09A;
    margin-bottom: 20px;
}

.asco-brand {
    display: flex;
    align-items: center;
    gap: 14px;
}

.asco-monogram {
    display: grid;
    place-items: center;
    background: #B6D09A;
    color: #30243E;
    border-radius: 10px;
    width: 52px;
    height: 52px;
    font-family: Georgia, serif;
    font-size: 26px;
    font-weight: bold;
}

.asco-wordmark {
    color: #FAF8F2;
    font-family: Georgia, serif;
    font-size: 34px;
    font-weight: bold;
    letter-spacing: 0.5px;
}

.asco-version {
    color: #D8CFE0;
    font-size: 13px;
}

.asco-header h1 {
    font-family: Georgia, serif !important;
    font-size: clamp(26px, 3vw, 40px);
    color: #FAF8F2 !important;
    margin-top: 28px;
    margin-bottom: 10px;
    line-height: 1.18;
}

.asco-header p {
    color: #E4DDE6;
    font-size: 15px;
    max-width: 700px;
    margin-bottom: 0;
}

.stButton button {
    border-radius: 7px;
    font-weight: 600;
}

[data-testid="stMetric"] {
    border-bottom: 1px solid #D4D0C3;
    padding: 8px 0;
}

h2, h3 {
    letter-spacing: -0.3px;
}

@media (max-width: 650px) {
    .asco-header {
        padding: 24px;
    }
}
</style>

<div class="asco-header">
    <div class="asco-brand">
        <div class="asco-monogram">As</div>
        <div>
            <div class="asco-wordmark">AscoNRPS</div>
            <div class="asco-version">
                Fungal NRPS Database · Version 1.0
            </div>
        </div>
    </div>

    <h1>Explore fungal nonribosomal peptide synthetases</h1>

    <p>
        Search Ascomycota protein sequences, domain
        architectures and computational evidence.
    </p>
</div>
""")

st.caption(
    "Public scientific release · "
    "Read-only computational evidence database"
)


metrics = [
    ("Species", "species"),
    ("Assemblies", "assembly"),
    ("Genes", "gene"),
    ("Proteins", "protein"),
    ("Core domains", "refined_core_domain"),
    ("A-domain occurrences", "domain_occurrence"),
    ("Nonredundant A-domains", "nonredundant_domain"),
    ("Putative A-PCP units", "refined_a_pcp_unit")
]

@st.cache_data(show_spinner=False)
def catalogue_counts(database_path):
    return [
        (label, int(query(
            f"SELECT COUNT(*) AS n FROM {table}"
        ).iloc[0, 0]))
        for label, table in metrics
    ]

counts = catalogue_counts(str(DB))

with st.sidebar:
    st.markdown("## Catalogue coverage")

    for offset in range(0, 8, 2):
        cols = st.columns(2)

        for col, (label, count) in zip(
            cols, counts[offset:offset+2]
        ):
            col.metric(label, f"{count:,}")

    st.divider()

    st.caption(
        "Reference release v1.0.1. "
        "A-PCP units are putative computational pairings."
    )


from a_domain_explorer_v1_R1 import render_a_domain_explorer

research_section = st.radio(
    "Research section",
    ['Protein catalogue', 'A-domain explorer', 'Evolutionary evidence explorer', 'Phylogenetic explorer', 'Functional evidence explorer', 'Integrated evidence explorer'],
    horizontal=True,
    key="research_section"
)


# Step 18-E5-R1-D4-C4
# Integrated read-only phylogenetic explorer.



# Clear prepared integrated ZIP packages when
# leaving the integrated evidence section.

if research_section != "Integrated evidence explorer":

    st.session_state.pop(

        "integrated_fe_download_v1_prepared_package",

        None

    )


# Functional evidence research section.

if research_section == "Functional evidence explorer":

    from functional_evidence_explorer_v1 import (
        render_functional_explorer
    )

    from functional_analytics_interface_v1 import (
        render_functional_analytics
    )

    functional_mode = st.radio(

        "Functional research mode",

        [

            "Functional evidence search",

            "Comparative functional analytics"

        ],

        horizontal=True,

        key="asconrps_main_functional_mode_v1"

    )

    if functional_mode == "Functional evidence search":

        render_functional_explorer()

    else:

        render_functional_analytics()

    st.divider()

    st.caption(

        "Public scientific release. "
        "Functional evidence remains provisional. "
        "Scientific dataset published at https://doi.org/10.5281/zenodo.25678462. Reuse is subject to applicable licenses and attribution."

    )

    st.stop()


# Integrated functional-evolutionary research section.

if research_section == "Integrated evidence explorer":

    from functional_evolutionary_interface_v1_R2 import (
        render_integrated_evidence_explorer
    )

    render_integrated_evidence_explorer()

    st.stop()


if research_section == "Phylogenetic explorer":

    from phylogenetic_explorer_main_v1_R2 import (
        render_phylogenetic_explorer
    )

    render_phylogenetic_explorer()

    st.stop()


if research_section == "Evolutionary evidence explorer":

    from evolutionary_explorer_v1 import (
        render_evolutionary_explorer
    )

    render_evolutionary_explorer(query)

    st.caption(
        "Public scientific release. "
        "Scientific dataset published at https://doi.org/10.5281/zenodo.25678462. Reuse is subject to applicable licenses and attribution."
    )

    st.stop()


if research_section == "A-domain explorer":

    render_a_domain_explorer(query)

    st.divider()

    st.caption(
        "AscoNRPS: provisional computational evidence."
    )

    st.caption(
        "Public scientific release. "
        "Scientific dataset published at https://doi.org/10.5281/zenodo.25678462. Reuse is subject to applicable licenses and attribution."
    )

    st.stop()

st.subheader("Explore the protein catalogue")

mode = st.radio(
    "Search mode",
    ["Exact identifier search", "Browse and filter"],
    horizontal=True
)

result = None

def load_example():
    st.session_state["protein_lookup"] = "XP_003715667.1"

if mode == "Exact identifier search":

    with st.container(border=True):

        term = st.text_input(
            "Protein accession or AscoNRPS identifier",
            placeholder="Example: XP_003715667.1",
            key="protein_lookup",
            max_chars=200
        ).strip()

        def submit_protein_search():

            st.session_state["asconrps_submitted_term"] = (
                st.session_state.get(
                    "protein_lookup",
                    ""
                ).strip()
            )


        def submit_example_record():

            example = "XP_003715667.1"

            st.session_state["protein_lookup"] = example

            st.session_state[
                "asconrps_submitted_term"
            ] = example


        search_col, example_col = st.columns([1, 3])

        with search_col:

            st.button(
                "Submit search",
                type="primary",
                on_click=submit_protein_search,
                key="submit_protein_search"
            )

        with example_col:

            st.button(
                "Load example record",
                type="secondary",
                on_click=submit_example_record,
                key="submit_example_record"
            )

        submitted = st.session_state.get(
            "asconrps_submitted_term",
            ""
        )

        current = st.session_state.get(
            "protein_lookup",
            ""
        ).strip()

        if submitted and current != submitted:

            st.caption(
                "Search text changed. Click Submit search "
                "to retrieve the new identifier."
            )

        st.caption(
            "Enter an NCBI protein accession, "
            "AscoNRPS protein key or gene ID."
        )

    term = st.session_state.get(
        "asconrps_submitted_term",
        ""
    ).strip()

    if term:

        result = query(
            """
            SELECT protein_key, gene_id,
                   protein_accession, protein_length_aa,
                   preliminary_enzyme_class,
                   refined_architecture
            FROM protein
            WHERE protein_key = ?
               OR protein_accession = ?
               OR gene_id = ?
            ORDER BY protein_key
            """,
            (term, term, term)
        )

else:

    @st.cache_data(show_spinner=False)
    def filter_options(database_path):

        classes = query(
            'SELECT DISTINCT "class" '
            'FROM parent_architecture_evidence '
            'WHERE "class" IS NOT NULL ORDER BY "class"'
        ).iloc[:, 0].tolist()

        species = query(
            "SELECT DISTINCT species "
            "FROM parent_architecture_evidence "
            "WHERE species IS NOT NULL ORDER BY species"
        ).iloc[:, 0].tolist()

        enzymes = query(
            "SELECT DISTINCT preliminary_enzyme_class "
            "FROM protein "
            "WHERE preliminary_enzyme_class IS NOT NULL "
            "ORDER BY preliminary_enzyme_class"
        ).iloc[:, 0].tolist()

        architectures = query(
            "SELECT DISTINCT refined_architecture "
            "FROM protein "
            "WHERE refined_architecture IS NOT NULL "
            "ORDER BY refined_architecture"
        ).iloc[:, 0].tolist()

        max_length = int(query(
            "SELECT MAX(protein_length_aa) FROM protein"
        ).iloc[0, 0])

        return (
            classes, species, enzymes,
            architectures, max_length
        )

    classes, species, enzymes, architectures, max_aa = (
        filter_options(str(DB))
    )

    with st.container(border=True):

        c1, c2 = st.columns(2)

        fungal_class = c1.selectbox(
            "Fungal class",
            [None] + classes,
            format_func=lambda x: x if x is not None
            else "All classes",
            key="filter_class"
        )

        organism = c2.selectbox(
            "Species",
            [None] + species,
            format_func=lambda x: x if x is not None
            else "All species",
            key="filter_species"
        )

        c3, c4 = st.columns(2)

        enzyme = c3.selectbox(
            "Preliminary enzyme class",
            [None] + enzymes,
            format_func=lambda x: x if x is not None
            else "All enzyme classes",
            key="filter_enzyme"
        )

        architecture = c4.selectbox(
            "Refined architecture",
            [None] + architectures,
            format_func=lambda x: x if x is not None
            else "All architectures",
            key="filter_architecture"
        )

        c5, c6 = st.columns(2)

        min_aa = c5.number_input(
            "Minimum protein length (aa)",
            min_value=0,
            max_value=max_aa,
            value=0
        )

        upper_aa = c6.number_input(
            "Maximum protein length (aa)",
            min_value=0,
            max_value=max_aa,
            value=max_aa
        )

    if min_aa > upper_aa:

        st.warning(
            "Minimum protein length cannot exceed maximum."
        )

    else:

        conditions = [
            "p.protein_length_aa BETWEEN ? AND ?"
        ]

        parameters = [int(min_aa), int(upper_aa)]

        filters = [
            ('a."class"', fungal_class),
            ("a.species", organism),
            ("p.preliminary_enzyme_class", enzyme),
            ("p.refined_architecture", architecture)
        ]

        for column, value in filters:

            if value is not None:
                conditions.append(f"{column} = ?")
                parameters.append(value)

        where = " AND ".join(conditions)

        from_sql = """
            FROM protein p
            JOIN parent_architecture_evidence a
            ON p.protein_key = a.protein_key
        """

        total = int(query(
            "SELECT COUNT(*) " + from_sql +
            " WHERE " + where,
            tuple(parameters)
        ).iloc[0, 0])

        page_size = 50
        pages = max(1, (total + page_size - 1) // page_size)

        page = st.selectbox(
            "Results page",
            list(range(1, pages + 1))
        )

        offset = (page - 1) * page_size

        if total:
            st.caption(
                f"{offset + 1:,}–"
                f"{min(offset + page_size, total):,} "
                f"of {total:,} matching protein records"
            )

        result = query(
            """
            SELECT p.protein_key,
                   p.gene_id,
                   p.protein_accession,
                   a.species,
                   a."class" AS fungal_class,
                   p.protein_length_aa,
                   p.preliminary_enzyme_class,
                   p.refined_architecture
            """ + from_sql +
            " WHERE " + where +
            " ORDER BY p.protein_key LIMIT ? OFFSET ?",
            tuple(parameters + [page_size, offset])
        )

if result is not None:

    if result.empty:
        st.warning("No matching protein records found.")

    else:
        st.success(
            f"{len(result)} protein record(s) displayed"
        )

        st.dataframe(result, hide_index=True)

        key = st.selectbox(
            "Select protein",
            result["protein_key"].tolist()
        )

        tabs = st.tabs([
            "Architecture",
            "Core Domains",
            "Putative A-PCP Units"
        ])

        with tabs[0]:
            from architecture_comparison_panel_v1 import render_comparative_panel

            render_comparative_panel(
                query,
                key
            )

            st.markdown("#### Architecture reconciliation records")

            st.dataframe(query(
                """
                SELECT *
                FROM protein_architecture_search
                WHERE protein_key = ?
                """, (key,)
            ), hide_index=True)

        with tabs[1]:
            from architecture_view_v1 import build_architecture_figure

            st.markdown("#### Interactive domain architecture")

            protein_info = query(
                """
                SELECT protein_length_aa
                FROM protein
                WHERE protein_key = ?
                """,
                (key,)
            )

            visual_domains = query(
                """
                SELECT *
                FROM protein_core_domain_search
                WHERE protein_key = ?
                ORDER BY start, end, domain_id
                """,
                (key,)
            )

            if protein_info.empty:

                st.error("Parent protein record not found.")

            elif visual_domains.empty:

                st.info("No refined core-domain evidence available.")

            else:

                protein_length = int(
                    protein_info.iloc[0]["protein_length_aa"]
                )

                try:

                    architecture_figure = build_architecture_figure(
                        visual_domains.to_dict("records"),
                        protein_length
                    )

                    st.plotly_chart(
                        architecture_figure,
                        theme=None,
                        key="interactive_protein_architecture",
                        config={
                            "displaylogo": False,
                            "scrollZoom": True
                        }
                    )

                    st.caption(
                        f"Parent protein: {protein_length:,} aa | "
                        f"Refined core domains: {len(visual_domains):,} | "
                        "Coordinates: one-based inclusive."
                    )

                    st.caption(
                        "Hover over domains for coordinates, supporting "
                        "profiles and review flags. "
                        "Use the toolbar to zoom, reset or save the diagram."
                    )

                except ValueError as exc:

                    st.error(
                        "Domain visualization integrity check failed: "
                        + str(exc)
                    )

            st.markdown("#### Core-domain evidence table")

            st.dataframe(query(
                """
                SELECT *
                FROM protein_core_domain_search
                WHERE protein_key = ?
                ORDER BY start
                """, (key,)
            ), hide_index=True)

        with tabs[2]:
            from putative_unit_panel_v1 import render_putative_unit_panel

            render_putative_unit_panel(
                query,
                key
            )

            st.markdown("#### Complete putative A-PCP evidence records")

            st.dataframe(query(
                """
                SELECT *
                FROM protein_putative_unit_search
                WHERE protein_key = ?
                """, (key,)
            ), hide_index=True)

st.divider()

st.caption(
    "AscoNRPS contains provisional computational "
    "evidence. Putative A-PCP units are not "
    "experimentally validated biosynthetic modules."
)

st.caption(
    "Public scientific release. "
    "Scientific dataset published at https://doi.org/10.5281/zenodo.25678462. Reuse is subject to applicable licenses and attribution."
)
