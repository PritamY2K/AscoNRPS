"""
AscoNRPS dedicated evolutionary evidence explorer.
"""

import pandas as pd
import streamlit as st

from evolutionary_query_v1 import (
    FILTER_FIELDS,
    filter_options,
    count_evolutionary_records,
    search_evolutionary_records,
    retrieve_evolutionary_detail,
    retrieve_occurrence_context,
    retrieve_tree_c_source,
    retrieve_three_tree_source
)

from evolutionary_placement_view_v1 import (
    build_placement_figure
)

from evolutionary_analytics_v1 import (
    ANALYTICAL_FIELDS,
    display_category,
    classification_distribution,
    taxonomic_distribution,
    build_classification_figure,
    build_taxonomic_figure
)


def csv_download(label, data, filename, key):

    st.download_button(
        label,
        data=data.to_csv(index=False).encode("utf-8"),
        file_name=filename,
        mime="text/csv",
        key=key
    )


def render_record(query, identifier):

    detail = retrieve_evolutionary_detail(
        query, identifier
    )

    if detail.empty:

        st.warning(
            "Evolutionary evidence record not found."
        )
        return

    record = detail.iloc[0]

    st.markdown(
        f"### {identifier}"
    )

    cols = st.columns(4)

    fields = [
        (
            "Historical label",
            "best_historical_label"
        ),
        (
            "Provisional subfamily",
            "provisional_subfamily"
        ),
        (
            "Conservative candidate",
            "conservative_database_candidate"
        ),
        (
            "Release evidence tier",
            "release_evidence_tier"
        )
    ]

    for col, (label, field) in zip(cols, fields):

        col.metric(
            label,
            display_category(record[field])
        )

    st.info(
        "Final evolutionary label approved: "
        + str(record["final_label_approved"])
    )

    tabs = st.tabs([
        "Phylogenetic placement",
        "Classification evidence",
        "Original occurrences",
        "Source evidence"
    ])

    with tabs[0]:

        fig, placement = build_placement_figure(
            record
        )

        st.plotly_chart(
            fig,
            key="evo_placement_chart"
        )

        st.dataframe(
            placement,
            hide_index=True
        )

        if (
            placement["numerical_status"]
            == "UPPER_BOUND_DISPLAY_NORMALIZED"
        ).any():

            st.warning(
                "A minute upper-bound LWR deviation "
                "was normalized for numerical display "
                "using tolerance 1e-9. "
                "The stored score remains unchanged."
            )

        st.caption(
            "Missing scores are not represented as "
            "zero. Internal placement LWR is not "
            "experimental evidence of biochemical "
            "function."
        )

        csv_download(
            "Download placement evidence CSV",
            placement,
            identifier + "_placement.csv",
            "evo_download_placement"
        )

    with tabs[1]:

        evidence = detail.T.reset_index()

        evidence.columns = [
            "Evidence field",
            "Stored value"
        ]

        evidence["Stored value"] = (
            evidence["Stored value"]
            .map(display_category)
        )

        st.dataframe(
            evidence,
            hide_index=True
        )

        csv_download(
            "Download classification evidence CSV",
            detail,
            identifier + "_classification.csv",
            "evo_download_classification"
        )

    with tabs[2]:

        occurrences = retrieve_occurrence_context(
            query,
            identifier
        )

        cols = st.columns(3)

        cols[0].metric(
            "Original occurrences",
            len(occurrences)
        )

        cols[1].metric(
            "Distinct parent proteins",
            occurrences["protein_key"].nunique()
        )

        cols[2].metric(
            "Distinct species labels",
            occurrences["species"].nunique()
        )

        st.dataframe(
            occurrences,
            hide_index=True
        )

        csv_download(
            "Download occurrence evidence CSV",
            occurrences,
            identifier + "_occurrences.csv",
            "evo_download_occurrences"
        )

    with tabs[3]:

        tree_c = retrieve_tree_c_source(
            query, identifier
        )

        three_tree = retrieve_three_tree_source(
            query, identifier
        )

        st.markdown("#### Tree C evidence")

        if tree_c.empty:

            st.info(
                "No Tree C source record available."
            )

        else:

            st.dataframe(
                tree_c,
                hide_index=True
            )

            csv_download(
                "Download Tree C source CSV",
                tree_c,
                identifier + "_tree_c.csv",
                "evo_download_tree_c"
            )

        st.markdown(
            "#### Three-tree integration evidence"
        )

        if three_tree.empty:

            st.info(
                "No three-tree source record available."
            )

        else:

            st.dataframe(
                three_tree,
                hide_index=True
            )

            csv_download(
                "Download three-tree source CSV",
                three_tree,
                identifier + "_three_tree.csv",
                "evo_download_three_tree"
            )

            if tree_c.empty:

                st.warning(
                    "Three-tree integration evidence "
                    "exists, but a Tree C source "
                    "record is unavailable."
                )


def render_search(query):

    st.subheader("Evolutionary evidence search")

    def reset_search():

        for key in (
            "evo_request",
            "evo_page",
            "evo_selected"
        ):

            st.session_state.pop(key, None)

    mode = st.radio(
        "Evolutionary search mode",
        [
            "Exact nonredundant identifier",
            "Browse and filter"
        ],
        horizontal=True,
        key="evo_search_mode",
        on_change=reset_search
    )

    if mode == "Exact nonredundant identifier":

        def load_example():

            reset_search()

            st.session_state["evo_lookup"] = (
                "ASC_NR_A_0000025"
            )

            st.session_state["evo_request"] = {
                "identifier": "ASC_NR_A_0000025",
                "filters": {}
            }

        st.button(
            "Load example evolutionary record",
            on_click=load_example,
            key="evo_example"
        )

        with st.form("evo_exact_form"):

            term = st.text_input(
                "Nonredundant A-domain identifier",
                placeholder="ASC_NR_A_0000025",
                max_chars=200,
                key="evo_lookup"
            )

            submitted = st.form_submit_button(
                "Submit evolutionary search",
                type="primary"
            )

        if submitted:

            reset_search()

            term = term.strip()

            if not term.startswith("ASC_NR_A_"):

                st.warning(
                    "Enter a nonredundant identifier "
                    "beginning with ASC_NR_A_."
                )
                return

            st.session_state["evo_request"] = {
                "identifier": term,
                "filters": {}
            }

    else:

        with st.form("evo_filter_form"):

            filters = {}
            cols = st.columns(2)

            for index, field in enumerate(
                FILTER_FIELDS
            ):

                available = filter_options(
                    query, field
                )

                values = [
                    None if pd.isna(v) else v
                    for v in available[
                        "category"
                    ].tolist()
                ]

                options = list(
                    range(len(values) + 1)
                )

                def format_option(i, values=values):

                    if i == 0:
                        return "All categories"

                    return display_category(
                        values[i - 1]
                    )

                with cols[index % 2]:

                    choice = st.selectbox(
                        field.replace("_", " ").title(),
                        options,
                        format_func=format_option,
                        key="evo_filter_" + field
                    )

                if choice != 0:

                    filters[field] = (
                        values[choice - 1]
                    )

            submitted = st.form_submit_button(
                "Apply evolutionary filters",
                type="primary"
            )

        if submitted:

            reset_search()

            st.session_state["evo_request"] = {
                "identifier": None,
                "filters": filters
            }

    request = st.session_state.get(
        "evo_request"
    )

    if request is None:
        return

    total = count_evolutionary_records(
        query,
        **request
    )

    if total == 0:

        st.warning(
            "No matching evolutionary records found."
        )
        return

    page_size = 50

    page = st.session_state.get(
        "evo_page", 0
    )

    st.success(
        f"{total:,} matching nonredundant sequences"
    )

    st.caption(
        f"Applied filters: {request['filters']} | "
        f"Identifier: {request['identifier']}"
    )

    def previous_page():

        st.session_state["evo_page"] = max(
            0, page - 1
        )

        st.session_state.pop(
            "evo_selected", None
        )

    def next_page():

        st.session_state["evo_page"] = page + 1

        st.session_state.pop(
            "evo_selected", None
        )

    cols = st.columns(3)

    cols[0].button(
        "Previous page",
        disabled=page == 0,
        on_click=previous_page,
        key="evo_previous_page"
    )

    cols[1].caption(
        f"Page {page + 1} of "
        f"{(total + page_size - 1)//page_size}"
    )

    cols[2].button(
        "Next page",
        disabled=(page + 1)*page_size >= total,
        on_click=next_page,
        key="evo_next_page"
    )

    results = search_evolutionary_records(
        query,
        **request,
        limit=page_size,
        offset=page*page_size
    )

    st.dataframe(
        results,
        hide_index=True
    )

    csv_download(
        "Download displayed results page CSV",
        results,
        "AscoNRPS_evolutionary_results_page.csv",
        "evo_download_page"
    )

    identifier = st.selectbox(
        "Select evolutionary record",
        results["nonredundant_a_id"].tolist(),
        key="evo_selected"
    )

    render_record(query, identifier)


def render_analytics(query):

    st.subheader(
        "Comparative evolutionary analytics"
    )

    field = st.selectbox(
        "Evidence category",
        ANALYTICAL_FIELDS,
        index=1,
        format_func=lambda x:
            x.replace("_", " ").title(),
        key="evo_analytics_field"
    )

    population = st.radio(
        "Population definition",
        ["sequence", "occurrence"],
        format_func=lambda x: (
            "Nonredundant sequences"
            if x == "sequence"
            else "Original domain occurrences"
        ),
        horizontal=True,
        key="evo_population"
    )

    distribution = classification_distribution(
        query,
        field,
        population
    )

    st.plotly_chart(
        build_classification_figure(
            distribution,
            field
        ),
        key="evo_distribution_chart"
    )

    st.dataframe(
        distribution,
        hide_index=True
    )

    csv_download(
        "Download classification distribution CSV",
        distribution,
        "AscoNRPS_classification_distribution.csv",
        "evo_download_distribution"
    )

    st.divider()

    rank = st.radio(
        "Taxonomic rank",
        ["class", "species"],
        horizontal=True,
        key="evo_taxonomic_rank"
    )

    if population == "sequence":

        st.info(
            "Taxonomic sequence counts are distinct "
            "within each taxon. The same sequence "
            "may occur in multiple taxa."
        )

    data = taxonomic_distribution(
        query,
        field,
        rank=rank,
        population=population
    )

    max_taxa = int(
        data["taxon_display"].nunique()
    )

    top_n = st.number_input(
        "Number of taxa to display",
        min_value=1,
        max_value=min(max_taxa, 100),
        value=min(max_taxa, 12),
        step=1,
        key="evo_top_taxa"
    )

    metric = st.radio(
        "Graph representation",
        [
            "Within-taxon percentage",
            "Record counts"
        ],
        horizontal=True,
        key="evo_taxonomic_metric"
    )

    fig, plotted = build_taxonomic_figure(
        data,
        field,
        top_n=int(top_n),
        percentage=(
            metric == "Within-taxon percentage"
        )
    )

    st.plotly_chart(
        fig,
        key="evo_taxonomic_chart"
    )

    st.caption(
        f"Showing {plotted['taxon_display'].nunique()} "
        f"of {max_taxa} represented taxa, "
        "selected by population size."
    )

    st.dataframe(
        data,
        hide_index=True
    )

    csv_download(
        "Download complete taxonomic distribution CSV",
        data,
        "AscoNRPS_taxonomic_distribution.csv",
        "evo_download_taxonomy"
    )

    st.caption(
        "These are descriptive catalogue "
        "distributions, not sampling-normalized "
        "estimates of evolutionary enrichment."
    )


def render_evolutionary_explorer(query):

    st.subheader(
        "Explore NRPS evolutionary evidence"
    )

    cols = st.columns(4)

    metrics = [
        (
            "Nonredundant sequences",
            "nonredundant_evolutionary_search"
        ),
        (
            "Original occurrences",
            "domain_evolutionary_search"
        ),
        (
            "Tree C source records",
            "tree_c_placement_evidence"
        ),
        (
            "Three-tree evidence records",
            "three_tree_evolutionary_evidence"
        )
    ]

    for col, (label, table) in zip(
        cols, metrics
    ):

        count = query(
            f'SELECT COUNT(*) AS n FROM "{table}"',
            ()
        ).iloc[0, 0]

        col.metric(label, f"{int(count):,}")

    section = st.radio(
        "Evolutionary research tools",
        [
            "Search evidence",
            "Comparative analytics"
        ],
        horizontal=True,
        key="evo_research_tools"
    )

    if section == "Search evidence":

        render_search(query)

    else:

        render_analytics(query)

    st.divider()

    st.caption(
        "Historical and provisional evolutionary "
        "assignments must not be interpreted as "
        "experimentally confirmed function."
    )
