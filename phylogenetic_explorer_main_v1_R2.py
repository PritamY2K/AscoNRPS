"""Integrated AscoNRPS phylogenetic explorer."""

import pandas as pd

import streamlit as st

from phylogenetic_identifier_interface_v1 import (
    render_identifier_search
)

from phylogenetic_download_interface_v1 import (
    render_scientific_downloads
)

from phylogenetic_tree_geometry_v1 import (
    verify_databases
)

from phylogenetic_query_visualization_v1_R1 import (
    make_query_figure,
    placement_table
)

@st.cache_resource
def verify_sources():

    verify_databases()

    return True


def render_phylogenetic_explorer():

    verify_sources()

    st.header("Phylogenetic explorer")

    st.caption(
        "Public scientific release · "
        "Read-only computational evidence"
    )


    query_id = render_identifier_search()

    if query_id is None:

        return

    c1, c2, c3 = st.columns(3)

    with c1:

        tree_id = st.selectbox(
            "Reference phylogeny",
            ["Tree_A", "Tree_B", "Tree_C"]
        )

    with c2:

        layout = st.radio(
            "Tree layout",
            ["Circular", "Rectangular"],
            horizontal=True
        )

    with c3:

        limit = st.selectbox(
            "Display limit",
            [
                "Top 1",
                "Top 5",
                "Top 10",
                "Top 20",
                "All"
            ],
            index=1
        )

    top_n = {
        "Top 1": 1,
        "Top 5": 5,
        "Top 10": 10,
        "Top 20": 20,
        "All": None
    }[limit]

    minimum_lwr = st.slider(
        "Minimum individual placement LWR",
        0.0,
        1.0,
        0.0,
        step=0.001,
        format="%.3f"
    )

    c1, c2 = st.columns(2)

    with c1:

        show_labels = st.checkbox(
            "Show reference tip labels",
            value=False
        )

    with c2:

        include_zero = (
            st.checkbox(
                "Include zero-weight placements",
                value=False
            )
            if top_n is None
            else False
        )

    if not query_id:

        st.info(
            "Enter a nonredundant A-domain identifier."
        )

        st.session_state.pop("main_phylo_download_prepared", None)
        return

    fig, summary, result = make_query_figure(
        query_id,
        tree_id,
        layout=layout,
        top_n=top_n,
        minimum_lwr=minimum_lwr,
        show_labels=show_labels,
        include_zero_weight=include_zero
    )

    if summary["status"] == "UNKNOWN_QUERY":

        st.error(
            f"Unknown A-domain identifier: {query_id}"
        )

        st.session_state.pop("main_phylo_download_prepared", None)
        return

    if summary["status"] == "NO_PRIMARY_PLACEMENT":

        st.warning(
            "Primary placement evidence is not available "
            "for this query in the selected reference tree."
        )

    else:

        c1, c2, c3, c4 = st.columns(4)

        c1.metric(
            "Highest edge LWR",
            f"{summary['highest_LWR']:.6f}"
        )

        c2.metric(
            "Highest-weight edge",
            ", ".join(
                str(e)
                for e in summary["highest_LWR_edges"]
            )
        )

        c3.metric(
            "Retained placements",
            summary["retained_placements"]
        )

        c4.metric(
            "Displayed placements",
            summary["displayed_placements"]
        )

        st.caption(
            f"Displayed LWR mass: "
            f"{summary['displayed_LWR_sum']:.8f}"
            f" | Retained LWR sum: "
            f"{summary['retained_LWR_sum']:.10f}"
        )

        if summary["zero_weight_retained"]:

            st.caption(
                f"Zero-weight records retained: "
                f"{summary['zero_weight_retained']}"
                f" | Displayed: "
                f"{summary['zero_weight_displayed']}"
            )

        if summary["cutoff_ties_omitted"]:

            st.warning(
                f"{summary['cutoff_ties_omitted']} "
                "equal-weight placements were omitted "
                "from the figure by the display limit. "
                "All remain available in the evidence table."
            )

        if not summary["displayed_placements"]:

            st.warning(
                "No placements satisfy the display settings."
            )

    st.plotly_chart(
        fig,
        width="stretch",
        config={
            "scrollZoom": True,
            "displaylogo": False
        }
    )

    st.caption(
        "Red diamond: highest-LWR attachment. "
        "Amber circle: alternative attachment. "
        "Reference colours: historical subfamily."
    )

    if result["placements"]:

        with st.expander(
            "Complete primary placement evidence"
        ):

            st.dataframe(
                pd.DataFrame(
                    placement_table(result)
                ),
                hide_index=True
            )


    st.divider()

    render_scientific_downloads(
        query_id=query_id,
        tree_id=tree_id,
        fig=fig,
        summary=summary,
        layout=layout,
        top_n=top_n,
        minimum_lwr=minimum_lwr,
        show_labels=show_labels,
        include_zero_weight=include_zero,
        key_prefix="main_phylo_download"
    )

    st.caption(
        "Computational placement hypotheses; "
        "no final evolutionary label approval. "
        "Scientific dataset published at https://doi.org/10.5281/zenodo.25678462. Reuse is subject to applicable licenses and attribution."
    )


