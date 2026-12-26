"""
AscoNRPS comparative architecture evidence panel.

Read-only presentation of existing architecture,
reconstruction and lineage evidence.
"""

import streamlit as st

from comparative_architecture_v1 import (
    build_comparative_figure
)


CATEGORY_LABELS = {
    "NO_IDENTIFIED_DISCREPANCY":
        "No identified architecture discrepancy",

    "CAL_AWARE_POLICY_DIFFERENCE":
        "CAL-aware interpretation policy difference",

    "CONSERVATIVE_CONFIDENCE_DIFFERENCE":
        "Conservative confidence policy difference",

    "PROVISIONAL_RECONSTRUCTION_DIFFERENCE":
        "Provisional domain reconstruction"
}


def render_comparative_panel(query, protein_key):

    st.markdown(
        "#### Historical and refined architecture"
    )

    architecture = query(
        """
        SELECT *
        FROM protein_architecture_search
        WHERE protein_key = ?
        """,
        (protein_key,)
    )

    if len(architecture) != 1:

        st.error(
            "Unique architecture record unavailable."
        )

        return

    record = architecture.iloc[0]

    category = str(
        record["reconciliation_category"]
    )

    label = CATEGORY_LABELS.get(
        category,
        category
    )

    st.caption(
        f"Reconciliation category: {label}"
    )

    try:

        figure, comparison = (
            build_comparative_figure(
                record[
                    "historical_coordinate_architecture"
                ],
                record[
                    "refined_coordinate_architecture"
                ],
                int(record["protein_length_aa"])
            )
        )

    except ValueError as exc:

        st.error(
            "Comparative architecture integrity "
            f"check failed: {exc}"
        )

        return

    columns = st.columns(3)

    columns[0].metric(
        "Exact shared regions",
        comparison["shared"]
    )

    columns[1].metric(
        "Historical-only regions",
        comparison["historical_only"]
    )

    columns[2].metric(
        "Refined-only regions",
        comparison["refined_only"]
    )

    if comparison["coordinates_identical"]:

        st.info(
            "Historical and refined domain symbols "
            "and coordinates are identical."
        )

    else:

        st.warning(
            "The two evidence layers contain different "
            "domain-coordinate representations."
        )

    explanations = {

        "CAL_AWARE_POLICY_DIFFERENCE":
            "The recorded reconciliation concerns "
            "CAL-aware interpretation policy rather "
            "than altered domain coordinates.",

        "CONSERVATIVE_CONFIDENCE_DIFFERENCE":
            "The recorded reconciliation concerns "
            "confidence assessment rather than "
            "altered domain coordinates.",

        "PROVISIONAL_RECONSTRUCTION_DIFFERENCE":
            "The reconstructed architecture is "
            "provisional computational evidence. "
            "Biological function and formal boundary "
            "approval are not established."
    }

    explanation = explanations.get(category)

    if explanation:

        st.caption(explanation)

    st.plotly_chart(
        figure,
        theme=None,
        key="comparative_protein_architecture",
        config={
            "displaylogo": False,
            "scrollZoom": True
        }
    )

    st.caption(
        "Red borders identify regions without an exact "
        "symbol-and-coordinate counterpart in the other "
        "layer. They do not establish incorrect "
        "annotations or biological validation."
    )

    st.caption(
        "Both evidence layers use the same one-based "
        "inclusive protein amino acid coordinate scale."
    )

    reconstruction = query(
        """
        SELECT *
        FROM reconstruction_sequence_evidence
        WHERE protein_key = ?
        ORDER BY reconstruction_id
        """,
        (protein_key,)
    )

    lineage = query(
        """
        SELECT *
        FROM domain_reconstruction_lineage
        WHERE protein_key = ?
        ORDER BY reconstruction_id, original_fragment_id
        """,
        (protein_key,)
    )

    replacement = query(
        """
        SELECT *
        FROM provisional_replacement_evidence
        WHERE protein_key = ?
        ORDER BY reconstruction_id
        """,
        (protein_key,)
    )

    if (
        reconstruction.empty
        and lineage.empty
        and replacement.empty
    ):

        if category == (
            "PROVISIONAL_RECONSTRUCTION_DIFFERENCE"
        ):

            st.error(
                "Expected reconstruction evidence "
                "is unavailable."
            )

        return

    st.markdown(
        "#### Provisional reconstruction evidence"
    )

    st.warning(
        "The following records document computational "
        "reconstruction. They do not establish "
        "experimentally validated domain boundaries."
    )

    with st.expander(
        "Reconstruction sequence evidence",
        expanded=True
    ):

        if not reconstruction.empty:

            st.dataframe(
                reconstruction,
                hide_index=True
            )

            st.caption(
                "Initial reconstruction coordinates "
                "describe the initial reconstructed "
                "region, not necessarily an individual "
                "historical fragment."
            )

        else:

            st.info(
                "No reconstruction sequence record."
            )

    with st.expander(
        "Original fragment lineage",
        expanded=True
    ):

        if not lineage.empty:

            st.dataframe(
                lineage,
                hide_index=True
            )

        else:

            st.info(
                "No fragment lineage record."
            )

    with st.expander(
        "Provisional replacement evidence"
    ):

        if not replacement.empty:

            st.dataframe(
                replacement,
                hide_index=True
            )

        else:

            st.info(
                "No provisional replacement record."
            )

    st.caption(
        "Displayed reconstruction and lineage records "
        "are retrieved directly from the protected "
        "AscoNRPS evidence database."
    )

