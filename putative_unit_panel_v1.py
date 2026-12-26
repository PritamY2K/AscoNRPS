"""
AscoNRPS putative A-PCP unit evidence panel.

Read-only visualization and confidence filtering
of previously recorded computational associations.
"""

import streamlit as st

from putative_unit_view_v1 import (
    build_putative_unit_figure
)


CONFIDENCE_SUPPORT = (
    "CONSERVATIVE_ARCHITECTURE_SUPPORT"
)

CONFIDENCE_REVIEW = (
    "PUTATIVE_UNIT_REVIEW_REQUIRED"
)


def render_putative_unit_panel(
    query,
    protein_key
):

    st.markdown(
        "#### Interactive putative A-PCP unit explorer"
    )

    parent = query(
        """
        SELECT protein_length_aa
        FROM protein
        WHERE protein_key = ?
        """,
        (protein_key,)
    )

    if len(parent) != 1:

        st.error(
            "Unique parent protein record unavailable."
        )

        return

    protein_length = int(
        parent.iloc[0]["protein_length_aa"]
    )

    units = query(
        """
        SELECT *
        FROM protein_putative_unit_search
        WHERE protein_key = ?
        ORDER BY a_start, pcp_start, refined_unit_id
        """,
        (protein_key,)
    )

    if units.empty:

        st.info(
            "No putative A-PCP units are recorded "
            "for this protein."
        )

        st.caption(
            "Absence of a recorded pairing does not "
            "establish absence of biological function."
        )

        return

    total = len(units)

    conservative = int(
        (
            units["unit_confidence"]
            == CONFIDENCE_SUPPORT
        ).sum()
    )

    review = int(
        (
            units["unit_confidence"]
            == CONFIDENCE_REVIEW
        ).sum()
    )

    if conservative + review != total:

        st.error(
            "Unexpected unit confidence category."
        )

        return

    columns = st.columns(3)

    columns[0].metric(
        "Recorded putative units",
        total
    )

    columns[1].metric(
        "Conservative support",
        conservative
    )

    columns[2].metric(
        "Review required",
        review
    )

    selected_filter = st.radio(
        "Filter by unit confidence",
        [
            "All recorded units",
            "Conservative architecture support",
            "Review required"
        ],
        horizontal=True,
        key="unit_confidence_filter"
    )

    if selected_filter == (
        "Conservative architecture support"
    ):

        visible = units[
            units["unit_confidence"]
            == CONFIDENCE_SUPPORT
        ]

    elif selected_filter == "Review required":

        visible = units[
            units["unit_confidence"]
            == CONFIDENCE_REVIEW
        ]

    else:

        visible = units

    st.caption(
        f"Displaying {len(visible):,} "
        f"of {total:,} recorded units."
    )

    if not visible.empty:

        try:

            figure = build_putative_unit_figure(
                visible.to_dict("records"),
                protein_length
            )

            st.plotly_chart(
                figure,
                theme=None,
                key="interactive_putative_unit_plot",
                config={
                    "displaylogo": False,
                    "scrollZoom": True
                }
            )

        except ValueError as exc:

            st.error(
                "Unit visualization integrity "
                f"check failed: {exc}"
            )

            return

        st.caption(
            "Green: adenylation domain. "
            "Rose: PCP domain. "
            "Dotted line: recorded putative pairing."
        )

        st.markdown(
            "##### Displayed unit evidence"
        )

        fields = [
            "refined_unit_id",
            "a_start",
            "a_end",
            "pcp_start",
            "pcp_end",
            "gap_aa",
            "unit_confidence",
            "skipped_cal_regions",
            "unit_review_flags",
            "functional_validation"
        ]

        st.dataframe(
            visible[fields],
            hide_index=True
        )

    else:

        st.info(
            "No units match the selected "
            "confidence category."
        )

    st.warning(
        "A-PCP pairings are putative computational "
        "units, not experimentally validated "
        "biosynthetic modules."
    )

