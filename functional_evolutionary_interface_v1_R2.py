"""
AscoNRPS Step 18-F5-E1

Integrated functional-evolutionary evidence explorer.

Read-only Streamlit interface using the validated
integrated query and visualization engines.
"""

import math

import pandas as pd
import streamlit as st

from phylogenetic_query_export_v1 import (
    verify_sources
)

from functional_evolutionary_query_v1 import (
    IntegratedEvidenceEngine
)

from functional_evolutionary_visualization_v1 import (
    association_heatmap,
    association_sankey,
    phylogenetic_coverage_figure,
    category_label
)

from functional_evolutionary_download_interface_v1 import render_scientific_downloads


PREFIX = "integrated_fe_v1_"

ANY = "(All values)"

MISSING_DISPLAY = "(Missing / NULL)"

EMPTY_DISPLAY = "(Empty source value)"


FILTER_LABELS = {
    "reported_family":
        "Historical functional family",
    "sequence_provisional_subfamily":
        "Provisional evolutionary subfamily",
    "annotation_disposition":
        "Functional annotation disposition",
    "representative_release_evidence_tier":
        "Evolutionary evidence tier",
    "representative_database_candidate":
        "Conservative database candidate",
    "representative_reference_readiness":
        "Reference readiness",
    "historical_parent_architecture_confidence":
        "Parent architecture confidence",
    "historical_alignment_qc":
        "Alignment QC",
    "fungal_class":
        "Fungal class",
    "species":
        "Fungal species",
    "family_context_status":
        "Sequence family context",
    "tree_c_evidence_available":
        "Tree C evidence availability",
    "three_tree_evidence_available":
        "Three-tree evidence record availability",
    "comparator_information_status":
        "Historical comparator information"
}


REVIEW_FLAGS = [
    "ALIGNMENT_QC_REVIEW",
    "HISTORICAL_FAMILY_REVIEW",
    "INTENSIVE_EVIDENCE_REVIEW",
    "NO_RESOLVED_A_PCP_UNIT",
    "PARENT_ARCHITECTURE_REVIEW"
]


OCCURRENCE_COLUMNS = [
    "original_domain_id",
    "nonredundant_a_id",
    "protein_accession",
    "protein_key",
    "species",
    "fungal_class",
    "reported_family",
    "annotation_disposition",
    "sequence_provisional_subfamily",
    "representative_release_evidence_tier",
    "representative_database_candidate",
    "original_start",
    "original_end"
]


SEQUENCE_COLUMNS = [
    "nonredundant_a_id",
    "sequence_length",
    "family_context_status",
    "distinct_historical_parent_families",
    "historical_parent_family_contexts",
    "matching_occurrences",
    "complete_occurrences",
    "matching_parent_proteins",
    "provisional_subfamily",
    "release_evidence_tier",
    "conservative_database_candidate"
]


ANALYTICAL_VIEWS = {
    "Functional family versus evolutionary subfamily": (
        "reported_family",
        "sequence_provisional_subfamily"
    ),
    "Functional disposition versus evolutionary tier": (
        "annotation_disposition",
        "representative_release_evidence_tier"
    ),
    "Functional family versus evolutionary tier": (
        "reported_family",
        "representative_release_evidence_tier"
    ),
    "Functional family versus reference readiness": (
        "reported_family",
        "representative_reference_readiness"
    ),
    "Fungal class versus evolutionary subfamily": (
        "fungal_class",
        "sequence_provisional_subfamily"
    ),
    "Evolutionary subfamily versus functional family": (
        "sequence_provisional_subfamily",
        "reported_family"
    )
}


def key(name):

    return PREFIX + name


@st.cache_resource
def get_integrated_engine():

    if not verify_sources():

        raise RuntimeError(
            "Protected database verification failed."
        )

    return IntegratedEvidenceEngine()


def display_value(value):

    if value is None or pd.isna(value):

        return MISSING_DISPLAY

    if value == "":

        return EMPTY_DISPLAY

    return category_label(value)


def initialize_state():

    st.session_state.setdefault(
        key("identifier"),
        ""
    )

    st.session_state.setdefault(
        key("criteria"),
        {
            "identifier": None,
            "filters": {},
            "review_flag": None
        }
    )

    st.session_state.setdefault(
        key("page"),
        0
    )

    st.session_state.setdefault(
        key("revision"),
        0
    )


def reset_page():

    st.session_state[key("page")] = 0


def reset_filters(example=False):

    identifier = (
        "ASC_NR_A_0002714"
        if example
        else ""
    )

    st.session_state[key("identifier")] = identifier

    for field in FILTER_LABELS:

        st.session_state[
            key("filter_" + field)
        ] = ANY

    st.session_state[
        key("review_flag")
    ] = ANY

    st.session_state[key("criteria")] = {
        "identifier": identifier or None,
        "filters": {},
        "review_flag": None
    }

    st.session_state[key("page")] = 0

    st.session_state[key("revision")] += 1


def get_filter_choices(engine, field):

    distribution = engine.filter_distribution(field)

    choices = [ANY]

    for value in distribution["category"].tolist():

        if value is None or pd.isna(value):

            value = MISSING_DISPLAY

        elif value == "":

            value = EMPTY_DISPLAY

        if value not in choices:

            choices.append(value)

    return choices


def decode_filter(value):

    if value == MISSING_DISPLAY:

        return None

    if value == EMPTY_DISPLAY:

        return ""

    return value


def render_search_controls(engine):

    c1, c2 = st.columns(2)

    c1.button(
        "Load example record",
        key=key("load_example"),
        on_click=reset_filters,
        kwargs={"example": True}
    )

    c2.button(
        "Reset search and filters",
        key=key("reset"),
        on_click=reset_filters
    )

    with st.form(key("search_form")):

        identifier = st.text_input(
            "Protein, gene or A-domain identifier",
            key=key("identifier"),
            placeholder=(
                "XP_003715667.1, "
                "ASC_DOM_000000491 or "
                "ASC_NR_A_0002714"
            )
        )

        selected = {}

        fields = list(FILTER_LABELS)

        for start in range(0, len(fields), 2):

            columns = st.columns(2)

            for column, field in zip(
                columns,
                fields[start:start + 2]
            ):

                with column:

                    selected[field] = st.selectbox(
                        FILTER_LABELS[field],
                        get_filter_choices(
                            engine,
                            field
                        ),
                        format_func=display_value,
                        key=key("filter_" + field)
                    )

        review_flag = st.selectbox(
            "Individual review flag",
            [
                ANY,
                EMPTY_DISPLAY
            ] + REVIEW_FLAGS,
            key=key("review_flag")
        )

        submitted = st.form_submit_button(
            "Submit combined search",
            type="primary"
        )

    if submitted:

        filters = {
            field: decode_filter(value)
            for field, value in selected.items()
            if value != ANY
        }

        st.session_state[key("criteria")] = {
            "identifier": identifier.strip() or None,
            "filters": filters,
            "review_flag": (
                None
                if review_flag == ANY
                else decode_filter(review_flag)
            )
        }

        st.session_state[key("page")] = 0

        st.session_state[key("revision")] += 1

    return st.session_state[key("criteria")]


def render_summary(summary):

    c1, c2, c3 = st.columns(3)

    c1.metric(
        "Matching A-domain occurrences",
        f"{summary['occurrences']:,}"
    )

    c2.metric(
        "Matching unique sequences",
        f"{summary['unique_sequences']:,}"
    )

    c3.metric(
        "Matching parent proteins",
        f"{summary['parent_proteins']:,}"
    )

    c1, c2, c3 = st.columns(3)

    c1.metric(
        "Sequence-family memberships",
        f"{summary['sequence_family_memberships']:,}"
    )

    c2.metric(
        "Represented fungal species",
        f"{summary['represented_species']:,}"
    )

    c3.metric(
        "Represented fungal classes",
        f"{summary['represented_classes']:,}"
    )

    st.caption(
        "Sequence-family memberships are potentially "
        "nonexclusive and are not equivalent to "
        "unique sequence counts."
    )


def render_active_criteria(criteria):

    with st.expander(
        "Applied search criteria",
        expanded=False
    ):

        st.write(
            "Identifier:",
            criteria["identifier"] or "All identifiers"
        )

        if criteria["filters"]:

            for field, value in criteria["filters"].items():

                st.write(
                    FILTER_LABELS.get(field, field),
                    display_value(value)
                )

        else:

            st.write("Evidence filters: none")

        st.write(
            "Review flag:",
            (
                "All flags"
                if criteria["review_flag"] is None
                else display_value(
                    criteria["review_flag"]
                )
            )
        )


def select_columns(data, preferred):

    columns = [
        field
        for field in preferred
        if field in data.columns
    ]

    if not columns:

        return data

    return data[columns]


def render_sequence_context(engine, identifier):

    sequence, occurrences = engine.sequence_context(
        identifier
    )

    st.subheader("Complete nonredundant sequence context")

    st.caption(
        "This section contains every recorded occurrence "
        "of the selected sequence, irrespective of the "
        "active search filters."
    )

    if sequence.empty:

        st.warning(
            "Sequence context not available."
        )

        return

    st.metric(
        "Complete occurrence population",
        len(occurrences)
    )

    with st.expander(
        "Complete sequence-level evidence",
        expanded=True
    ):

        st.dataframe(
            sequence.T.rename(
                columns=lambda _: "Value"
            ).astype("string"),
            width="stretch"
        )

    st.dataframe(
        select_columns(
            occurrences,
            OCCURRENCE_COLUMNS
        ),
        hide_index=True,
        width="stretch"
    )

    with st.expander(
        "All occurrence-level evidence fields"
    ):

        st.dataframe(
            occurrences,
            hide_index=True,
            width="stretch"
        )

    if "reported_family" in occurrences.columns:

        families = occurrences[
            "reported_family"
        ].dropna().unique().tolist()

        if len(families) > 1:

            st.warning(
                "This identical A-domain sequence is "
                "associated with multiple historical "
                "parent-family contexts. This is not "
                "proof of substrate promiscuity or "
                "multiple biochemical functions."
            )


def render_record_explorer(
    engine,
    criteria,
    summary
):

    scope = st.radio(
        "Search result counting unit",
        [
            "Original A-domain occurrences",
            "Nonredundant A-domain sequences"
        ],
        horizontal=True,
        key=key("scope"),
        on_change=reset_page
    )

    occurrence_mode = (
        scope == "Original A-domain occurrences"
    )

    total = (
        summary["occurrences"]
        if occurrence_mode
        else summary["unique_sequences"]
    )

    if total == 0:

        st.info(
            "No records satisfy the submitted criteria."
        )

        return

    page_size = st.selectbox(
        "Records per page",
        [25, 50, 100, 250],
        index=1,
        key=key("page_size"),
        on_change=reset_page
    )

    pages = math.ceil(
        total / page_size
    )

    page = min(
        max(
            int(st.session_state[key("page")]),
            0
        ),
        pages - 1
    )

    st.session_state[key("page")] = page

    offset = page * page_size

    if occurrence_mode:

        data = engine.search_occurrences(
            **criteria,
            limit=page_size,
            offset=offset
        )

        preferred = OCCURRENCE_COLUMNS

        id_field = "original_domain_id"

    else:

        data = engine.search_sequences(
            **criteria,
            limit=page_size,
            offset=offset
        )

        preferred = SEQUENCE_COLUMNS

        id_field = "nonredundant_a_id"

    st.success(
        f"{total:,} matching records | "
        f"Displaying {offset + 1:,}–"
        f"{offset + len(data):,}"
    )

    if data.empty:

        st.warning(
            "No records returned for the selected page."
        )

        return

    st.dataframe(
        select_columns(
            data,
            preferred
        ),
        hide_index=True,
        width="stretch"
    )

    c1, c2, c3 = st.columns(3)

    def move_page(delta):

        st.session_state[
            key("page")
        ] += delta

    c1.button(
        "Previous page",
        key=key("previous"),
        disabled=page == 0,
        on_click=move_page,
        args=(-1,)
    )

    c2.write(
        f"Page {page + 1:,} of {pages:,}"
    )

    c3.button(
        "Next page",
        key=key("next"),
        disabled=page >= pages - 1,
        on_click=move_page,
        args=(1,)
    )

    identifiers = data[
        id_field
    ].astype(str).tolist()

    revision = st.session_state[
        key("revision")
    ]

    selected = st.selectbox(
        "Select record for detailed investigation",
        identifiers,
        key=key(
            f"record_{revision}_{scope}_{page}_{page_size}"
        )
    )

    record = data.loc[
        data[id_field].astype(str) == selected
    ]

    if record.empty:

        return

    with st.expander(
        "Selected integrated evidence record",
        expanded=True
    ):

        details = record.iloc[0].rename("Value")

        st.dataframe(
            details.to_frame().astype("string"),
            width="stretch"
        )

    if occurrence_mode:

        sequence_id = str(
            record["nonredundant_a_id"].iloc[0]
        )

    else:

        sequence_id = selected

        if "matching_occurrences" in record.columns:

            st.caption(
                "Occurrences matching the submitted filters: "
                f"{int(record['matching_occurrences'].iloc[0]):,}"
            )

    render_sequence_context(
        engine,
        sequence_id
    )


def render_comparative_analytics(
    engine,
    criteria
):

    _download_analytics = None

    view = st.selectbox(
        "Comparative analytical view",
        list(ANALYTICAL_VIEWS) + [
            "Phylogenetic evidence coverage"
        ],
        key=key("analytical_view")
    )

    if view == "Phylogenetic evidence coverage":

        unit_label = st.radio(
            "Coverage counting unit",
            [
                "Unique nonredundant sequences",
                "A-domain occurrences"
            ],
            horizontal=True,
            key=key("coverage_unit")
        )

        unit = (
            "unique_sequence"
            if unit_label == "Unique nonredundant sequences"
            else "occurrence"
        )

        mode = st.radio(
            "Display values",
            ["count", "percentage"],
            horizontal=True,
            key=key("coverage_mode")
        )

        fig = phylogenetic_coverage_figure(
            engine,
            unit=unit,
            mode=mode,
            **criteria
        )

        _download_analytics = {
            'kind': 'coverage',
            'unit': unit,
            'mode': mode,
        }

        st.plotly_chart(
            fig,
            width="stretch",
            config={
                "displaylogo": False
            },
            key=key("coverage_plot")
        )

        coverage = engine.evolutionary_coverage(
            **criteria
        )

        coverage = coverage.loc[
            coverage["counting_unit"] == unit
        ]

        st.dataframe(
            coverage,
            hide_index=True,
            width="stretch"
        )

        st.warning(
            "The presence of a three-tree evidence "
            "record does not necessarily establish "
            "that primary placement evidence exists "
            "for all three reference trees."
        )

        return _download_analytics

    row_field, column_field = ANALYTICAL_VIEWS[
        view
    ]

    unit_label = st.radio(
        "Association counting unit",
        [
            "A-domain occurrences",
            "Nonredundant sequence-category memberships"
        ],
        horizontal=True,
        key=key("association_unit")
    )

    unit = (
        "occurrence"
        if unit_label == "A-domain occurrences"
        else "sequence_membership"
    )

    visualization = st.radio(
        "Visualization",
        [
            "Count heatmap",
            "Percentage heatmap",
            "Sankey diagram"
        ],
        horizontal=True,
        key=key("visualization")
    )

    counts, percentages, metadata = engine.association(
        row_field=row_field,
        column_field=column_field,
        unit=unit,
        **criteria
    )

    if counts.empty:

        st.info(
            "No matching records are available "
            "for this analytical view."
        )

        return _download_analytics

    st.metric(
        "Association category memberships"
        if unit == "sequence_membership"
        else "Association occurrences",
        f"{int(counts.to_numpy().sum()):,}"
    )

    if visualization == "Sankey diagram":

        fig = association_sankey(
            engine,
            row_field=row_field,
            column_field=column_field,
            unit=unit,
            **criteria
        )

        _download_analytics = {
            'kind': 'association',
            'row_field': row_field,
            'column_field': column_field,
            'unit': unit,
            'mode': 'count',
            'visualization': 'sankey',
        }

        st.caption(
            "Links represent categorical associations, "
            "not ancestral relationships or "
            "evolutionary transitions."
        )

    else:

        mode = (
            "count"
            if visualization == "Count heatmap"
            else "percentage"
        )

        fig = association_heatmap(
            engine,
            row_field=row_field,
            column_field=column_field,
            unit=unit,
            mode=mode,
            **criteria
        )

        _download_analytics = {
            'kind': 'association',
            'row_field': row_field,
            'column_field': column_field,
            'unit': unit,
            'mode': mode,
            'visualization': 'heatmap',
        }

    st.plotly_chart(
        fig,
        width="stretch",
        config={
            "displaylogo": False,
            "scrollZoom": True
        },
        key=key("association_plot")
    )

    if unit == "sequence_membership":

        st.info(
            "Distinct sequences are counted within "
            "each category pair. A sequence can have "
            "more than one category membership. "
            "Percentages within a row may therefore "
            "sum to more than 100%."
        )

    else:

        st.caption(
            "Percentages are calculated within each "
            "row using its matching occurrence population."
        )

    with st.expander(
        "Association count matrix",
        expanded=True
    ):

        st.dataframe(
            counts,
            width="stretch"
        )

    with st.expander(
        "Within-row percentage matrix"
    ):

        st.dataframe(
            percentages.round(4),
            width="stretch"
        )

    st.caption(
        "SF00 indicates unresolved classification. "
        "These associations do not independently "
        "confirm biological function."
    )

    return _download_analytics


def render_integrated_evidence_explorer():

    initialize_state()

    st.header(
        "Integrated functional–evolutionary evidence"
    )

    st.caption(
        "Combined exploration of historical functional "
        "predictions, evolutionary evidence and "
        "phylogenetic placement context."
    )

    engine = get_integrated_engine()

    criteria = render_search_controls(
        engine
    )

    summary = engine.summary(
        **criteria
    )

    render_summary(summary)

    render_active_criteria(criteria)

    section = st.radio(
        "Integrated research mode",
        [
            "Record exploration",
            "Comparative analytics"
        ],
        horizontal=True,
        key=key("section")
    )

    if section == "Record exploration":

        render_record_explorer(
            engine,
            criteria,
            summary
        )


        st.divider()

        download_scope = (

            "occurrence"

            if st.session_state.get(

                key("scope"),

                "Original A-domain occurrences"

            ) == "Original A-domain occurrences"

            else "sequence"

        )

        render_scientific_downloads(

            engine=engine,

            scope=download_scope,

            identifier=criteria["identifier"],

            filters=criteria["filters"],

            review_flag=criteria["review_flag"],

            analytics=None,

            key_prefix="integrated_fe_download_v1"

        )

    else:

        _selected_analytics = render_comparative_analytics(engine, criteria)


        st.divider()

        download_scope = st.radio(

            "Scientific export counting unit",

            ["occurrence", "sequence"],

            format_func=lambda value: {

                "occurrence":
                    "Original A-domain occurrences",

                "sequence":
                    "Nonredundant A-domain sequences"

            }[value],

            key=key("analytics_download_scope")

        )

        render_scientific_downloads(

            engine=engine,

            scope=download_scope,

            identifier=criteria["identifier"],

            filters=criteria["filters"],

            review_flag=criteria["review_flag"],

            analytics=_selected_analytics,

            key_prefix="integrated_fe_download_v1"

        )

    st.divider()

    st.caption(
        "Public scientific release. "
        "Read-only computational evidence. "
        "No new functional or evolutionary labels "
        "are approved by this interface. "
        "Scientific dataset published at https://doi.org/10.5281/zenodo.25678462. Reuse is subject to applicable licenses and attribution."
    )
