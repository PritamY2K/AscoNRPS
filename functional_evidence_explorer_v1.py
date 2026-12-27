"""
AscoNRPS v1.0
Interactive Functional Evidence Explorer.

Occurrence and nonredundant sequence-level search.
Uses validated read-only scientific query functions.
"""

import math

import pandas as pd
import streamlit as st

from functional_evidence_query_v1 import (
    REVIEW_FLAGS,
    search_occurrences,
    count_occurrences,
    search_sequences,
    count_sequences,
    filter_distribution,
    get_occurrence,
    get_sequence_context
)


PREFIX = "functional_v1"

SEARCH_KEY = f"{PREFIX}_submitted_search"

PAGE_KEY = f"{PREFIX}_page"

DETAIL_KEY = f"{PREFIX}_selected_record"

ALL = "All (no filter)"

MISSING = "(Missing / NULL)"

NO_FLAGS = "No recorded review flags"


FILTER_LABELS = {
    "reported_family": "Reported historical family",
    "fungal_class": "Fungal class",
    "species": "Species",
    "historical_parent_architecture_confidence":
        "Architecture confidence",
    "historical_alignment_qc":
        "Alignment QC",
    "annotation_disposition":
        "Annotation disposition",
    "comparator_information_status":
        "Comparator information",
    "step13_review_population":
        "Historical review population",
    "reported_family_status":
        "Reported family status",
    "independent_functional_validation":
        "Independent functional validation",
    "biological_function_confirmed":
        "Biological function confirmed"
}


@st.cache_data(show_spinner=False)
def available_categories(scope, field):

    distribution = filter_distribution(
        scope,
        field
    )

    values = []

    for value in distribution["category"]:

        if pd.isna(value):

            values.append(MISSING)

        else:

            values.append(str(value))

    return sorted(set(values))


def select_filter(
    field,
    label,
    widget_scope,
    source_scope="occurrence"
):

    categories = available_categories(
        source_scope,
        field
    )

    if field in {
        "independent_functional_validation",
        "biological_function_confirmed"
    }:

        categories = sorted(
            set(categories) | {"YES", "NO"}
        )

    return st.selectbox(
        label,
        [ALL] + categories,
        key=f"{PREFIX}_{widget_scope}_{field}"
    )


def convert_filters(values):

    result = {}

    for field, value in values.items():

        if value == ALL:

            continue

        if value == MISSING:

            result[field] = None

        else:

            result[field] = value

    return result


def clear_detail():

    st.session_state.pop(
        DETAIL_KEY,
        None
    )


def reset_search():

    st.session_state.pop(
        SEARCH_KEY,
        None
    )

    st.session_state[PAGE_KEY] = 0

    clear_detail()


def go_to_page(page):

    st.session_state[PAGE_KEY] = page

    clear_detail()


def load_example(scope):

    example = (
        "ASC_DOM_000000491"
        if scope == "occurrence"
        else "ASC_NR_A_0006983"
    )

    for field in FILTER_LABELS:

        st.session_state.pop(
            f"{PREFIX}_{scope}_{field}",
            None
        )

    for field in [
        "review_flag",
        "family_context_status",
        "page_size"
    ]:

        st.session_state.pop(
            f"{PREFIX}_{scope}_{field}",
            None
        )

    st.session_state[
        f"{PREFIX}_{scope}_identifier"
    ] = example

    st.session_state[SEARCH_KEY] = {
        "scope": scope,
        "identifier": example,
        "filters": {},
        "sequence_filters": {},
        "review_flag": None,
        "page_size": 50
    }

    st.session_state[PAGE_KEY] = 0

    clear_detail()


def render_search_form(scope):

    st.button(
        "Load example",
        on_click=load_example,
        args=(scope,),
        key=f"{PREFIX}_example"
    )

    with st.form(
        f"{PREFIX}_{scope}_search_form"
    ):

        identifier = st.text_input(
            "Protein accession, gene ID or A-domain identifier",
            placeholder="Example: XP_003715667.1",
            max_chars=200,
            key=f"{PREFIX}_{scope}_identifier"
        )

        st.caption(
            "Leave the identifier blank to browse "
            "the complete catalogue or apply filters."
        )

        values = {}

        columns = st.columns(2)

        for index, (field, label) in enumerate(
            FILTER_LABELS.items()
        ):

            with columns[index % 2]:

                values[field] = select_filter(
                    field,
                    label,
                    scope
                )

        review_flag = st.selectbox(
            "Individual review flag",
            [
                ALL,
                NO_FLAGS,
                *REVIEW_FLAGS
            ],
            key=f"{PREFIX}_{scope}_review_flag"
        )

        sequence_values = {}

        if scope == "sequence":

            sequence_values[
                "family_context_status"
            ] = select_filter(
                "family_context_status",
                "Sequence family context",
                scope,
                source_scope="sequence"
            )

        page_size = st.selectbox(
            "Records per page",
            [25, 50, 100],
            index=1,
            key=f"{PREFIX}_{scope}_page_size"
        )

        submitted = st.form_submit_button(
            "Submit functional search",
            type="primary"
        )

    if submitted:

        if review_flag == ALL:

            resolved_flag = None

        elif review_flag == NO_FLAGS:

            resolved_flag = ""

        else:

            resolved_flag = review_flag

        st.session_state[SEARCH_KEY] = {
            "scope": scope,
            "identifier": identifier.strip() or None,
            "filters": convert_filters(values),
            "sequence_filters":
                convert_filters(sequence_values),
            "review_flag": resolved_flag,
            "page_size": page_size
        }

        st.session_state[PAGE_KEY] = 0

        clear_detail()


def render_record_details(scope, frame):

    if frame.empty:

        return

    id_field = (
        "original_domain_id"
        if scope == "occurrence"
        else "nonredundant_a_id"
    )

    selected = st.selectbox(
        "Select result for details",
        options=frame[id_field].tolist(),
        index=None,
        key=DETAIL_KEY
    )

    if selected is None:

        return

    st.divider()

    st.subheader("Selected functional evidence")

    if scope == "occurrence":

        result = get_occurrence(selected)

        if result.empty:

            st.warning("Occurrence is unavailable.")

            return

        record = result.iloc[0]

        st.markdown(
            f"**Original A-domain:** `{selected}`"
        )

        st.markdown(
            "**Nonredundant A-domain:** "
            f"`{record['nonredundant_a_id']}`"
        )

        st.markdown(
            "**Reported historical family:** "
            f"`{record['reported_family']}`"
        )

        st.markdown(
            "**Annotation disposition:** "
            f"`{record['annotation_disposition']}`"
        )

        c1, c2, c3 = st.columns(3)

        c1.metric(
            "Domain length",
            f"{int(record['domain_length_aa'])} aa"
        )

        c2.metric(
            "Alignment QC",
            record["historical_alignment_qc"]
        )

        c3.metric(
            "Biological function confirmed",
            record["biological_function_confirmed"]
        )

        flags = record["step14_review_flags"]

        if pd.isna(flags):

            st.caption(
                "Review flag information is missing."
            )

        elif flags == "":

            st.caption(
                "No recorded review flags. "
                "This does not establish functional validation."
            )

        else:

            st.write("Recorded review flags")

            for flag in flags.split(";"):

                st.code(flag)

        with st.expander(
            "Complete occurrence evidence",
            expanded=False
        ):

            details = result.T.reset_index()

            details.columns = [
                "Evidence field",
                "Source value"
            ]

            details["Source value"] = (
                details["Source value"].astype(str)
            )

            st.dataframe(
                details,
                hide_index=True,
                width="stretch"
            )

        _, context = get_sequence_context(
            record["nonredundant_a_id"]
        )

    else:

        sequence, context = get_sequence_context(
            selected
        )

        if sequence.empty:

            st.warning(
                "Nonredundant sequence is unavailable."
            )

            return

        record = sequence.iloc[0]

        matching = frame.loc[
            frame["nonredundant_a_id"] == selected
        ].iloc[0]

        st.markdown(
            f"**Nonredundant A-domain:** `{selected}`"
        )

        c1, c2, c3 = st.columns(3)

        c1.metric(
            "Complete original occurrences",
            int(record["original_domain_occurrences"])
        )

        c2.metric(
            "Matching occurrences",
            int(matching["matching_occurrences"])
        )

        c3.metric(
            "Review-required occurrences",
            int(record["review_required_occurrences"])
        )

        st.markdown(
            "**Historical parent-family contexts:** "
            f"`{record['historical_parent_family_contexts']}`"
        )

        if (
            record["family_context_status"]
            == "MULTIPLE_HISTORICAL_PARENT_FAMILIES"
        ):

            st.warning(
                "This identical A-domain sequence occurs "
                "in multiple historical parent-family contexts. "
                "No single sequence-level functional family "
                "is assigned by this explorer."
            )

        with st.expander(
            "Complete sequence-level evidence"
        ):

            details = sequence.T.reset_index()

            details.columns = [
                "Evidence field",
                "Source value"
            ]

            details["Source value"] = (
                details["Source value"].astype(str)
            )

            st.dataframe(
                details,
                hide_index=True,
                width="stretch"
            )

    st.subheader("Complete associated occurrences")

    st.caption(
        "All associated occurrences are shown here, "
        "independently of the submitted search filters."
    )

    st.dataframe(
        context[
            [
                "original_domain_id",
                "protein_accession",
                "species",
                "original_start",
                "original_end",
                "reported_family",
                "annotation_disposition",
                "biological_function_confirmed"
            ]
        ],
        hide_index=True,
        width="stretch"
    )


def render_results(scope):

    spec = st.session_state.get(
        SEARCH_KEY
    )

    if spec is None:

        st.info(
            "Submit an identifier or select evidence "
            "filters to explore the catalogue."
        )

        return

    if spec["scope"] != scope:

        return

    st.caption(
        "Results reflect the last submitted search."
    )

    with st.expander(
        "Submitted search parameters"
    ):

        st.json(spec)

    page_size = spec["page_size"]

    shared = {
        "identifier": spec["identifier"],
        "review_flag": spec["review_flag"]
    }

    if scope == "occurrence":

        arguments = {
            **shared,
            "filters": spec["filters"]
        }

        total = count_occurrences(
            **arguments
        )

        search = search_occurrences

        columns = [
            "original_domain_id",
            "nonredundant_a_id",
            "protein_accession",
            "species",
            "reported_family",
            "historical_alignment_qc",
            "annotation_disposition"
        ]

    else:

        arguments = {
            **shared,
            "occurrence_filters": spec["filters"],
            "sequence_filters":
                spec["sequence_filters"]
        }

        total = count_sequences(
            **arguments
        )

        search = search_sequences

        columns = [
            "nonredundant_a_id",
            "sequence_length",
            "original_domain_occurrences",
            "matching_occurrences",
            "distinct_parent_proteins",
            "historical_parent_family_contexts",
            "family_context_status",
            "review_required_occurrences"
        ]

    st.metric(
        "Matching records",
        total
    )

    if total == 0:

        clear_detail()

        st.warning(
            "No matching functional evidence records."
        )

        return

    total_pages = math.ceil(
        total / page_size
    )

    page = min(
        st.session_state.get(PAGE_KEY, 0),
        total_pages - 1
    )

    offset = page * page_size

    frame = search(
        **arguments,
        limit=page_size,
        offset=offset
    )

    if scope == "sequence":

        st.caption(
            "Complete occurrence counts and filtered "
            "matching occurrence counts are separate."
        )

    st.dataframe(
        frame[columns],
        hide_index=True,
        width="stretch"
    )

    c1, c2, c3 = st.columns([1, 2, 1])

    c1.button(
        "Previous page",
        disabled=page == 0,
        on_click=go_to_page,
        args=(page - 1,),
        key=f"{PREFIX}_previous"
    )

    c2.caption(
        f"Page {page + 1} of {total_pages} | "
        f"Showing {offset + 1:,}–"
        f"{offset + len(frame):,} "
        f"of {total:,}"
    )

    c3.button(
        "Next page",
        disabled=page + 1 >= total_pages,
        on_click=go_to_page,
        args=(page + 1,),
        key=f"{PREFIX}_next"
    )

    render_record_details(
        scope,
        frame
    )


def render_functional_explorer():

    st.header("Functional evidence explorer")

    st.caption(
        "Historical annotations and computational evidence. "
        "No independently confirmed biological function "
        "is recorded in the current functional population."
    )

    c1, c2, c3 = st.columns(3)

    c1.metric(
        "A-domain occurrences",
        "15,887"
    )

    c2.metric(
        "Nonredundant A-domains",
        "15,571"
    )

    c3.metric(
        "Historical families",
        8
    )

    selection = st.radio(
        "Functional evidence search scope",
        [
            "Original occurrences",
            "Nonredundant sequences"
        ],
        horizontal=True,
        key=f"{PREFIX}_scope",
        on_change=reset_search
    )

    scope = (
        "occurrence"
        if selection == "Original occurrences"
        else "sequence"
    )

    render_search_form(scope)

    render_results(scope)

    st.divider()

    st.caption(
        "Public scientific release. "
        "Read-only scientific evidence. "
        "Scientific dataset published at https://doi.org/10.5281/zenodo.25678462. Reuse is subject to applicable licenses and attribution."
    )
