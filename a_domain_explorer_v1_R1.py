"""
AscoNRPS dedicated adenylation-domain explorer.

Read-only sequence retrieval, identity verification,
occurrence exploration and scientific evidence display.
"""

import hashlib
import textwrap

import streamlit as st


SEARCH_MODES = [
    "Original A-domain identifier",
    "Nonredundant A-domain identifier",
    "Parent protein accession or identifier"
]


def search_occurrences(query, mode, term):

    sql = """
        SELECT
            d.original_domain_id,
            d.nonredundant_A_id,
            p.protein_accession,
            d.protein_key,
            p.gene_id,
            f.species,
            f."class" AS fungal_class,
            d.original_start,
            d.original_end,
            d.original_end - d.original_start + 1
                AS domain_length_aa

        FROM domain_occurrence AS d

        JOIN protein AS p
            ON d.protein_key = p.protein_key

        JOIN domain_functional_search AS f
            ON d.original_domain_id = f.original_domain_id
    """

    if mode == SEARCH_MODES[0]:

        condition = "d.original_domain_id = ?"
        parameters = (term,)

    elif mode == SEARCH_MODES[1]:

        condition = "d.nonredundant_A_id = ?"
        parameters = (term,)

    elif mode == SEARCH_MODES[2]:

        condition = """
            (
                p.protein_accession = ?
                OR p.protein_key = ?
                OR p.gene_id = ?
            )
        """

        parameters = (
            term,
            term,
            term
        )

    else:

        raise ValueError(
            "Unsupported domain search mode."
        )

    return query(
        sql + " WHERE " + condition + """
        ORDER BY
            d.protein_key,
            d.original_start,
            d.original_domain_id
        """,
        parameters
    )


def verify_sequence(sequence, length, digest):

    if not isinstance(sequence, str):

        raise ValueError(
            "Invalid amino acid sequence."
        )

    if not sequence:

        raise ValueError(
            "Empty amino acid sequence."
        )

    if len(sequence) != int(length):

        raise ValueError(
            "Stored sequence length mismatch."
        )

    calculated = hashlib.sha256(
        sequence.encode("ascii")
    ).hexdigest()

    if calculated != str(digest).lower():

        raise ValueError(
            "Sequence SHA256 mismatch."
        )


def make_fasta(identifier, sequence):

    identifier = str(identifier)

    if (
        not identifier
        or any(char.isspace() for char in identifier)
    ):

        raise ValueError(
            "Invalid FASTA identifier."
        )

    return (
        ">" + identifier + "\n"
        + "\n".join(
            textwrap.wrap(sequence, width=60)
        )
        + "\n"
    )


def render_a_domain_explorer(query):

    st.subheader(
        "Explore adenylation domains"
    )

    columns = st.columns(2)

    columns[0].metric(
        "A-domain occurrences",
        "15,887"
    )

    columns[1].metric(
        "Nonredundant A-domain sequences",
        "15,571"
    )

    examples = {
        SEARCH_MODES[0]: "ASC_DOM_000000491",
        SEARCH_MODES[1]: "ASC_NR_A_0009365",
        SEARCH_MODES[2]: "XP_003715667.1"
    }

    labels = {
        SEARCH_MODES[0]:
            "Enter original A-domain identifier",
        SEARCH_MODES[1]:
            "Enter nonredundant A-domain identifier",
        SEARCH_MODES[2]:
            "Enter parent protein accession, protein key or gene ID"
    }

    def reset_domain_search():

        st.session_state["a_domain_lookup"] = ""

        st.session_state.pop(
            "submitted_a_domain_search",
            None
        )

        st.session_state.pop(
            "selected_a_domain_occurrence",
            None
        )

    def submit_domain():

        st.session_state[
            "submitted_a_domain_search"
        ] = (
            st.session_state["a_domain_search_mode"],
            st.session_state["a_domain_lookup"].strip()
        )

        st.session_state.pop(
            "selected_a_domain_occurrence",
            None
        )

    def load_domain_example():

        current_mode = st.session_state[
            "a_domain_search_mode"
        ]

        st.session_state["a_domain_lookup"] = (
            examples[current_mode]
        )

        submit_domain()

    with st.container(border=True):

        mode = st.radio(
            "Domain search mode",
            SEARCH_MODES,
            key="a_domain_search_mode",
            on_change=reset_domain_search
        )

        term = st.text_input(
            labels[mode],
            placeholder=f"Example: {examples[mode]}",
            key="a_domain_lookup",
            max_chars=200
        )

        submit_col, example_col = st.columns(2)

        with submit_col:

            st.button(
                "Submit domain search",
                type="primary",
                on_click=submit_domain,
                key="submit_a_domain"
            )

        with example_col:

            st.button(
                "Load example domain",
                on_click=load_domain_example,
                key="load_a_domain_example"
            )

    submitted = st.session_state.get(
        "submitted_a_domain_search"
    )

    if not submitted:
        return

    selected_mode, selected_term = submitted

    if (
        mode != selected_mode
        or term.strip() != selected_term
    ):
        st.info(
            "Search criteria changed. "
            "Submit the new search to display results."
        )
        return

    if not selected_term:

        st.info(labels[selected_mode] + ".")
        return

    if selected_mode == SEARCH_MODES[0]:

        if not selected_term.startswith("ASC_DOM_"):

            st.warning(
                "Original A-domain identifiers begin with "
                "ASC_DOM_. Select the appropriate search "
                "mode or enter a compatible identifier."
            )
            return

    elif selected_mode == SEARCH_MODES[1]:

        if not selected_term.startswith("ASC_NR_A_"):

            st.warning(
                "Nonredundant A-domain identifiers begin "
                "with ASC_NR_A_. Select the appropriate "
                "search mode or enter a compatible identifier."
            )
            return

    elif selected_mode == SEARCH_MODES[2]:

        if selected_term.startswith(
            ("ASC_DOM_", "ASC_NR_A_")
        ):

            st.warning(
                "An A-domain identifier was entered in "
                "parent protein search mode. Enter a "
                "protein accession, protein key or gene ID."
            )
            return

    matches = search_occurrences(
        query,
        selected_mode,
        selected_term
    )

    if matches.empty:

        st.warning(
            "No matching A-domain occurrences found."
        )

        return

    st.success(
        f"{len(matches):,} A-domain occurrence(s) displayed"
    )

    st.dataframe(
        matches,
        hide_index=True
    )

    selected_id = st.selectbox(
        "Select an original A-domain occurrence",
        matches["original_domain_id"].tolist(),
        key="selected_a_domain_occurrence"
    )

    original = query(
        """
        SELECT *
        FROM original_domain_sequence
        WHERE original_domain_id = ?
        """,
        (selected_id,)
    )

    if len(original) != 1:

        st.error(
            "Unique original sequence record unavailable."
        )

        return

    record = original.iloc[0]

    nr_id = record["nonredundant_A_id"]

    nr = query(
        """
        SELECT *
        FROM nonredundant_domain_sequence
        WHERE nonredundant_A_id = ?
        """,
        (nr_id,)
    )

    if len(nr) != 1:

        st.error(
            "Unique nonredundant sequence unavailable."
        )

        return

    nr_record = nr.iloc[0]

    try:

        verify_sequence(
            record["sequence"],
            record["sequence_length"],
            record["sequence_sha256"]
        )

        verify_sequence(
            nr_record["sequence"],
            nr_record["sequence_length"],
            nr_record["sequence_sha256"]
        )

        if record["sequence"] != nr_record["sequence"]:

            raise ValueError(
                "Original and nonredundant "
                "sequence identity mismatch."
            )

        coordinate_length = (
            int(record["original_end"])
            - int(record["original_start"])
            + 1
        )

        if coordinate_length != int(
            record["sequence_length"]
        ):

            raise ValueError(
                "Domain coordinates and sequence "
                "length disagree."
            )

    except ValueError as exc:

        st.error(
            f"Sequence verification failed: {exc}"
        )

        return

    st.markdown(
        "#### Selected A-domain"
    )

    st.write(
        "**Original domain:**",
        selected_id
    )

    st.write(
        "**Nonredundant domain:**",
        nr_id
    )

    st.write(
        "**Parent protein:**",
        record["protein_key"]
    )

    tabs = st.tabs([
        "Sequence",
        "Occurrences",
        "Functional evidence",
        "Evolutionary evidence"
    ])

    with tabs[0]:

        st.write(
            "**Coordinates:** "
            f'{record["original_start"]}–'
            f'{record["original_end"]} aa'
        )

        st.metric(
            "A-domain sequence length",
            int(record["sequence_length"])
        )

        st.success(
            "Original and nonredundant sequences "
            "verified by SHA256 and exact identity."
        )

        st.code(
            "\n".join(
                textwrap.wrap(
                    record["sequence"],
                    width=60
                )
            ),
            language=None
        )

        download_col1, download_col2 = (
            st.columns(2)
        )

        with download_col1:

            st.download_button(
                "Download original domain FASTA",
                data=make_fasta(
                    selected_id,
                    record["sequence"]
                ),
                file_name=f"{selected_id}.faa",
                mime="text/plain",
                key="download_original_a_domain"
            )

        with download_col2:

            st.download_button(
                "Download nonredundant FASTA",
                data=make_fasta(
                    nr_id,
                    nr_record["sequence"]
                ),
                file_name=f"{nr_id}.faa",
                mime="text/plain",
                key="download_nr_a_domain"
            )

        with st.expander(
            "Sequence verification details"
        ):

            st.write(
                "**SHA256:**",
                record["sequence_sha256"]
            )

            st.write(
                "**Stored verification status:**",
                nr_record[
                    "sequence_verification_status"
                ]
            )

        st.caption(
            "Exact sequence verification establishes "
            "sequence identity, not biochemical activity "
            "or domain completeness."
        )

    with tabs[1]:

        occurrences = search_occurrences(
            query,
            SEARCH_MODES[1],
            nr_id
        )

        summary = st.columns(2)

        summary[0].metric(
            "Associated occurrences",
            len(occurrences)
        )

        summary[1].metric(
            "Distinct parent proteins",
            occurrences["protein_key"].nunique()
        )

        st.dataframe(
            occurrences,
            hide_index=True
        )

    with tabs[2]:

        st.markdown(
            "#### Occurrence-level functional evidence"
        )

        functional = query(
            """
            SELECT *
            FROM domain_functional_search
            WHERE original_domain_id = ?
            """,
            (selected_id,)
        )

        st.dataframe(
            functional,
            hide_index=True
        )

        st.markdown(
            "#### Nonredundant sequence context"
        )

        nr_functional = query(
            """
            SELECT *
            FROM nonredundant_functional_search
            WHERE nonredundant_a_id = ?
            """,
            (nr_id,)
        )

        st.dataframe(
            nr_functional,
            hide_index=True
        )

        st.warning(
            "Reported families and functional evidence "
            "must be interpreted together with their "
            "review and biological validation status."
        )

    with tabs[3]:

        st.markdown(
            "#### Occurrence-level evolutionary evidence"
        )

        evolutionary = query(
            """
            SELECT *
            FROM domain_evolutionary_search
            WHERE original_domain_id = ?
            """,
            (selected_id,)
        )

        st.dataframe(
            evolutionary,
            hide_index=True
        )

        st.markdown(
            "#### Nonredundant evolutionary evidence"
        )

        nr_evolutionary = query(
            """
            SELECT *
            FROM nonredundant_evolutionary_search
            WHERE nonredundant_a_id = ?
            """,
            (nr_id,)
        )

        st.dataframe(
            nr_evolutionary,
            hide_index=True
        )

        st.warning(
            "Provisional evolutionary classifications "
            "and placement affinities do not establish "
            "biological function or final approved "
            "subfamily assignments."
        )

