"""
AscoNRPS universal phylogenetic search interface.
"""

import pandas as pd
import streamlit as st

from phylogenetic_identifier_resolver_v1 import (
    resolve_identifier
)


INPUT_KEY = "phylo_universal_input"

SUBMITTED_KEY = "phylo_universal_submitted"

SELECTED_KEY = "phylo_universal_occurrence"

EXPORT_KEY = "main_phylo_download_prepared"


def clear_exports():

    st.session_state.pop(
        EXPORT_KEY,
        None
    )


def reset_selection():

    st.session_state.pop(
        SELECTED_KEY,
        None
    )

    clear_exports()


def load_example():

    example = "ASC_NR_A_0000018"

    st.session_state[INPUT_KEY] = example

    st.session_state[SUBMITTED_KEY] = example

    reset_selection()


def render_identifier_search():

    st.session_state.setdefault(
        SUBMITTED_KEY,
        "ASC_NR_A_0000025"
    )

    st.session_state.setdefault(
        INPUT_KEY,
        st.session_state[SUBMITTED_KEY]
    )

    st.button(
        "Load example domain",
        on_click=load_example,
        key="phylo_universal_example"
    )

    with st.form("phylo_universal_search_form"):

        identifier = st.text_input(
            "Protein accession, gene ID or A-domain identifier",
            key=INPUT_KEY,
            max_chars=200,
            placeholder="Example: XP_003715667.1"
        )

        submitted = st.form_submit_button(
            "Submit phylogenetic search",
            type="primary"
        )

    if submitted:

        st.session_state[SUBMITTED_KEY] = (
            identifier.strip()
        )

        reset_selection()

    identifier = st.session_state[
        SUBMITTED_KEY
    ]

    st.caption(
        "Accepts protein accessions, AscoNRPS protein keys, "
        "gene identifiers, original A-domain identifiers "
        "and nonredundant A-domain identifiers."
    )

    if not identifier:

        clear_exports()

        st.info(
            "Enter a protein, gene or A-domain identifier."
        )

        return None

    try:

        records = resolve_identifier(identifier)

    except Exception as error:

        clear_exports()

        st.error(
            f"Identifier resolution failed: {error}"
        )

        return None

    if not records:

        clear_exports()

        st.error(
            f"No matching A-domain records: {identifier}"
        )

        return None

    dataframe = pd.DataFrame(records)

    unique_domains = sorted(
        dataframe["nonredundant_a_id"].unique()
    )

    st.success(
        f"{len(records)} A-domain occurrence(s) found."
    )

    c1, c2 = st.columns(2)

    c1.metric(
        "Matching occurrences",
        len(records)
    )

    c2.metric(
        "Nonredundant A-domain sequences",
        len(unique_domains)
    )

    with st.expander(
        "Associated A-domain records",
        expanded=len(records) > 1
    ):

        st.dataframe(
            dataframe[
                [
                    "original_domain_id",
                    "nonredundant_a_id",
                    "protein_accession",
                    "gene_id",
                    "species",
                    "original_start",
                    "original_end",
                    "domain_length_aa"
                ]
            ],
            hide_index=True,
            width="stretch"
        )

    direct_nr_search = (
        len(unique_domains) == 1
        and identifier == unique_domains[0]
    )

    if direct_nr_search:

        query_id = unique_domains[0]

        st.caption(
            "Phylogenetic evidence is shared by "
            "occurrences linked to this identical "
            "nonredundant sequence."
        )

    elif len(records) == 1:

        query_id = records[0][
            "nonredundant_a_id"
        ]

    else:

        record_lookup = {
            record["original_domain_id"]: record
            for record in records
        }

        selected = st.selectbox(
            "Select A-domain occurrence for phylogenetic analysis",
            options=list(record_lookup),
            index=None,
            placeholder="Choose an A-domain occurrence",
            key=SELECTED_KEY,
            on_change=clear_exports
        )

        if selected is None:

            clear_exports()

            st.info(
                "Select an A-domain occurrence "
                "to display its phylogenetic evidence."
            )

            return None

        record = record_lookup[selected]

        query_id = record[
            "nonredundant_a_id"
        ]

        st.caption(
            f"Selected protein: {record['protein_accession']} "
            f"| Coordinates: "
            f"{record['original_start']}-"
            f"{record['original_end']}"
        )

    st.markdown(
        f"**Resolved nonredundant A-domain:** `{query_id}`"
    )

    st.caption(
        "Phylogenetic trees and scientific placement exports "
        "refer to this resolved nonredundant A-domain sequence."
    )

    return query_id
