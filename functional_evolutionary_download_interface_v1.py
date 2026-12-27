"""
AscoNRPS Step 18-F6-E2

Reusable scientific download interface.

Scientific exports are generated from submitted
search criteria and protected read-only sources.

No new functional or evolutionary labels assigned.
"""

from io import BytesIO

import hashlib
import json
import zipfile

import streamlit as st

from functional_evolutionary_fasta_export_v1 import (
    AuthenticSequenceSource
)

from functional_evolutionary_package_v1 import (
    build_scientific_package,
    verify_package
)


@st.cache_resource
def get_authentic_sequence_source():

    return AuthenticSequenceSource()


def export_signature(settings):

    content = json.dumps(

        settings,

        sort_keys=True,

        ensure_ascii=False,

        allow_nan=False

    ).encode("utf-8")

    return hashlib.sha256(content).hexdigest()


def render_scientific_downloads(

    engine,

    scope="occurrence",

    identifier=None,

    filters=None,

    review_flag=None,

    analytics=None,

    key_prefix="integrated_fe_download_v1"

):

    """
    Render downloads for the currently submitted
    search criteria.

    Parameters
    ----------
    engine:
        Validated IntegratedEvidenceEngine.

    scope:
        occurrence or sequence.

    identifier:
        Submitted identifier search.

    filters:
        Submitted scientific evidence filters.

    review_flag:
        Submitted review flag filter.

    analytics:
        Optional validated analytical specification.

    key_prefix:
        Unique Streamlit widget namespace.
    """

    if scope not in ("occurrence", "sequence"):

        raise ValueError(
            f"Invalid export scope: {scope}"
        )

    filters = dict(filters or {})

    identifier = (
        identifier.strip()
        if identifier
        else None
    )

    state_key = (
        key_prefix + "_prepared_package"
    )

    st.subheader("Scientific downloads")

    st.caption(
        "Prepare reproducible scientific exports "
        "from the submitted search criteria."
    )

    matching_occurrences = engine.count_occurrences(

        identifier=identifier,

        filters=filters,

        review_flag=review_flag

    )

    matching_sequences = engine.count_sequences(

        identifier=identifier,

        filters=filters,

        review_flag=review_flag

    )

    col1, col2 = st.columns(2)

    col1.metric(

        "Matching A-domain occurrences",

        f"{matching_occurrences:,}"

    )

    col2.metric(

        "Matching nonredundant sequences",

        f"{matching_sequences:,}"

    )

    st.caption(

        "Tabular counting unit: "

        + (

            "Original A-domain occurrences"

            if scope == "occurrence"

            else "Nonredundant A-domain sequences"

        )

    )

    if scope == "occurrence":

        context_label = st.radio(

            "FASTA occurrence context",

            [

                "Matching occurrences",

                "Complete occurrence context"

            ],

            key=key_prefix + "_context",

            help=(

                "Complete context includes every "
                "original occurrence belonging to "
                "the matching nonredundant sequences. "
                "The tabular evidence remains restricted "
                "to the submitted search."

            )

        )

        occurrence_context = (

            "complete"

            if context_label ==
            "Complete occurrence context"

            else "matching"

        )

    else:

        occurrence_context = "matching"

        st.caption(

            "Each matching nonredundant sequence "
            "is exported once. Complete occurrence "
            "context is retained in the associated "
            "evidence tables."

        )

    include_analytics = False

    include_static = False

    selected_analytics = None

    if analytics is not None:

        include_analytics = st.checkbox(

            "Include current comparative analytics",

            value=True,

            key=key_prefix + "_analytics"

        )

        if include_analytics:

            selected_analytics = dict(analytics)

            include_static = st.checkbox(

                "Include publication-quality PNG and SVG",

                value=False,

                key=key_prefix + "_static",

                help=(

                    "Static figure rendering can "
                    "increase preparation time."

                )

            )

    settings = {

        "scope": scope,

        "occurrence_context": occurrence_context,

        "identifier": identifier,

        "filters": filters,

        "review_flag": review_flag,

        "analytics": selected_analytics,

        "include_static": include_static

    }

    current_signature = export_signature(settings)

    previous = st.session_state.get(state_key)

    if previous is not None:

        if previous["signature"] != current_signature:

            del st.session_state[state_key]

            st.info(

                "Search or export settings changed. "
                "Prepare a new scientific package."

            )

    if (

        matching_occurrences == 0

        or matching_sequences == 0

    ):

        st.info(

            "No records match the submitted criteria. "
            "A reproducibility package can still be "
            "prepared for this empty search."

        )

    with st.expander("Scientific package contents"):

        st.markdown(

            """

- Integrated evidence in CSV and TSV formats
- Machine-readable JSON evidence records
- Authentic A-domain amino acid sequences
- Sequence checksum manifest
- Matching and complete occurrence contexts
- Scientific metadata and provenance
- Package-level SHA-256 checksums

            """

        )

        if include_analytics:

            st.markdown(

                "- Comparative analytics data tables\n"
                "- Interactive HTML figure\n"
                "- Plotly figure specification"

            )

            if include_static:

                st.markdown(

                    "- Publication-quality PNG figure\n"
                    "- Editable SVG vector figure"

                )

    if st.button(

        "Prepare scientific package",

        key=key_prefix + "_prepare",

        type="primary"

    ):

        # Never retain an older package if a
        # subsequent preparation attempt fails.

        st.session_state.pop(state_key, None)

        try:

            with st.spinner(

                "Preparing and verifying scientific package..."

            ):

                source = get_authentic_sequence_source()

                package, manifest = build_scientific_package(

                    engine=engine,

                    source=source,

                    **settings

                )

                verified = verify_package(package)

                if manifest != verified:

                    raise RuntimeError(

                        "Scientific package manifest mismatch"

                    )

                if (

                    manifest["matching_occurrences"]
                    != matching_occurrences

                    or

                    manifest["unique_sequences"]
                    != matching_sequences

                ):

                    raise RuntimeError(

                        "Export population does not match "
                        "the submitted search"

                    )

                st.session_state[state_key] = {

                    "signature": current_signature,

                    "package": package,

                    "manifest": verified,

                    "sha256": hashlib.sha256(
                        package
                    ).hexdigest()

                }

        except Exception as error:

            st.error(

                "Scientific package preparation failed: "
                + str(error)

            )

    result = st.session_state.get(state_key)

    if result is not None:

        if result["signature"] != current_signature:

            st.session_state.pop(state_key, None)

            return

        package = result["package"]

        manifest = result["manifest"]

        st.success(

            "Scientific package prepared and "
            "integrity verified."

        )

        c1, c2, c3 = st.columns(3)

        c1.metric(

            "Tabular records",

            f"{manifest['tabular_records']:,}"

        )

        c2.metric(

            "FASTA records",

            f"{manifest['fasta_records']:,}"

        )

        c3.metric(

            "Complete context",

            f"{manifest['complete_context_occurrences']:,}"

        )

        st.caption(

            f"Package size: "
            f"{len(package) / 1_000_000:.2f} MB"

        )

        filename = (

            "AscoNRPS_scientific_"

            + scope

            + "_"

            + current_signature[:12]

            + ".zip"

        )

        st.download_button(

            "Download complete scientific package",

            data=package,

            file_name=filename,

            mime="application/zip",

            key=key_prefix + "_download_zip"

        )

        with st.expander("Download individual files"):

            with zipfile.ZipFile(

                BytesIO(package)

            ) as archive:

                files = sorted(archive.namelist())

                selected = st.selectbox(

                    "Select scientific export file",

                    options=files,

                    key=(

                        key_prefix

                        + "_member_"

                        + current_signature[:12]

                    )

                )

                content = archive.read(selected)

            extension = selected.rsplit(".", 1)[-1]

            mime = {

                "csv": "text/csv",

                "tsv": "text/tab-separated-values",

                "faa": "text/plain",

                "json": "application/json",

                "html": "text/html",

                "png": "image/png",

                "svg": "image/svg+xml",

                "txt": "text/plain"

            }.get(

                extension,

                "application/octet-stream"

            )

            st.download_button(

                "Download selected file",

                data=content,

                file_name=selected.rsplit("/", 1)[-1],

                mime=mime,

                key=key_prefix + "_download_member"

            )

        with st.expander("Package provenance and checksums"):

            st.caption("Complete package SHA-256")

            st.code(

                result["sha256"],

                language=None

            )

            st.json(manifest)

        if st.button(

            "Clear prepared package",

            key=key_prefix + "_clear"

        ):

            st.session_state.pop(state_key, None)

            st.rerun()

    st.caption(

        "Research-use computational evidence. "
        "No new biological function or final evolutionary "
        "classification is approved by these exports. "
        "Scientific dataset published at https://doi.org/10.5281/zenodo.25678462. Reuse is subject to applicable licenses and attribution."

    )
