"""
AscoNRPS v1.0

Step 18-E5-R1-D4-C2-A
Scientific phylogenetic download interface.

All protected scientific databases remain read-only.
Publication rendering is performed only on demand.
"""

from io import BytesIO
import hashlib
import json
import zipfile

import streamlit as st

from phylogenetic_query_export_v1 import (
    build_query_exports,
    verify_sources
)

from phylogenetic_static_export_v1 import (
    make_static_figures
)


MIME_TYPES = {
    ".html": "text/html",
    ".png": "image/png",
    ".svg": "image/svg+xml",
    ".nwk": "text/plain",
    ".jplace": "application/json",
    ".tsv": "text/tab-separated-values",
    ".json": "application/json",
    ".txt": "text/plain",
    ".zip": "application/zip"
}


def require(condition, message):

    if not condition:
        raise RuntimeError(message)


def sha_bytes(data):

    return hashlib.sha256(data).hexdigest()


def make_checksum_manifest(files):

    return "".join(
        f"{sha_bytes(content)}  {name}\n"
        for name, content in sorted(files.items())
        if name != "SHA256SUMS.txt"
    ).encode("utf-8")


def make_zip_package(files):

    buffer = BytesIO()

    with zipfile.ZipFile(
        buffer,
        mode="w",
        compression=zipfile.ZIP_DEFLATED,
        compresslevel=6
    ) as archive:

        for name, content in sorted(files.items()):

            archive.writestr(
                name,
                content
            )

    return buffer.getvalue()


def validate_download_package(files, package):

    require(
        "SHA256SUMS.txt" in files,
        "Checksum manifest missing."
    )

    with zipfile.ZipFile(
        BytesIO(package)
    ) as archive:

        require(
            archive.testzip() is None,
            "ZIP integrity failure."
        )

        require(
            len(archive.namelist()) == len(files),
            "ZIP file count mismatch."
        )

        require(
            set(archive.namelist()) == set(files),
            "ZIP content mismatch."
        )

        for name, content in files.items():

            require(
                archive.read(name) == content,
                f"Content mismatch: {name}"
            )

    expected = make_checksum_manifest(files)

    require(
        files["SHA256SUMS.txt"] == expected,
        "Checksum manifest mismatch."
    )

    return True


def prepare_downloads(
    query_id,
    tree_id,
    fig,
    summary,
    layout="Circular",
    top_n=5,
    minimum_lwr=0.0,
    show_labels=False,
    include_zero_weight=False,
    include_static=True
):

    require(
        summary["status"] in {
            "AVAILABLE",
            "NO_PRIMARY_PLACEMENT"
        },
        "Query is not eligible for export."
    )

    require(
        verify_sources(),
        "Protected database verification failed."
    )

    scientific_files, _, scientific_meta = (
        build_query_exports(
            query_id=query_id,
            tree_id=tree_id,
            layout=layout,
            top_n=top_n,
            minimum_lwr=minimum_lwr,
            show_labels=show_labels,
            include_zero_weight=include_zero_weight
        )
    )

    require(
        scientific_meta["placement_status"]
        == summary["status"],
        "Placement status mismatch."
    )

    require(
        scientific_meta["displayed_placements"]
        == summary["displayed_placements"],
        "Displayed placement count mismatch."
    )

    files = dict(scientific_files)

    original_scientific_files = {
        name: content
        for name, content in files.items()
        if name != "SHA256SUMS.txt"
    }

    prefix = (
        f"{tree_id}_{query_id}_{layout.lower()}"
    )

    if include_static:

        png, svg, static_meta = (
            make_static_figures(
                fig,
                layout
            )
        )

        require(
            isinstance(png, bytes),
            "PNG output is not bytes."
        )

        require(
            isinstance(svg, bytes),
            "SVG output is not bytes."
        )

        require(
            png.startswith(b"\x89PNG\r\n\x1a\n"),
            "Invalid PNG signature."
        )

        additions = {
            f"{prefix}.png": png,
            f"{prefix}.svg": svg,
            "static_export_metadata.json":
                json.dumps(
                    static_meta,
                    indent=2,
                    default=str
                ).encode("utf-8")
        }

        require(
            not set(additions).intersection(files),
            "Unexpected export filename collision."
        )

        files.update(additions)

    for name, content in original_scientific_files.items():

        require(
            files[name] == content,
            f"Original scientific file modified: {name}"
        )

    bundle_metadata = {
        "application": "AscoNRPS v1.0",
        "stage": "18-E5-R1-D4-C2-A",
        "query_id": query_id,
        "tree_id": tree_id,
        "layout": layout,
        "top_n": top_n,
        "minimum_lwr": minimum_lwr,
        "show_labels": show_labels,
        "include_zero_weight": include_zero_weight,
        "include_static_figures": include_static,
        "placement_status":
            scientific_meta["placement_status"],
        "retained_placement_rows":
            scientific_meta["retained_placement_rows"],
        "displayed_placements":
            scientific_meta["displayed_placements"],
        "complete_primary_evidence_preserved": True,
        "source_databases_modified": False,
        "public_redistribution_approved": False,
        'public_source_dataset_status': 'PUBLISHED',
        'public_source_dataset_doi': '10.5281/zenodo.25678462',
        'redistribution_notice': 'Eligible original scientific data are released under CC BY 4.0. Third-party rights, source licenses and attribution requirements remain applicable. The legacy redistribution Boolean is not a determination of public dataset accessibility.',
    }

    require(
        "download_bundle_metadata.json" not in files,
        "Metadata filename collision."
    )

    files["download_bundle_metadata.json"] = (
        json.dumps(
            bundle_metadata,
            indent=2
        ).encode("utf-8")
    )

    files["SHA256SUMS.txt"] = (
        make_checksum_manifest(files)
    )

    package = make_zip_package(files)

    require(
        validate_download_package(
            files,
            package
        ),
        "Download package validation failed."
    )

    require(
        verify_sources(),
        "Final database verification failed."
    )

    return files, package, bundle_metadata


def render_scientific_downloads(
    query_id,
    tree_id,
    fig,
    summary,
    layout="Circular",
    top_n=5,
    minimum_lwr=0.0,
    show_labels=False,
    include_zero_weight=False,
    key_prefix="phylo_download"
):

    if summary["status"] not in {
        "AVAILABLE",
        "NO_PRIMARY_PLACEMENT"
    }:

        return

    st.subheader("Scientific downloads")

    st.caption(
        "Downloadable primary placement evidence "
        "is independent of visual display filters."
    )

    if summary["status"] == "NO_PRIMARY_PLACEMENT":

        st.info(
            "Primary placement evidence is unavailable. "
            "Reference-tree and visualization exports "
            "remain available."
        )

    include_static = st.checkbox(
        "Include high-resolution publication figures "
        "(PNG and SVG)",
        value=True,
        key=f"{key_prefix}_static"
    )

    signature = (
        query_id,
        tree_id,
        layout,
        top_n,
        minimum_lwr,
        show_labels,
        include_zero_weight,
        include_static
    )

    state_key = f"{key_prefix}_prepared"

    saved = st.session_state.get(state_key)

    if saved is not None:

        if saved["signature"] != signature:

            st.session_state.pop(
                state_key,
                None
            )

    if st.button(
        "Prepare scientific downloads",
        type="primary",
        key=f"{key_prefix}_prepare"
    ):

        st.session_state.pop(
            state_key,
            None
        )

        with st.spinner(
            "Preparing and validating scientific exports..."
        ):

            try:

                files, package, metadata = (
                    prepare_downloads(
                        query_id=query_id,
                        tree_id=tree_id,
                        fig=fig,
                        summary=summary,
                        layout=layout,
                        top_n=top_n,
                        minimum_lwr=minimum_lwr,
                        show_labels=show_labels,
                        include_zero_weight=include_zero_weight,
                        include_static=include_static
                    )
                )

                st.session_state[state_key] = {
                    "signature": signature,
                    "files": files,
                    "package": package,
                    "metadata": metadata
                }

            except Exception as error:

                st.error(
                    f"Export preparation failed: {error}"
                )

                return

    saved = st.session_state.get(state_key)

    if saved is None:

        st.caption(
            "Select Prepare scientific downloads "
            "to generate the export files."
        )

        return

    files = saved["files"]
    metadata = saved["metadata"]

    st.success(
        f"{len(files)} scientific export files prepared."
    )

    c1, c2, c3 = st.columns(3)

    c1.metric(
        "Retained placement rows",
        metadata["retained_placement_rows"]
    )

    c2.metric(
        "Displayed placements",
        metadata["displayed_placements"]
    )

    c3.metric(
        "Package size",
        f"{len(saved['package']) / 1024**2:.2f} MB"
    )

    st.download_button(
        "Download complete scientific package (ZIP)",
        data=saved["package"],
        file_name=(
            f"AscoNRPS_{tree_id}_{query_id}_"
            f"{layout.lower()}_scientific.zip"
        ),
        mime="application/zip",
        type="primary",
        key=f"{key_prefix}_zip"
    )

    from pathlib import Path

    with st.expander(
        "Download individual scientific files",
        expanded=True
    ):

        columns = st.columns(3)

        for index, (name, content) in enumerate(
            sorted(files.items())
        ):

            suffix = Path(name).suffix.lower()

            with columns[index % 3]:

                st.download_button(
                    f"Download {suffix.upper().lstrip('.')}",
                    data=content,
                    file_name=name,
                    mime=MIME_TYPES.get(
                        suffix,
                        "application/octet-stream"
                    ),
                    key=f"{key_prefix}_file_{index}",
                    help=name
                )

                st.caption(name)

    st.caption(
        "Public scientific release. "
        "Computational evidence only. "
        "Scientific dataset published at https://doi.org/10.5281/zenodo.25678462. Reuse is subject to applicable licenses and attribution."
    )
