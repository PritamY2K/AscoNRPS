"""
AscoNRPS v1.0
Interactive Comparative Functional Analytics Interface

Step 18-F4-D1

Read-only catalogue analytics.
No database modifications.
"""

import streamlit as st

from phylogenetic_query_export_v1 import (
    verify_sources
)

from functional_evidence_analytics_v1 import (
    FunctionalAnalytics,
    OCCURRENCE_FIELDS
)

from functional_evidence_visualization_v1 import (
    display_label,
    classification_figure,
    family_disposition_figure,
    taxonomic_figure,
    review_flag_frequency_figure,
    review_flag_combination_figure,
    review_flag_cooccurrence_figure,
    architecture_qc_disposition_figure,
    sequence_context_figure,
    comparator_information_figure
)


PREFIX = "functional_analytics_v1"


ANALYSIS_OPTIONS = [
    "Historical family distribution",
    "Functional annotation disposition",
    "Taxonomic distribution",
    "Individual review flags",
    "Exact review flag combinations",
    "Review flag co-occurrence",
    "Architecture confidence and alignment QC",
    "Nonredundant sequence family context",
    "Multiple-family sequence investigation",
    "Comparator information availability",
    "Additional evidence distributions"
]


@st.cache_resource
def load_functional_analytics():

    if not verify_sources():

        raise RuntimeError(
            "Protected database verification failed."
        )

    return FunctionalAnalytics()


def counting_unit(key):

    return st.radio(
        "Counting unit",
        [
            "occurrence",
            "sequence_membership"
        ],
        format_func=lambda value: (
            "Original A-domain occurrences"
            if value == "occurrence"
            else "Nonredundant sequence memberships"
        ),
        horizontal=True,
        key=f"{PREFIX}_{key}_unit"
    )


def percentage_mode(key):

    return st.radio(
        "Display mode",
        ["Count", "Percentage"],
        horizontal=True,
        key=f"{PREFIX}_{key}_display"
    ) == "Percentage"


def show_population_warning(unit):

    if unit == "sequence_membership":

        st.info(
            "A nonredundant sequence may belong to more "
            "than one historical family or taxonomic "
            "context. Category memberships are not "
            "necessarily additive, and their percentages "
            "may sum to more than 100%."
        )


def show_figure(fig, key):

    # Display scientific notes outside the chart canvas.
    # This avoids clipping in tall interactive figures.

    notes = []

    remaining_annotations = []

    for annotation in fig.layout.annotations:

        if (
            annotation.yref == "paper"
            and annotation.y is not None
            and annotation.y < 0
        ):

            notes.append(
                str(annotation.text)
                .replace("<br>", "\n")
            )

        else:

            remaining_annotations.append(
                annotation
            )

    fig.layout.annotations = tuple(
        remaining_annotations
    )

    if fig.layout.showlegend is not False:

        fig.update_layout(
            legend=dict(
                orientation="h",
                x=0,
                y=-0.07,
                xanchor="left",
                yanchor="top"
            )
        )

    fig.update_layout(
        autosize=True,
        margin=dict(
            b=max(
                180,
                fig.layout.margin.b or 0
            )
        )
    )

    st.plotly_chart(
        fig,
        width="stretch",
        theme=None,
        key=f"{PREFIX}_{key}_figure",
        config={
            "displaylogo": False,
            "responsive": True,
            "scrollZoom": False,
            "toImageButtonOptions": {
                "format": "png",
                "scale": 2
            }
        }
    )

    for note in notes:

        st.caption(note)


def show_table(table, key):

    st.markdown("#### Underlying analytical data")

    st.dataframe(
        table,
        width="stretch",
        hide_index=True,
        key=f"{PREFIX}_{key}_table"
    )


def render_summary(engine):

    summary = engine.summary()

    cols = st.columns(4)

    cols[0].metric(
        "Original occurrences",
        f"{summary['original_occurrences']:,}"
    )

    cols[1].metric(
        "Unique sequences",
        f"{summary['nonredundant_sequences']:,}"
    )

    cols[2].metric(
        "Represented species",
        f"{summary['represented_species']:,}"
    )

    cols[3].metric(
        "Fungal classes",
        summary["represented_fungal_classes"]
    )

    cols = st.columns(3)

    cols[0].metric(
        "Architecture-supported occurrences",
        f"{summary['architecture_supported_occurrences']:,}"
    )

    cols[1].metric(
        "Review-required occurrences",
        f"{summary['review_required_occurrences']:,}"
    )

    cols[2].metric(
        "Independent functional validations recorded",
        summary["independently_validated_occurrences"]
    )

    st.caption(
        "These summaries describe the complete A-domain "
        "functional catalogue, independently of filters "
        "in the individual record search interface."
    )


def render_family_distribution(engine):

    unit = counting_unit("family")

    percentage = percentage_mode("family")

    show_population_warning(unit)

    fig = classification_figure(
        engine,
        field="reported_family",
        unit=unit,
        percentage=percentage
    )

    show_figure(fig, "family")

    table = engine.classification_distribution(
        "reported_family",
        unit=unit
    )

    c1, c2 = st.columns(2)

    c1.metric(
        "Catalogue denominator",
        f"{int(table['denominator'].iloc[0]):,}"
    )

    c2.metric(
        "Category records / memberships",
        f"{int(table['records'].sum()):,}"
    )

    show_table(table, "family")


def render_disposition(engine):

    percentage = percentage_mode(
        "disposition"
    )

    fig = family_disposition_figure(
        engine,
        percentage=percentage
    )

    show_figure(
        fig,
        "disposition"
    )

    table = engine.evidence_crosstab(
        "reported_family",
        "annotation_disposition"
    )

    table["total_occurrences"] = (
        table.sum(axis=1)
    )

    show_table(
        table.reset_index(),
        "disposition"
    )


def render_taxonomy(engine):

    taxon = st.radio(
        "Taxonomic level",
        ["fungal_class", "species"],
        format_func=lambda value: (
            "Fungal class"
            if value == "fungal_class"
            else "Species"
        ),
        horizontal=True,
        key=f"{PREFIX}_taxonomic_level"
    )

    field = st.selectbox(
        "Classification field",
        [
            "reported_family",
            "annotation_disposition",
            "historical_alignment_qc",
            "historical_parent_architecture_confidence",
            "comparator_information_status"
        ],
        format_func=display_label,
        key=f"{PREFIX}_taxonomy_field"
    )

    unit = counting_unit("taxonomy")

    percentage = percentage_mode("taxonomy")

    if taxon == "fungal_class":

        top_n = None

    else:

        top_n = st.selectbox(
            "Number of species to display",
            [5, 10, 12, 15, 20, 30],
            index=2,
            key=f"{PREFIX}_species_limit"
        )

        st.caption(
            "Species are ranked by the selected "
            "taxon population, not biological enrichment."
        )

    show_population_warning(unit)

    fig = taxonomic_figure(
        engine,
        taxon=taxon,
        field=field,
        unit=unit,
        percentage=percentage,
        top_n=top_n
    )

    metadata = dict(fig.layout.meta)

    show_figure(
        fig,
        "taxonomy"
    )

    c1, c2, c3 = st.columns(3)

    c1.metric(
        "Taxa displayed",
        metadata["displayed_taxa"]
    )

    c2.metric(
        "Available taxa",
        metadata["available_taxa"]
    )

    c3.metric(
        "Displayed category memberships",
        f"{metadata['displayed_memberships']:,}"
    )

    complete_table = engine.taxonomic_distribution(
        taxon=taxon,
        field=field,
        unit=unit
    )

    plotted_taxa = set(
        fig.data[0].y
    )

    displayed_table = complete_table[
        complete_table["taxon"].isin(
            plotted_taxa
        )
    ].copy()

    show_table(
        displayed_table,
        "taxonomy"
    )

    if len(plotted_taxa) < len(
        complete_table["taxon"].unique()
    ):

        with st.expander(
            "Complete taxonomic population"
        ):

            st.dataframe(
                complete_table,
                width="stretch",
                hide_index=True,
                key=f"{PREFIX}_taxonomy_complete_table"
            )


def render_review_flags(engine):

    fig = review_flag_frequency_figure(
        engine
    )

    show_figure(
        fig,
        "flags"
    )

    st.warning(
        "Review flags may overlap. Individual frequencies "
        "must not be summed as independent observations."
    )

    show_table(
        engine.flag_frequency(),
        "flags"
    )


def render_exact_combinations(engine):

    fig = review_flag_combination_figure(
        engine
    )

    show_figure(
        fig,
        "combinations"
    )

    table = engine.flag_combinations().copy()

    table.insert(
        0,
        "combination_id",
        [
            f"C{i:02d}"
            for i in range(
                1, len(table) + 1
            )
        ]
    )

    show_table(
        table,
        "combinations"
    )


def render_cooccurrence(engine):

    mode = st.radio(
        "Heatmap values",
        [
            "Shared occurrence count",
            "Conditional percentage"
        ],
        horizontal=True,
        key=f"{PREFIX}_cooccurrence_mode"
    )

    percentage = (
        mode == "Conditional percentage"
    )

    matrix = engine.flag_cooccurrence()

    fig = review_flag_cooccurrence_figure(
        engine,
        percentage=percentage
    )

    show_figure(
        fig,
        "cooccurrence"
    )

    if percentage:

        import numpy as np
        import pandas as pd

        denominator = pd.Series(
            np.diag(matrix.to_numpy()),
            index=matrix.index
        )

        displayed = (
            matrix.div(
                denominator,
                axis=0
            ) * 100
        )

        st.info(
            "Each cell represents the percentage of "
            "occurrences carrying the row flag that "
            "also carry the column flag. Conditional "
            "percentages are directional."
        )

    else:

        displayed = matrix

    show_table(
        displayed.rename_axis(
            "review_flag"
        ).reset_index(),
        "cooccurrence"
    )


def render_architecture_qc(engine):

    fig = architecture_qc_disposition_figure(
        engine
    )

    show_figure(
        fig,
        "architecture_qc"
    )

    st.info(
        "Alignment QC PASS is not equivalent to "
        "functional confirmation."
    )

    show_table(
        engine.architecture_qc_disposition(),
        "architecture_qc"
    )


def render_sequence_context(engine):

    fig = sequence_context_figure(
        engine
    )

    show_figure(
        fig,
        "sequence_context"
    )

    show_table(
        engine.sequence_context_distribution(),
        "sequence_context"
    )


def render_multiple_families(engine):

    sequences, occurrences = (
        engine.multiple_family_contexts()
    )

    c1, c2 = st.columns(2)

    c1.metric(
        "Multiple-family sequences",
        len(sequences)
    )

    c2.metric(
        "Associated original occurrences",
        len(occurrences)
    )

    st.warning(
        "Identical A-domain sequences occur in different "
        "historical parent-family contexts. This does "
        "not independently establish multifunctionality "
        "or substrate promiscuity."
    )

    st.markdown(
        "#### Nonredundant sequences"
    )

    st.dataframe(
        sequences,
        width="stretch",
        hide_index=True,
        key=f"{PREFIX}_multiple_sequences"
    )

    selected = st.selectbox(
        "Inspect nonredundant sequence",
        sorted(
            sequences["nonredundant_a_id"]
            .unique()
            .tolist()
        ),
        key=f"{PREFIX}_multiple_context_id"
    )

    context = occurrences[
        occurrences["nonredundant_a_id"]
        .eq(selected)
    ].copy()

    st.metric(
        "Complete associated occurrences",
        len(context)
    )

    show_table(
        context,
        "multiple_context"
    )


def render_comparator(engine):

    fig = comparator_information_figure(
        engine
    )

    show_figure(
        fig,
        "comparator"
    )

    show_table(
        engine.classification_distribution(
            "comparator_information_status",
            unit="occurrence"
        ),
        "comparator"
    )

    st.caption(
        "Comparator information availability does "
        "not independently establish biological function."
    )


def render_additional_distributions(engine):

    field = st.selectbox(
        "Evidence classification field",
        list(OCCURRENCE_FIELDS),
        format_func=display_label,
        key=f"{PREFIX}_additional_field"
    )

    unit = counting_unit("additional")

    percentage = percentage_mode("additional")

    show_population_warning(unit)

    fig = classification_figure(
        engine,
        field=field,
        unit=unit,
        percentage=percentage
    )

    show_figure(
        fig,
        "additional"
    )

    show_table(
        engine.classification_distribution(
            field,
            unit=unit
        ),
        "additional"
    )


RENDERERS = {
    "Historical family distribution":
        render_family_distribution,

    "Functional annotation disposition":
        render_disposition,

    "Taxonomic distribution":
        render_taxonomy,

    "Individual review flags":
        render_review_flags,

    "Exact review flag combinations":
        render_exact_combinations,

    "Review flag co-occurrence":
        render_cooccurrence,

    "Architecture confidence and alignment QC":
        render_architecture_qc,

    "Nonredundant sequence family context":
        render_sequence_context,

    "Multiple-family sequence investigation":
        render_multiple_families,

    "Comparator information availability":
        render_comparator,

    "Additional evidence distributions":
        render_additional_distributions
}


def render_functional_analytics():

    st.subheader(
        "Comparative functional and taxonomic analytics"
    )

    engine = load_functional_analytics()

    render_summary(engine)

    st.divider()

    analysis = st.selectbox(
        "Select comparative analysis",
        ANALYSIS_OPTIONS,
        key=f"{PREFIX}_analysis"
    )

    RENDERERS[analysis](engine)

    st.divider()

    st.caption(
        "AscoNRPS v1.0 · Public scientific release · "
        "Provisional computational evidence · "
        "No new functional labels assigned · "
        "Scientific dataset published at https://doi.org/10.5281/zenodo.25678462. Reuse is subject to applicable licenses and attribution."
    )

