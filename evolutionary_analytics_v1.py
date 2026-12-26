"""
AscoNRPS comparative evolutionary analytics.

Separates globally nonredundant sequences,
original domain occurrences, and taxon-specific
distinct sequence populations.
"""

import pandas as pd
import plotly.express as px


ANALYTICAL_FIELDS = (
    "best_historical_label",
    "provisional_subfamily",
    "conservative_database_candidate",
    "placement_candidate_subfamily",
    "release_evidence_tier",
    "alignment_qc_status",
    "three_tree_concordance_tier",
    "reference_readiness"
)


CATEGORY_COLORS = {
    "SF00": "#A7A49A",
    "SF01": "#527FA3",
    "SF02": "#9D6580",
    "SF03": "#5C9E91",
    "SF04": "#B68C50",
    "SF05": "#8876A0",
    "SF06": "#BD795B",
    "SF07": "#719EAE",
    "SF08": "#7A9E58",
    "SF09": "#526846",
    "SF10": "#9B7942"
}


def validate_field(field):

    if field not in ANALYTICAL_FIELDS:

        raise ValueError(
            f"Unsupported analytical field: {field}"
        )


def display_category(value):

    if pd.isna(value):

        return "(SQL NULL)"

    if value == "":

        return "(Empty string)"

    return str(value)


def classification_distribution(
    query,
    field,
    population="sequence"
):

    validate_field(field)

    if population == "sequence":

        source = (
            "nonredundant_evolutionary_search n"
        )

    elif population == "occurrence":

        source = """
            domain_occurrence d
            JOIN nonredundant_evolutionary_search n
            ON d.nonredundant_A_id
               = n.nonredundant_a_id
        """

    else:

        raise ValueError(
            "Unsupported population definition."
        )

    result = query(
        f"""
        SELECT
            n."{field}" AS category,
            COUNT(*) AS records
        FROM {source}
        GROUP BY n."{field}"
        ORDER BY records DESC, category
        """,
        ()
    )

    total = int(result["records"].sum())

    result["category_display"] = (
        result["category"].map(display_category)
    )

    result["percentage"] = (
        result["records"] / total * 100
    )

    result["population"] = population

    return result


def taxonomic_distribution(
    query,
    field,
    rank="class",
    population="occurrence"
):

    validate_field(field)

    rank_fields = {
        "class": 'e."class"',
        "species": "e.species"
    }

    if rank not in rank_fields:

        raise ValueError(
            "Unsupported taxonomic rank."
        )

    if population == "occurrence":

        count_expression = "COUNT(*)"

    elif population == "sequence":

        count_expression = (
            "COUNT(DISTINCT n.nonredundant_a_id)"
        )

    else:

        raise ValueError(
            "Unsupported population definition."
        )

    taxon = rank_fields[rank]

    result = query(
        f"""
        SELECT
            {taxon} AS taxon,
            n."{field}" AS category,
            {count_expression} AS records
        FROM domain_evolutionary_search e
        JOIN nonredundant_evolutionary_search n
          ON e.nonredundant_a_id
             = n.nonredundant_a_id
        GROUP BY
            {taxon},
            n."{field}"
        ORDER BY
            taxon,
            records DESC,
            category
        """,
        ()
    )

    result["taxon_display"] = (
        result["taxon"].map(display_category)
    )

    result["category_display"] = (
        result["category"].map(display_category)
    )

    result["taxon_total"] = (
        result.groupby(
            "taxon_display",
            dropna=False
        )["records"].transform("sum")
    )

    result["within_taxon_pct"] = (
        result["records"]
        / result["taxon_total"]
        * 100
    )

    result["population"] = population

    return result


def build_classification_figure(
    distribution,
    field
):

    validate_field(field)

    population = distribution[
        "population"
    ].iloc[0]

    population_label = (
        "Nonredundant sequences"
        if population == "sequence"
        else "Original domain occurrences"
    )

    plot_data = distribution.sort_values(
        "records",
        ascending=True
    )

    fig = px.bar(
        plot_data,
        x="records",
        y="category_display",
        color="category_display",
        orientation="h",
        color_discrete_map=CATEGORY_COLORS,
        hover_data={
            "percentage": ":.2f",
            "category_display": False
        },
        labels={
            "category_display": "Category",
            "records": population_label,
            "percentage": "Percentage"
        }
    )

    fig.update_layout(
        title=field.replace("_", " ").title(),
        showlegend=False,
        paper_bgcolor="#FAF8F2",
        plot_bgcolor="#FAF8F2",
        font_color="#30243E",
        height=max(
            320,
            len(plot_data) * 32 + 100
        )
    )

    return fig


def build_taxonomic_figure(
    distribution,
    field,
    top_n=12,
    percentage=True
):

    validate_field(field)

    if not isinstance(top_n, int):
        raise ValueError("top_n must be an integer.")

    if not 1 <= top_n <= 100:
        raise ValueError("top_n must be 1–100.")

    totals = (
        distribution.groupby(
            "taxon_display"
        )["records"]
        .sum()
        .reset_index()
        .sort_values(
            ["records", "taxon_display"],
            ascending=[False, True]
        )
    )

    selected = totals.head(top_n)[
        "taxon_display"
    ].tolist()

    plot_data = distribution[
        distribution["taxon_display"].isin(
            selected
        )
    ].copy()

    x_field = (
        "within_taxon_pct"
        if percentage
        else "records"
    )

    population = distribution[
        "population"
    ].iloc[0]

    count_label = (
        "Original domain occurrences"
        if population == "occurrence"
        else "Distinct sequences within taxon"
    )

    fig = px.bar(
        plot_data,
        x=x_field,
        y="taxon_display",
        color="category_display",
        orientation="h",
        barmode="stack",
        color_discrete_map=CATEGORY_COLORS,
        category_orders={
            "taxon_display": selected[::-1]
        },
        hover_data={
            "records": True,
            "taxon_total": True,
            "within_taxon_pct": ":.2f"
        },
        labels={
            "taxon_display": "Taxon",
            "category_display": "Category",
            "records": count_label,
            "within_taxon_pct":
                "Within-taxon percentage"
        }
    )

    fig.update_layout(
        title=(
            f"{field.replace('_', ' ').title()}"
            f" — {len(selected)} taxa by population"
        ),
        paper_bgcolor="#FAF8F2",
        plot_bgcolor="#FAF8F2",
        font_color="#30243E",
        height=max(
            380,
            len(selected) * 34 + 130
        ),
        legend_title_text="Category"
    )

    if percentage:

        fig.update_xaxes(range=[0, 100])

    return fig, plot_data
