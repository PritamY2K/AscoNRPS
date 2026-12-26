"""
AscoNRPS evolutionary evidence query engine.

Read-only access to historical classifications,
provisional assignments, phylogenetic evidence,
and conservative database candidates.
"""

from decimal import Decimal, InvalidOperation
import pandas as pd


LWR_TOLERANCE = Decimal("0.000000001")

FILTER_FIELDS = (
    "best_historical_label",
    "provisional_subfamily",
    "conservative_database_candidate",
    "placement_candidate_subfamily",
    "release_evidence_tier",
    "alignment_qc_status",
    "reference_readiness",
    "paired_label_status",
    "tree_c_evidence_available",
    "three_tree_evidence_available",
    "three_tree_concordance_tier",
    "final_label_approved"
)

SEARCH_FIELDS = (
    "nonredundant_a_id",
    "best_historical_label",
    "provisional_subfamily",
    "conservative_database_candidate",
    "placement_candidate_subfamily",
    "release_evidence_tier",
    "alignment_qc_status",
    "reference_readiness",
    "tree_a_internal_subfamily",
    "tree_a_internal_lwr_numeric",
    "tree_b_internal_subfamily",
    "tree_b_internal_lwr_numeric",
    "tree_c_internal_subfamily",
    "tree_c_internal_lwr",
    "tree_c_evidence_available",
    "three_tree_evidence_available",
    "three_tree_concordance_tier",
    "final_evolutionary_subfamily",
    "final_label_approved"
)


def normalize_lwr(raw):
    """
    Return a display value and numerical status.

    Never modify the stored evidence.
    Missing scores are not represented as zero.
    """

    if raw is None or pd.isna(raw):
        return None, "MISSING"

    try:
        value = Decimal(str(raw).strip())

    except (InvalidOperation, ValueError):
        return None, "NONNUMERIC"

    if not value.is_finite():
        return None, "NONFINITE"

    if Decimal("0") <= value <= Decimal("1"):
        return float(value), "EXACT_IN_RANGE"

    if (
        Decimal("1") < value
        <= Decimal("1") + LWR_TOLERANCE
    ):
        return 1.0, "UPPER_BOUND_DISPLAY_NORMALIZED"

    return None, "OUT_OF_RANGE"


def build_conditions(filters=None, identifier=None):
    """
    Construct parameterized conditions.

    Only permitted database fields can be filtered.
    """

    conditions = []
    parameters = []

    if identifier is not None:

        identifier = str(identifier).strip()

        if not identifier.startswith("ASC_NR_A_"):
            raise ValueError(
                "Expected a nonredundant A-domain identifier."
            )

        conditions.append("nonredundant_a_id = ?")
        parameters.append(identifier)

    for field, value in (filters or {}).items():

        if field not in FILTER_FIELDS:
            raise ValueError(
                f"Unsupported evolutionary filter: {field}"
            )

        if value is None:

            conditions.append(
                f'"{field}" IS NULL'
            )

        else:

            conditions.append(
                f'"{field}" = ?'
            )

            parameters.append(value)

    where = ""

    if conditions:

        where = " WHERE " + " AND ".join(conditions)

    return where, tuple(parameters)


def filter_options(query, field):
    """
    Return available category values and frequencies.
    """

    if field not in FILTER_FIELDS:

        raise ValueError(
            f"Unsupported filter: {field}"
        )

    return query(
        f"""
        SELECT
            "{field}" AS category,
            COUNT(*) AS records
        FROM nonredundant_evolutionary_search
        GROUP BY "{field}"
        ORDER BY records DESC, category
        """,
        ()
    )


def count_evolutionary_records(
    query,
    filters=None,
    identifier=None
):

    where, parameters = build_conditions(
        filters,
        identifier
    )

    result = query(
        """
        SELECT COUNT(*) AS records
        FROM nonredundant_evolutionary_search
        """ + where,
        parameters
    )

    return int(result.iloc[0]["records"])


def search_evolutionary_records(
    query,
    filters=None,
    identifier=None,
    limit=100,
    offset=0
):

    if not isinstance(limit, int):
        raise ValueError("Limit must be an integer.")

    if not isinstance(offset, int):
        raise ValueError("Offset must be an integer.")

    if not 1 <= limit <= 1000:
        raise ValueError("Limit must be 1–1000.")

    if offset < 0:
        raise ValueError("Offset must be nonnegative.")

    where, parameters = build_conditions(
        filters,
        identifier
    )

    columns = ", ".join(
        f'"{field}"'
        for field in SEARCH_FIELDS
    )

    sql = (
        "SELECT " + columns
        + " FROM nonredundant_evolutionary_search"
        + where
        + " ORDER BY nonredundant_a_id"
        + " LIMIT ? OFFSET ?"
    )

    results = query(
        sql,
        parameters + (limit, offset)
    )

    return results


def retrieve_evolutionary_detail(query, identifier):

    where, parameters = build_conditions(
        identifier=identifier
    )

    result = query(
        """
        SELECT *
        FROM nonredundant_evolutionary_search
        """ + where,
        parameters
    )

    if len(result) > 1:

        raise RuntimeError(
            "Duplicate evolutionary identity."
        )

    return result


def retrieve_occurrence_context(query, identifier):

    _, parameters = build_conditions(
        identifier=identifier
    )

    return query(
        """
        SELECT
            d.original_domain_id,
            d.nonredundant_A_id,
            d.protein_key,
            p.protein_accession,
            p.gene_id,
            e.species,
            e."class" AS fungal_class,
            d.original_start,
            d.original_end,
            e.original_domain_database_candidate,
            e.original_domain_review_flags,
            e.final_label_approved
        FROM domain_occurrence AS d
        JOIN protein AS p
            ON d.protein_key = p.protein_key
        JOIN domain_evolutionary_search AS e
            ON d.original_domain_id = e.original_domain_id
        WHERE d.nonredundant_A_id = ?
        ORDER BY
            d.protein_key,
            d.original_start,
            d.original_domain_id
        """,
        parameters
    )


def retrieve_tree_c_source(query, identifier):

    _, parameters = build_conditions(
        identifier=identifier
    )

    return query(
        """
        SELECT *
        FROM tree_c_placement_evidence
        WHERE nonredundant_a_id = ?
        """,
        parameters
    )


def retrieve_three_tree_source(query, identifier):

    _, parameters = build_conditions(
        identifier=identifier
    )

    return query(
        """
        SELECT *
        FROM three_tree_evolutionary_evidence
        WHERE nonredundant_a_id = ?
        """,
        parameters
    )


def prepare_placement_display(record):

    definitions = [
        (
            "Tree A",
            "tree_a_internal_subfamily",
            "tree_a_internal_lwr_numeric"
        ),
        (
            "Tree B",
            "tree_b_internal_subfamily",
            "tree_b_internal_lwr_numeric"
        ),
        (
            "Tree C",
            "tree_c_internal_subfamily",
            "tree_c_internal_lwr"
        )
    ]

    rows = []

    for tree, label_field, score_field in definitions:

        raw = record[score_field]

        display, status = normalize_lwr(raw)

        rows.append({
            "tree": tree,
            "internal_subfamily": record[label_field],
            "raw_lwr":
                None if pd.isna(raw) else str(raw),
            "display_lwr": display,
            "numerical_status": status
        })

    return pd.DataFrame(rows)
