"""
AscoNRPS v1.0
Functional evidence query engine.

Occurrence-level and nonredundant sequence-level searches.
Read-only, parameterized SQL.
No new functional classifications.
"""

from contextlib import closing

import pandas as pd

from phylogenetic_identifier_resolver_v1 import (
    open_readonly
)


OCCURRENCE_FILTERS = {
    "historical_domain_family": "historical_domain_family",
    "historical_parent_family": "historical_parent_family",
    "reported_family": "reported_family",
    "reported_family_status": "reported_family_status",
    "historical_parent_architecture_confidence":
        "historical_parent_architecture_confidence",
    "historical_alignment_qc": "historical_alignment_qc",
    "step13_review_population": "step13_review_population",
    "comparator_information_status":
        "comparator_information_status",
    "annotation_disposition": "annotation_disposition",
    "step14_review_flags": "step14_review_flags",
    "independent_functional_validation":
        "independent_functional_validation",
    "new_functional_label": "new_functional_label",
    "biological_function_confirmed":
        "biological_function_confirmed",
    "species": "species",
    "fungal_class": "class",
    "assembly": "assembly"
}


SEQUENCE_FILTERS = {
    "family_context_status": "family_context_status",
    "new_sequence_level_functional_label":
        "new_sequence_level_functional_label"
}


REVIEW_FLAGS = (
    "ALIGNMENT_QC_REVIEW",
    "INTENSIVE_EVIDENCE_REVIEW",
    "PARENT_ARCHITECTURE_REVIEW",
    "NO_RESOLVED_A_PCP_UNIT",
    "HISTORICAL_FAMILY_REVIEW"
)


def require(condition, message):

    if not condition:

        raise ValueError(message)


def execute_query(sql, parameters=()):

    with closing(open_readonly()) as connection:

        return pd.read_sql_query(
            sql,
            connection,
            params=parameters
        )


def pagination(limit, offset):

    require(
        type(limit) is int
        and 1 <= limit <= 1000,
        "Limit must be an integer from 1 to 1000."
    )

    require(
        type(offset) is int
        and offset >= 0,
        "Offset must be a nonnegative integer."
    )


def build_conditions(
    filters,
    allowed,
    alias
):

    clauses = []
    parameters = []

    for field, value in (filters or {}).items():

        require(
            field in allowed,
            f"Unsupported filter: {field}"
        )

        column = (
            f'{alias}."{allowed[field]}"'
        )

        if value is None:

            clauses.append(
                f"{column} IS NULL"
            )

        else:

            clauses.append(
                f"{column} = ?"
            )

            parameters.append(value)

    return clauses, parameters


def occurrence_conditions(
    identifier=None,
    filters=None,
    review_flag=None
):

    clauses, parameters = build_conditions(
        filters,
        OCCURRENCE_FILTERS,
        "f"
    )

    if identifier is not None:

        require(
            isinstance(identifier, str),
            "Identifier must be text."
        )

        identifier = identifier.strip()

        require(
            bool(identifier),
            "Identifier cannot be empty."
        )

        clauses.append("""
            (
                f.original_domain_id = ?
                OR f.nonredundant_a_id = ?
                OR f.protein_key = ?
                OR f.gene_id = ?
                OR substr(
                    f.protein_key,
                    instr(f.protein_key, '|') + 1
                ) = ?
            )
        """)

        parameters.extend(
            [identifier] * 5
        )

    if review_flag is not None:

        require(
            review_flag in REVIEW_FLAGS
            or review_flag == "",
            "Unsupported individual review flag."
        )

        if review_flag == "":

            clauses.append(
                "f.step14_review_flags = ''"
            )

        else:

            clauses.append("""
                instr(
                    ';'
                    || COALESCE(f.step14_review_flags, '')
                    || ';',
                    ';' || ? || ';'
                ) > 0
            """)

            parameters.append(review_flag)

    where = (
        " AND ".join(clauses)
        if clauses
        else "1 = 1"
    )

    return where, parameters


def search_occurrences(
    identifier=None,
    filters=None,
    review_flag=None,
    limit=100,
    offset=0
):

    pagination(limit, offset)

    where, parameters = occurrence_conditions(
        identifier,
        filters,
        review_flag
    )

    sql = f"""
        SELECT

            f.*,

            substr(
                f.protein_key,
                instr(f.protein_key, '|') + 1
            ) AS protein_accession,

            f."class" AS fungal_class,

            f.original_end - f.original_start + 1
                AS domain_length_aa

        FROM domain_functional_search AS f

        WHERE {where}

        ORDER BY f.original_domain_id

        LIMIT ? OFFSET ?
    """

    return execute_query(
        sql,
        parameters + [limit, offset]
    )


def count_occurrences(
    identifier=None,
    filters=None,
    review_flag=None
):

    where, parameters = occurrence_conditions(
        identifier,
        filters,
        review_flag
    )

    sql = f"""
        SELECT COUNT(*) AS records

        FROM domain_functional_search AS f

        WHERE {where}
    """

    return int(
        execute_query(
            sql,
            parameters
        ).iloc[0]["records"]
    )


def sequence_query_components(
    identifier=None,
    occurrence_filters=None,
    sequence_filters=None,
    review_flag=None
):

    occurrence_where, parameters = (
        occurrence_conditions(
            identifier,
            occurrence_filters,
            review_flag
        )
    )

    sequence_clauses, sequence_parameters = (
        build_conditions(
            sequence_filters,
            SEQUENCE_FILTERS,
            "n"
        )
    )

    sequence_where = (
        " AND ".join(sequence_clauses)
        if sequence_clauses
        else "1 = 1"
    )

    cte = f"""
        WITH matching AS (

            SELECT

                f.nonredundant_a_id,

                COUNT(*) AS matching_occurrences,

                COUNT(DISTINCT f.protein_key)
                    AS matching_parent_proteins

            FROM domain_functional_search AS f

            WHERE {occurrence_where}

            GROUP BY f.nonredundant_a_id
        )
    """

    source = f"""
        FROM nonredundant_functional_search AS n

        JOIN matching AS m
          ON n.nonredundant_a_id
            = m.nonredundant_a_id

        WHERE {sequence_where}
    """

    return (
        cte,
        source,
        parameters + sequence_parameters
    )


def search_sequences(
    identifier=None,
    occurrence_filters=None,
    sequence_filters=None,
    review_flag=None,
    limit=100,
    offset=0
):

    pagination(limit, offset)

    cte, source, parameters = (
        sequence_query_components(
            identifier,
            occurrence_filters,
            sequence_filters,
            review_flag
        )
    )

    sql = f"""
        {cte}

        SELECT

            n.*,

            m.matching_occurrences,

            m.matching_parent_proteins

        {source}

        ORDER BY n.nonredundant_a_id

        LIMIT ? OFFSET ?
    """

    return execute_query(
        sql,
        parameters + [limit, offset]
    )


def count_sequences(
    identifier=None,
    occurrence_filters=None,
    sequence_filters=None,
    review_flag=None
):

    cte, source, parameters = (
        sequence_query_components(
            identifier,
            occurrence_filters,
            sequence_filters,
            review_flag
        )
    )

    sql = f"""
        {cte}

        SELECT COUNT(*) AS records

        {source}
    """

    return int(
        execute_query(
            sql,
            parameters
        ).iloc[0]["records"]
    )


def filter_distribution(scope, field):

    if scope == "occurrence":

        allowed = OCCURRENCE_FILTERS
        table = "domain_functional_search"

    elif scope == "sequence":

        allowed = SEQUENCE_FILTERS
        table = "nonredundant_functional_search"

    else:

        raise ValueError(
            "Unsupported record scope."
        )

    require(
        field in allowed,
        f"Unsupported filter: {field}"
    )

    column = allowed[field]

    sql = f"""
        SELECT
            "{column}" AS category,
            COUNT(*) AS records
        FROM "{table}"
        GROUP BY "{column}"
        ORDER BY records DESC, category
    """

    return execute_query(sql)


def review_flag_distribution():

    records = []

    for flag in REVIEW_FLAGS:

        records.append({
            "review_flag": flag,
            "occurrences": count_occurrences(
                review_flag=flag
            )
        })

    records.append({
        "review_flag": "",
        "occurrences": count_occurrences(
            review_flag=""
        )
    })

    return pd.DataFrame(records)


def get_occurrence(original_domain_id):

    sql = """
        SELECT

            f.*,

            substr(
                f.protein_key,
                instr(f.protein_key, '|') + 1
            ) AS protein_accession,

            f."class" AS fungal_class,

            f.original_end - f.original_start + 1
                AS domain_length_aa

        FROM domain_functional_search AS f

        WHERE f.original_domain_id = ?
    """

    return execute_query(
        sql,
        [original_domain_id]
    )


def get_sequence_context(nonredundant_a_id):

    sequence = execute_query(
        """
        SELECT *
        FROM nonredundant_functional_search
        WHERE nonredundant_a_id = ?
        """,
        [nonredundant_a_id]
    )

    occurrences = execute_query(
        """
        SELECT

            f.*,

            substr(
                f.protein_key,
                instr(f.protein_key, '|') + 1
            ) AS protein_accession,

            f."class" AS fungal_class,

            f.original_end - f.original_start + 1
                AS domain_length_aa

        FROM domain_functional_search AS f

        WHERE f.nonredundant_a_id = ?

        ORDER BY
            f.protein_key,
            f.original_start,
            f.original_domain_id
        """,
        [nonredundant_a_id]
    )

    return sequence, occurrences
