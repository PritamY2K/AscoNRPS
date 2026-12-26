"""
AscoNRPS v1.0
Integrated Functional-Evolutionary Query Engine

Step 18-F5-B

Read-only evidence integration.
No new biological classifications.
"""

import pandas as pd

from functional_evidence_query_v1 import (
    execute_query
)


MISSING = "(Missing / NULL)"

EMPTY = "(Empty source value)"

IDENTITY = [
    "original_domain_id",
    "nonredundant_a_id",
    "protein_key",
    "sequence_sha256"
]

FUNCTIONAL_FIELDS = [
    "historical_domain_family",
    "historical_parent_family",
    "reported_family",
    "reported_family_status",
    "historical_parent_architecture_confidence",
    "historical_alignment_qc",
    "step13_review_population",
    "comparator_information_status",
    "annotation_disposition",
    "independent_functional_validation",
    "new_functional_label",
    "biological_function_confirmed"
]

EVOLUTIONARY_FIELDS = [
    "nearest_historical_label",
    "sequence_provisional_subfamily",
    "representative_evidence_category",
    "representative_release_evidence_tier",
    "representative_placement_candidate",
    "representative_database_candidate",
    "original_domain_database_candidate",
    "representative_reference_readiness",
    "reference_relationship",
    "original_qc",
    "final_evolutionary_subfamily",
    "final_label_approved"
]

COVERAGE_FIELDS = [
    "tree_c_evidence_available",
    "three_tree_evidence_available",
    "three_tree_concordance_tier",
    "paired_label_status"
]

CONTEXT_FIELDS = [
    "family_context_status",
    "distinct_historical_parent_families"
]

TAXONOMIC_FIELDS = [
    "species",
    "fungal_class",
    "assembly"
]

FILTER_FIELDS = set(
    FUNCTIONAL_FIELDS
    + EVOLUTIONARY_FIELDS
    + COVERAGE_FIELDS
    + CONTEXT_FIELDS
    + TAXONOMIC_FIELDS
)

ASSOCIATION_FIELDS = FILTER_FIELDS.copy()

REPRESENTATIVE_MAP = {
    "sequence_provisional_subfamily":
        "provisional_subfamily",

    "representative_release_evidence_tier":
        "release_evidence_tier",

    "representative_placement_candidate":
        "placement_candidate_subfamily",

    "representative_database_candidate":
        "conservative_database_candidate",

    "representative_reference_readiness":
        "reference_readiness"
}


def require(condition, message):

    if not condition:
        raise RuntimeError(message)


def display_categories(series):

    return (
        series.astype("object")
        .where(series.notna(), MISSING)
        .replace("", EMPTY)
    )


def validate_page(limit, offset):

    require(
        isinstance(limit, int)
        and not isinstance(limit, bool)
        and 1 <= limit <= 1000,

        "Page size must be an integer from 1 to 1000"
    )

    require(
        isinstance(offset, int)
        and not isinstance(offset, bool)
        and offset >= 0,

        "Offset must be a nonnegative integer"
    )


class IntegratedEvidenceEngine:

    def __init__(self):

        functional = execute_query(
            """
            SELECT
                original_domain_id,
                nonredundant_a_id,
                protein_key,
                sequence_sha256,
                original_start,
                original_end,
                gene_id,
                assembly,
                species,
                class AS fungal_class,
                historical_domain_family,
                historical_parent_family,
                reported_family,
                reported_family_status,
                historical_parent_architecture_confidence,
                historical_alignment_qc,
                step13_review_population,
                comparator_information_status,
                annotation_disposition,
                step14_review_flags,
                independent_functional_validation,
                new_functional_label,
                biological_function_confirmed
            FROM domain_functional_search
            """
        )

        evolutionary = execute_query(
            "SELECT * FROM domain_evolutionary_evidence"
        )

        nr_functional = execute_query(
            "SELECT * FROM nonredundant_functional_search"
        )

        nr_evolutionary = execute_query(
            "SELECT * FROM nonredundant_evolutionary_search"
        )

        for frame, identity, expected in [
            (functional, "original_domain_id", 15887),
            (evolutionary, "original_domain_id", 15887),
            (nr_functional, "nonredundant_a_id", 15571),
            (nr_evolutionary, "nonredundant_a_id", 15571)
        ]:

            require(
                len(frame) == expected,
                "Unexpected source population"
            )

            require(
                frame[identity].notna().all()
                and frame[identity].is_unique,
                "Invalid source identity"
            )

        require(
            not functional[IDENTITY].isna().any().any()
            and not evolutionary[IDENTITY].isna().any().any(),
            "Missing integrated identity field"
        )

        require(
            set(functional["original_domain_id"])
            == set(evolutionary["original_domain_id"]),
            "Occurrence identity population mismatch"
        )

        require(
            set(functional["nonredundant_a_id"])
            == set(nr_functional["nonredundant_a_id"])
            == set(nr_evolutionary["nonredundant_a_id"]),
            "Sequence identity population mismatch"
        )

        occurrence = functional.merge(
            evolutionary[
                IDENTITY
                + EVOLUTIONARY_FIELDS
                + [
                    "tree_a_internal_subfamily",
                    "tree_a_internal_lwr",
                    "tree_b_internal_subfamily",
                    "tree_b_internal_lwr",
                    "original_domain_review_flags",
                    "representative_integration_review_flags"
                ]
            ],
            on=IDENTITY,
            how="inner",
            validate="one_to_one",
            suffixes=(False, False)
        )

        require(
            len(occurrence) == 15887,
            "Integrated occurrence join mismatch"
        )

        # Preserve the unique nonredundant evidence row.

        sequence = nr_functional.merge(
            nr_evolutionary[
                ["nonredundant_a_id"]
                + COVERAGE_FIELDS
                + list(REPRESENTATIVE_MAP.values())
                + [
                    "tree_a_internal_subfamily",
                    "tree_a_internal_lwr",
                    "tree_b_internal_subfamily",
                    "tree_b_internal_lwr",
                    "tree_c_internal_subfamily",
                    "tree_c_internal_lwr",
                    "final_label_approved"
                ]
            ].rename(
                columns={
                    "final_label_approved":
                        "sequence_final_label_approved"
                }
            ),
            on="nonredundant_a_id",
            validate="one_to_one",
            suffixes=(False, False)
        )

        require(
            len(sequence) == 15571,
            "Integrated sequence join mismatch"
        )

        occurrence = occurrence.merge(
            sequence[
                ["nonredundant_a_id"]
                + COVERAGE_FIELDS
                + CONTEXT_FIELDS
            ],
            on="nonredundant_a_id",
            validate="many_to_one",
            suffixes=(False, False)
        )

        # Recheck the representative field equivalence
        # established in the source audit.

        comparison = occurrence.merge(
            nr_evolutionary[
                ["nonredundant_a_id"]
                + list(REPRESENTATIVE_MAP.values())
            ].rename(
                columns={
                    field: f"nr_evidence__{field}"
                    for field in REPRESENTATIVE_MAP.values()
                }
            ),
            on="nonredundant_a_id",
            validate="many_to_one",
            suffixes=(False, False)
        )

        for left_field, right_field in (
            REPRESENTATIVE_MAP.items()
        ):

            left = comparison[left_field]

            right = comparison[
                f"nr_evidence__{right_field}"
            ]

            equal = (
                left.eq(right).fillna(False)
                | (left.isna() & right.isna())
            )

            require(
                equal.all(),
                f"Representative evidence mismatch: {left_field}"
            )

        occurrence["protein_accession"] = (
            occurrence["protein_key"]
            .str.rsplit("|", n=1)
            .str[-1]
        )

        occurrence["domain_length_aa"] = (
            occurrence["original_end"].astype(int)
            - occurrence["original_start"].astype(int)
            + 1
        )

        require(
            occurrence["domain_length_aa"].gt(0).all(),
            "Invalid domain length"
        )

        require(
            occurrence["original_domain_id"].is_unique,
            "Duplicated integrated occurrence"
        )

        require(
            occurrence["nonredundant_a_id"].nunique() == 15571,
            "Integrated sequence population mismatch"
        )

        self._occurrences = occurrence.sort_values(
            "original_domain_id"
        ).reset_index(drop=True)

        self._sequences = sequence.sort_values(
            "nonredundant_a_id"
        ).reset_index(drop=True)

        self._complete_counts = (
            self._occurrences
            .groupby("nonredundant_a_id")
            .size()
        )

    def filter_records(
        self,
        identifier=None,
        filters=None,
        review_flag=None
    ):

        data = self._occurrences

        mask = pd.Series(
            True,
            index=data.index
        )

        if identifier is not None and str(identifier).strip():

            query = str(identifier).strip()

            identifier_fields = [
                "original_domain_id",
                "nonredundant_a_id",
                "protein_key",
                "protein_accession",
                "gene_id"
            ]

            matches = pd.Series(
                False,
                index=data.index
            )

            for field in identifier_fields:

                matches |= (
                    data[field].eq(query)
                    .fillna(False)
                )

            mask &= matches

        for field, value in (filters or {}).items():

            require(
                field in FILTER_FIELDS,
                f"Invalid integrated filter: {field}"
            )

            if value is None:

                mask &= data[field].isna()

            else:

                mask &= (
                    data[field].eq(value)
                    .fillna(False)
                )

        if review_flag is not None:

            # Empty string selects an explicitly empty
            # source flag field, not a missing value.

            if review_flag == "":

                mask &= (
                    data["step14_review_flags"]
                    .eq("")
                    .fillna(False)
                )

            else:

                flag = str(review_flag).strip()

                require(
                    flag != "",
                    "Invalid review flag"
                )

                mask &= (
                    data["step14_review_flags"]
                    .map(
                        lambda value: (
                            False if pd.isna(value)
                            else flag in {
                                token.strip()
                                for token in str(value).split(";")
                            }
                        )
                    )
                )

        return data.loc[mask].copy()

    def count_occurrences(
        self,
        identifier=None,
        filters=None,
        review_flag=None
    ):

        return len(
            self.filter_records(
                identifier,
                filters,
                review_flag
            )
        )

    def search_occurrences(
        self,
        identifier=None,
        filters=None,
        review_flag=None,
        limit=100,
        offset=0
    ):

        validate_page(limit, offset)

        return self.filter_records(
            identifier,
            filters,
            review_flag
        ).iloc[
            offset:offset + limit
        ].reset_index(drop=True)

    def count_sequences(
        self,
        identifier=None,
        filters=None,
        review_flag=None
    ):

        return int(
            self.filter_records(
                identifier,
                filters,
                review_flag
            )["nonredundant_a_id"].nunique()
        )

    def search_sequences(
        self,
        identifier=None,
        filters=None,
        review_flag=None,
        limit=100,
        offset=0
    ):

        validate_page(limit, offset)

        matched = self.filter_records(
            identifier,
            filters,
            review_flag
        )

        counts = (
            matched.groupby("nonredundant_a_id")
            .agg(
                matching_occurrences=(
                    "original_domain_id", "size"
                ),
                matching_parent_proteins=(
                    "protein_key", "nunique"
                )
            )
            .reset_index()
        )

        result = self._sequences.merge(
            counts,
            on="nonredundant_a_id",
            validate="one_to_one",
            how="inner"
        )

        result["complete_occurrences"] = (
            result["nonredundant_a_id"]
            .map(self._complete_counts)
        )

        return result.sort_values(
            "nonredundant_a_id"
        ).iloc[
            offset:offset + limit
        ].reset_index(drop=True)

    def sequence_context(
        self,
        nonredundant_a_id
    ):

        sequence = self._sequences.loc[
            self._sequences[
                "nonredundant_a_id"
            ].eq(nonredundant_a_id)
        ].copy()

        occurrences = self._occurrences.loc[
            self._occurrences[
                "nonredundant_a_id"
            ].eq(nonredundant_a_id)
        ].copy()

        return sequence, occurrences

    def filter_distribution(
        self,
        field,
        identifier=None,
        filters=None,
        review_flag=None
    ):

        require(
            field in FILTER_FIELDS,
            "Invalid distribution field"
        )

        data = self.filter_records(
            identifier,
            filters,
            review_flag
        )

        return (
            display_categories(data[field])
            .value_counts(dropna=False)
            .rename_axis("category")
            .reset_index(name="occurrences")
        )

    def summary(
        self,
        identifier=None,
        filters=None,
        review_flag=None
    ):

        data = self.filter_records(
            identifier,
            filters,
            review_flag
        )

        return {
            "occurrences": len(data),

            "unique_sequences": int(
                data["nonredundant_a_id"].nunique()
            ),

            "parent_proteins": int(
                data["protein_key"].nunique()
            ),

            "sequence_family_memberships": len(
                data[
                    [
                        "nonredundant_a_id",
                        "reported_family"
                    ]
                ].drop_duplicates()
            ),

            "represented_species": int(
                data["species"].nunique()
            ),

            "represented_classes": int(
                data["fungal_class"].nunique()
            )
        }

    def association(
        self,
        row_field,
        column_field,
        unit="occurrence",
        identifier=None,
        filters=None,
        review_flag=None
    ):

        require(
            row_field in ASSOCIATION_FIELDS,
            "Invalid association row field"
        )

        require(
            column_field in ASSOCIATION_FIELDS,
            "Invalid association column field"
        )

        require(
            row_field != column_field,
            "Association fields must be different"
        )

        require(
            unit in [
                "occurrence",
                "sequence_membership"
            ],
            "Invalid analytical counting unit"
        )

        source = self.filter_records(
            identifier,
            filters,
            review_flag
        )

        data = source[
            [
                "nonredundant_a_id",
                row_field,
                column_field
            ]
        ].copy()

        data[row_field] = display_categories(
            data[row_field]
        )

        data[column_field] = display_categories(
            data[column_field]
        )

        if unit == "sequence_membership":

            denominator = (
                data.drop_duplicates(
                    [
                        "nonredundant_a_id",
                        row_field
                    ]
                )
                .groupby(row_field)
                .size()
            )

            data = data.drop_duplicates(
                [
                    "nonredundant_a_id",
                    row_field,
                    column_field
                ]
            )

        else:

            denominator = (
                data.groupby(row_field).size()
            )

        counts = pd.crosstab(
            data[row_field],
            data[column_field]
        )

        percentages = (
            counts.div(
                denominator,
                axis=0
            ) * 100
        )

        metadata = {
            "row_field": row_field,
            "column_field": column_field,
            "counting_unit": unit,
            "matching_occurrences": len(source),
            "unique_sequences": int(
                source["nonredundant_a_id"].nunique()
            ),
            "category_memberships": int(
                counts.to_numpy().sum()
            ),
            "row_denominators": {
                str(key): int(value)
                for key, value in denominator.items()
            },
            "potentially_nonexclusive":
                unit == "sequence_membership"
        }

        return counts, percentages, metadata

    def evolutionary_coverage(
        self,
        identifier=None,
        filters=None,
        review_flag=None
    ):

        data = self.filter_records(
            identifier,
            filters,
            review_flag
        )

        sequences = data.drop_duplicates(
            "nonredundant_a_id"
        )

        rows = []

        for unit, frame in [
            ("occurrence", data),
            ("unique_sequence", sequences)
        ]:

            for field in [
                "tree_c_evidence_available",
                "three_tree_evidence_available"
            ]:

                distribution = (
                    display_categories(frame[field])
                    .value_counts()
                )

                for status, count in distribution.items():

                    rows.append({
                        "counting_unit": unit,
                        "evidence_field": field,
                        "status": status,
                        "records": int(count),
                        "denominator": len(frame),
                        "percentage": (
                            100 * count / len(frame)
                            if len(frame) else 0
                        )
                    })

        return pd.DataFrame(
            rows,
            columns=[
                "counting_unit",
                "evidence_field",
                "status",
                "records",
                "denominator",
                "percentage"
            ]
        )

