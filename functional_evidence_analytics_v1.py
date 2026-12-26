"""
AscoNRPS v1.0
Comparative Functional Evidence Analytics

Step 18-F4-A

Read-only scientific analytics.
No database modifications.
No new functional assignments.
"""

from itertools import combinations

import pandas as pd

from functional_evidence_query_v1 import (
    execute_query
)


OCCURRENCE_FIELDS = (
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
    "biological_function_confirmed",
)

SEQUENCE_FIELDS = (
    "family_context_status",
    "new_sequence_level_functional_label",
)

TAXONOMIC_FIELDS = (
    "fungal_class",
    "species",
)

SUPPORTED = (
    "ARCHITECTURE_SUPPORTED_PROVISIONAL_PREDICTION"
)

REVIEW = (
    "PROVISIONAL_PREDICTION_REVIEW_REQUIRED"
)

MISSING = "(Missing / NULL)"

NO_FLAGS = "(No recorded review flags)"


def require(condition, message):

    if not condition:
        raise RuntimeError(message)


def display_category(series):

    return (
        series.astype("object")
        .where(series.notna(), MISSING)
    )


def parse_review_flags(value):

    if pd.isna(value):
        return None

    return tuple(
        sorted({
            flag.strip()
            for flag in str(value).split(";")
            if flag.strip()
        })
    )


class FunctionalAnalytics:

    def __init__(self):

        self.occurrences = execute_query(
            """
            SELECT
                original_domain_id,
                nonredundant_a_id,
                protein_key,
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

        self.sequences = execute_query(
            """
            SELECT *
            FROM nonredundant_functional_search
            """
        )

        require(
            not self.occurrences[
                "original_domain_id"
            ].isna().any(),
            "Missing original occurrence identity"
        )

        require(
            not self.sequences[
                "nonredundant_a_id"
            ].isna().any(),
            "Missing nonredundant sequence identity"
        )

        require(
            self.occurrences[
                "original_domain_id"
            ].is_unique,
            "Duplicate occurrence identities"
        )

        require(
            self.sequences[
                "nonredundant_a_id"
            ].is_unique,
            "Duplicate sequence identities"
        )

        require(
            set(self.occurrences["nonredundant_a_id"])
            == set(self.sequences["nonredundant_a_id"]),
            "Occurrence-sequence identity mismatch"
        )

        self.total_occurrences = len(
            self.occurrences
        )

        self.total_sequences = len(
            self.sequences
        )

    def summary(self):

        o = self.occurrences
        s = self.sequences

        return {
            "original_occurrences":
                self.total_occurrences,

            "nonredundant_sequences":
                self.total_sequences,

            "parent_proteins":
                int(o["protein_key"].nunique()),

            "represented_species":
                int(o["species"].nunique()),

            "represented_fungal_classes":
                int(o["fungal_class"].nunique()),

            "architecture_supported_occurrences":
                int(
                    o["annotation_disposition"]
                    .eq(SUPPORTED).sum()
                ),

            "review_required_occurrences":
                int(
                    o["annotation_disposition"]
                    .eq(REVIEW).sum()
                ),

            "independently_validated_occurrences":
                int(
                    o["independent_functional_validation"]
                    .eq("YES").sum()
                ),

            "biologically_confirmed_occurrences":
                int(
                    o["biological_function_confirmed"]
                    .eq("YES").sum()
                ),

            "multiple_family_sequences":
                int(
                    s["family_context_status"]
                    .eq(
                        "MULTIPLE_HISTORICAL_PARENT_FAMILIES"
                    ).sum()
                )
        }

    def classification_distribution(
        self,
        field,
        unit="occurrence"
    ):

        require(
            field in OCCURRENCE_FIELDS,
            "Unsupported classification field"
        )

        require(
            unit in (
                "occurrence",
                "sequence_membership"
            ),
            "Unsupported counting unit"
        )

        data = self.occurrences[
            ["nonredundant_a_id", field]
        ].copy()

        data[field] = display_category(
            data[field]
        )

        if unit == "sequence_membership":

            data = data.drop_duplicates(
                ["nonredundant_a_id", field]
            )

            denominator = self.total_sequences

        else:

            denominator = self.total_occurrences

        result = (
            data.groupby(field, dropna=False)
            .size()
            .reset_index(name="records")
            .rename(columns={field: "category"})
        )

        result["denominator"] = denominator

        result["percent_of_population"] = (
            100 * result["records"] / denominator
        )

        result["counting_unit"] = unit

        return result.sort_values(
            ["records", "category"],
            ascending=[False, True]
        ).reset_index(drop=True)

    def sequence_context_distribution(
        self,
        field="family_context_status"
    ):

        require(
            field in SEQUENCE_FIELDS,
            "Unsupported sequence-level field"
        )

        data = display_category(
            self.sequences[field]
        )

        result = (
            data.value_counts(dropna=False)
            .rename_axis("category")
            .reset_index(name="records")
        )

        result["denominator"] = (
            self.total_sequences
        )

        result["percentage"] = (
            100 * result["records"]
            / self.total_sequences
        )

        return result

    def taxonomic_distribution(
        self,
        taxon="fungal_class",
        field="reported_family",
        unit="occurrence"
    ):

        require(
            taxon in TAXONOMIC_FIELDS,
            "Unsupported taxonomic level"
        )

        require(
            field in OCCURRENCE_FIELDS,
            "Unsupported classification field"
        )

        require(
            unit in (
                "occurrence",
                "sequence_membership"
            ),
            "Unsupported counting unit"
        )

        data = self.occurrences[
            ["nonredundant_a_id", taxon, field]
        ].copy()

        data[taxon] = display_category(
            data[taxon]
        )

        data[field] = display_category(
            data[field]
        )

        if unit == "sequence_membership":

            population = (
                data.drop_duplicates(
                    [taxon, "nonredundant_a_id"]
                )
                .groupby(taxon)
                .size()
            )

            data = data.drop_duplicates(
                [
                    taxon,
                    field,
                    "nonredundant_a_id"
                ]
            )

        else:

            population = (
                data.groupby(taxon).size()
            )

        result = (
            data.groupby([taxon, field])
            .size()
            .reset_index(name="records")
            .rename(columns={
                taxon: "taxon",
                field: "category"
            })
        )

        result["taxon_population"] = (
            result["taxon"].map(population)
        )

        result["percent_of_taxon"] = (
            100 * result["records"]
            / result["taxon_population"]
        )

        result["counting_unit"] = unit

        return result.sort_values(
            ["taxon_population", "taxon", "records"],
            ascending=[False, True, False]
        ).reset_index(drop=True)

    def evidence_crosstab(
        self,
        row_field,
        column_field
    ):

        require(
            row_field in OCCURRENCE_FIELDS,
            "Unsupported row field"
        )

        require(
            column_field in OCCURRENCE_FIELDS,
            "Unsupported column field"
        )

        return pd.crosstab(
            display_category(
                self.occurrences[row_field]
            ),
            display_category(
                self.occurrences[column_field]
            )
        )

    def architecture_qc_disposition(self):

        fields = [
            "historical_parent_architecture_confidence",
            "historical_alignment_qc",
            "annotation_disposition"
        ]

        return (
            self.occurrences
            .groupby(fields, dropna=False)
            .size()
            .reset_index(name="occurrences")
            .sort_values(
                "occurrences",
                ascending=False
            )
            .reset_index(drop=True)
        )

    def flag_frequency(self):

        counts = {}

        for value in (
            self.occurrences["step14_review_flags"]
        ):

            flags = parse_review_flags(value)

            if flags is None:

                flags = (MISSING,)

            elif not flags:

                flags = (NO_FLAGS,)

            for flag in flags:

                counts[flag] = (
                    counts.get(flag, 0) + 1
                )

        result = pd.DataFrame(
            list(counts.items()),
            columns=["review_flag", "occurrences"]
        )

        result["percent_of_occurrences"] = (
            100 * result["occurrences"]
            / self.total_occurrences
        )

        return result.sort_values(
            "occurrences",
            ascending=False
        ).reset_index(drop=True)

    def flag_combinations(self):

        counts = {}

        for value in (
            self.occurrences["step14_review_flags"]
        ):

            flags = parse_review_flags(value)

            if flags is None:

                key = MISSING

            elif not flags:

                key = NO_FLAGS

            else:

                key = ";".join(flags)

            counts[key] = counts.get(key, 0) + 1

        result = pd.DataFrame(
            list(counts.items()),
            columns=["flag_combination", "occurrences"]
        )

        result["percentage"] = (
            100 * result["occurrences"]
            / self.total_occurrences
        )

        return result.sort_values(
            "occurrences",
            ascending=False
        ).reset_index(drop=True)

    def flag_cooccurrence(self):

        parsed = [
            parse_review_flags(value)
            for value in
            self.occurrences["step14_review_flags"]
        ]

        all_flags = sorted({
            flag
            for flags in parsed
            if flags
            for flag in flags
        })

        matrix = pd.DataFrame(
            0,
            index=all_flags,
            columns=all_flags,
            dtype="int64"
        )

        for flags in parsed:

            if not flags:
                continue

            for flag in flags:

                matrix.loc[flag, flag] += 1

            for first, second in combinations(
                flags, 2
            ):

                matrix.loc[first, second] += 1
                matrix.loc[second, first] += 1

        return matrix

    def multiple_family_contexts(self):

        sequences = self.sequences.loc[
            self.sequences[
                "family_context_status"
            ].eq(
                "MULTIPLE_HISTORICAL_PARENT_FAMILIES"
            )
        ].copy()

        ids = set(
            sequences["nonredundant_a_id"]
        )

        occurrences = self.occurrences.loc[
            self.occurrences[
                "nonredundant_a_id"
            ].isin(ids)
        ].copy()

        occurrences = occurrences.sort_values(
            [
                "nonredundant_a_id",
                "original_domain_id"
            ]
        )

        return sequences, occurrences

