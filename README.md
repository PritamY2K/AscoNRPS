# AscoNRPS v1.0

## Software maintenance release v1.0.1

The software maintenance release updates public release
statements and scope-specific redistribution metadata.

The underlying AscoNRPS scientific dataset remains version
1.0, archived at:

https://doi.org/10.5281/zenodo.25678462

Representative scientific sequence exports, tabular evidence,
phylogenetic placement records and reference trees were
verified against the original release.

Computational evidence and scientific interpretation
limitations remain unchanged.


An integrated computational database and interactive
research platform for nonribosomal peptide synthetases
in Ascomycota.

## Catalogue coverage

- 524 genome assemblies
- 520 fungal species
- 9,185 genes
- 9,230 parent proteins
- 55,347 core-domain records
- 15,887 original A-domain occurrences
- 15,571 nonredundant A-domain sequences
- 13,048 putative A-PCP units

These populations describe the validated AscoNRPS v1.0 dataset.

## Research sections

1. Protein catalogue
2. A-domain explorer
3. Evolutionary evidence explorer
4. Phylogenetic explorer
5. Functional evidence explorer
6. Integrated evidence explorer

## Installation

Python 3.12 was used for validation.

    python -m venv .venv
    source .venv/bin/activate
    python -m pip install -r requirements-lock.txt
    python -m pip check

Static image exports require a compatible browser for Kaleido.

## Database configuration

Scientific databases are not included in this repository.

The application requires three separately supplied,
verified SQLite databases:

- AscoNRPS_portable_v1.0.sqlite
- AscoNRPS_phylogenetic_placement_v1.0.sqlite
- AscoNRPS_reference_annotation_v1.0.sqlite

Place the databases inside the data directory or configure
their locations using these environment variables:

- ASCONRPS_PORTABLE_DB
- ASCONRPS_PLACEMENT_DB
- ASCONRPS_ANNOTATION_DB

## Run the application

    python -m streamlit run app_v0_10.py

## Scientific interpretation

Functional annotations and evolutionary assignments
represent provisional computational evidence.

Putative A-PCP units are not experimentally validated
biosynthetic modules.

## Data availability

AscoNRPS v1.0 scientific data are publicly archived on Zenodo.

**Dataset DOI:** https://doi.org/10.5281/zenodo.25678462

**Dataset repository:** https://zenodo.org/records/25678462

The release contains three SQLite databases, scientific data
dictionaries, release documentation, attribution information
and a SHA-256 checksum manifest.

All ten published files were independently downloaded and
verified against the validated local release.

### Download and prepare the databases

1. Download the ten release files from the Zenodo record.
2. Create a `data` directory in the application repository.
3. Place all downloaded release files in that directory.
4. Verify their integrity before running the application:

       cd data
       sha256sum --strict -c SHA256SUMS.txt
       cd ..

5. Alternatively, configure the database locations through
   the three documented environment variables.

Scientific data files should not be committed to this
software repository.

### Dataset citation

Chattopadhyay, P. (2026). AscoNRPS v1.0: An Integrated
Phylogenomic Database of Nonribosomal Peptide Synthetases
in Ascomycota (Version 1.0) [Data set]. Zenodo.

https://doi.org/10.5281/zenodo.25678462

When using both the application and its scientific data,
cite the software and dataset separately.


## License

Eligible original software: MIT License.

See LICENSE, DATA_LICENSE.md and THIRD_PARTY_NOTICES.md.
