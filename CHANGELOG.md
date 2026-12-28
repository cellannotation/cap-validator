# Changelog

All notable changes to this project will be documented in this file.

## Unreleased

## [1.7.2] - 2026-12-25

### Changed

- Accept dense integer and floating-point arrays in `.obsm` with one row per cell and at least two columns. Embedding names must still start with `X_`.

## [1.7.1] - 2026-12-16

### Added

- Read dataset-wide `organism` or `organism_ontology_term_id` from `.uns` when neither column is present in `.obs`, supporting CELLxGENE schema 6.0 and later.
- Raise `AnnDataInvalidUnsOrganism` for empty or malformed organism metadata in `.uns`, or when the organism name and taxonomy ID identify different supported species.
- Add regression tests for duplicate gene identifiers in datasets with unsupported organisms and for gene validation in mixed-species datasets.

### Changed

- Update `AnnDataMissingObsColumns` to clarify which metadata must be in `.obs` and which organism fields can be supplied in `.uns`.

## [1.7.0] - 2026-03-04

### Added 

- New validation error `AnnDataMultipleOntologyIDs`, which requires each ontology term ID to be a single term.
- New validation error `AnnDataInvalidDiseaseOntologyForHuman`, which requires the use of `MONDO:` and `PATO:` disease ontology terms for *Homo sapiens* datasets.

## [1.6.1] - 2026-02-27

### Updated
- Minor changes in error message formatting 


## [1.6.0] - 2026-02-18

### Added

- More dynamic error messages added.

## [1.5.2] - 2026-02-06

### Added
- New genes were added to Gene Map file for Homo Sapiens
- New error message was added for CSC matrices in `adata.X` or `adata.raw.X`

## [1.5.1] - 2026-01-15

### Updated

- New genes were added to Gene Map file for Homo Sapiens

## [1.5.0] - 2025-11-24

### Added
- New `find_missing_genes()->pd.DataFrame` function was added to UploadValidator to help users identify missing genes in their AnnData files.
- More gene ids were added to Homo Sapiens Gene Map to cover missing genes reported by users from outdated ensembl releases.

## [1.4.1] - 2025-11-17

### Updated

- Gene Map file for Homo Sapiens was updated to support some outdated ENSEMBL ids from the [Issue](https://github.com/cellannotation/cap-validator/issues/9)


## [1.4.0] - 2025-10-14

### Updated
- Gene Map file for Homo Sapiens was updated from [GENCODE Release 49](https://www.gencodegenes.org/human/release_49.html)
- Gene Map file for Mus Musculus was updated from [GENCODE Release M38](https://www.gencodegenes.org/mouse/release_M38.html)


## [1.3.1] - 2025-09-30
### Changed
- Added gene validation for cases when organisms are specified using ontology term IDs instead of names.

## [1.3.0] - 2025-09-29
### Added 
- New exception `AnnDataNoneInGeneralMetadata` to handle cases where required metadata fields contain None or empty values.

### Changed
- General metadata check in `UploadValidator` now checks if any of general metadata or its ontology term ID exists in the `obs` dataframe. For example, the validator will pass if either `tissue` or `tissue_ontology_term_id` exists and non empty. Otherwise, the validator will raise `AnnDataMissingObsColumns`.


## [1.2.0] - 2025-05-30
### Added
- Strict requirement to have dense matrix with embeddings in obsm. Data Frames and sparse matrices will be ignored.


## [1.1.0] - 2025-03-12
### Added
- CLI interface


## [1.0.0] - 2025-03-11
### Added
- `UploadValidator` class to validate AnnData files
- Gene mapping support for *Homo sapiens* and *Mus musculus*
- Custom error handling with `CapMultiException`
- Basic unit tests for core functionality

### Notes
- This is the first public version of the package.
