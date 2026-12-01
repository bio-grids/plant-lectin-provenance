# Reproduction guide

Run commands from the root of the checkout or extracted archive. The archived tables, scores and five rendered pocket panels permit offline verification and figure assembly; the scripts for fresh retrieval and upstream modelling require the listed external resources and environments.

## Verify the archived results

```sh
python3 -m lectin_provenance.verify
```

## Run analyses

Use the image tags and digests in [container_manifest.csv](container_manifest.csv). The table gives repository-relative entry points and the required tools. The statistical summaries use the archived inputs; fresh retrieval from third-party databases may return updated records.

| Analysis | Entry point and environment |
| --- | --- |
| Literature retrieval and endpoint extraction | `python -m lectin_provenance.src.literature.fetch_sources` and `python -m lectin_provenance.src.literature.validate_extractor` in the MDAnalysis image. Europe PMC access is required to retrieve source abstracts and licensed XML. |
| Reader agreement | `python -m lectin_provenance.src.analyses.adjudication_agreement lectin_provenance/adjudication/adjudication_form_filled_mapped.csv` in the MDAnalysis image. |
| Reference atlas and phylogeny | `lectin_provenance/src/sequences`; MMseqs2, MAFFT and IQ-TREE 2. |
| Sequence recognition | `lectin_provenance/src/controls/blinded_negative_control.py` and `lectin_provenance/src/analyses/fragment_study_*.py`; MMseqs2 and GPU ESM-2 inference. |
| Profile and homologue controls | Run `python -m lectin_provenance.src.analyses.homologue_filter_jobs` to assemble the profile inputs, then `sh lectin_provenance/src/analyses/homologue_filter_run.sh` with HMMER and MMseqs2. |
| Peptide uniqueness | `lectin_provenance/src/analyses/peptide_uniqueness_proteome.py`; use the UniProt proteome accessions listed in the foreground and background tables. |
| Pocket benchmark | `lectin_provenance/src/analyses/pocket_benchmark_{select,fetch,compare,analysis}.py`; RCSB PDB and AlphaFold DB inputs are retrieved by accession. |
| Candidate ranking | `python -m lectin_provenance.src.analyses.rank_scenarios` in the MDAnalysis image. |
| Figures | `python -m lectin_provenance.submission.tools.make_figures all` in the MDAnalysis image. Figure 6 reads the archived PyMOL renders. |

The release contains the abstract comparison annotations and machine-readable endpoints. See article Methods for their scope. Source publications are cited by identifier and locator. Their full texts are not redistributed.
