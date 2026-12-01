# Plant lectin molecular provenance

Analysis code and data for *Molecular Provenance of Plant Lectins: Linking Bioassays to Sequences and Structures*.

- **Data archive (Zenodo):** https://doi.org/10.5281/zenodo.24721433
- **Archived code release (Zenodo):** https://doi.org/10.5281/zenodo.24721435

The `lectin_provenance` package contains the study analyses and tests. The `docs` directory contains the reproduction guide and pinned container manifest. The `figure_style` directory contains the plotting style.

From a Git checkout, run `unzip -o release/study-data.zip` from the checkout root. A Zenodo extraction already contains these files. Verify the release tables with `python3 -m lectin_provenance.verify`. See [the reproduction guide](docs/reproduction_guide.md) for the computational workflows.

Code is distributed under the MIT license. Study-generated data and documentation are distributed under CC BY 4.0. Third-party material retains its source terms. See [CITATION.cff](CITATION.cff) for the citation.
