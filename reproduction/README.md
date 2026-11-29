# Clean replay of §S6

All four Python commands (including the full subset scan) completed with exit status zero using CPython 3.12.14. The regenerated `branches_48_certified.csv` and `C24_certificates.json` matched the source archive byte for byte. Separately, both LaTeX sources built successfully with latexmk 4.86 and TeX Live 2025 (5 and 3 pages). The PDFs distributed here are the original builds, not the replay builds. PDF metadata and byte-level output may vary across TeX installations.

The original complete archive supplied the inputs; its SHA-256 is `bd833cddc16ac24138cd354161faffcb9cdcacd618cee9a5ebae17516c3eeb65`. The release keeps the source data, manuscripts, and proof code unchanged except for documenting the correct Python version (the full scan uses `int.bit_count`). The SHA-256 manifest at the root covers the released files. These checks concern the abstract graph and the 48 completions of one certified core, not all possible unit-distance realizations of C24.
