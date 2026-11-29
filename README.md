# Forty-Five Unit Edges and One Near Miss — optimized edition (9 Nov 2026)

**Author:** Ilya Hoffman. **Status:** self-contained, certified research note with separate technical supplement. This is a research manuscript, not a published or peer-reviewed paper.

## Read first

- `C24_Optimized_Main.pdf` — the **five-page** academic note, with the geometric construction on page one, complete 46-edge specification, the combinatorial proof, exact core certificate, 48-branch result, and both degenerate mechanisms.
- `C24_Optimized_Technical_Supplement.pdf` — **three pages** containing exact graph data, proof conditions, all 48 outward-expanded certified residual intervals, deformation table, and the **numerical** 50-centre survey.
- `C24_Optimized_Complete.pdf` — both PDFs combined for uninterrupted reading.

## Certified results (with bundled verifiers)

1. The graph has 24 vertices, 46 edges, girth five and chromatic number four, and is edge-/vertex-critical.
2. The graph is a planar rigidity circuit. Each of its 46 edge deletions has a nonzero exact reduced rigidity determinant modulo 1,000,000,007. A complete proper-subset sparsity scan also passes.
3. A uniquely enclosed exact 18-point core has 33 unit edges, using a rational contraction certificate.
4. Six circle intersections create 12 further exact unit edges and a 24-point injective placement, with the last graph edge having length strictly between 1.00015240 and 1.00015242.
5. All 48 real completions of this **one fixed core** have nonzero closure residual; the exhibited completion has the smallest residual.
6. The eight completions with residual < 0.07 correspond to complete proximity to one of two distinct degenerate closure patterns, as precisely defined in the main paper.

## Key limitation

The weak exact closures involve coincident graph vertices and are not embeddings. The deformation of the gadget **does not preserve all the core unit edges**. The manuscript does not prove, refute, or optimise a unit-distance realisation of the full graph for all core roots. No novelty/record claim is asserted. The survey across 50 archived core centres (1,832 numerical completions) is floating-point evidence only and is NOT a certified atlas-wide optimum.

## Reproduce (standard-library Python 3.10+)

```bash
python3 verify_certified_near_miss.py
python3 verify_degenerate_limit.py
python3 C24_verify_graph.py --export
python3 C24_verify_graph.py --full-sparsity-scan
sha256sum -c SHA256SUMS.txt
```

The two commands that regenerate the CSV and JSON reproduce the distributed files byte for byte. Do not use `python3 -O`: the verifiers use assertions. A replay record is in [reproduction/README.md](reproduction/README.md).

For LaTeX: `latexmk -pdf C24_optimized_note.tex` and `latexmk -pdf C24_technical_supplement.tex`. Figures are already available as vector PDFs, so Python plotting is not required to compile.

The archive includes `ORIGINAL_SOURCE_C24_ROOT45.zip`, unchanged, to preserve numerical/project provenance. The journal-ready PDF is not a claim of peer review. Author affiliation and email have intentionally not been invented.
