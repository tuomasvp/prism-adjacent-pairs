# Adjacent Pairs in the Binomial Moment Problem — Full Release Package (v1.0.0)

**Author:** Tuomas Peronvuo (`tuomas.peronvuo@gmail.com`, ORCID: `0009-0003-1626-3614`)  
**Date:** December 19, 2026  
**AI Assistance Disclosure:** OpenAI ChatGPT Astra 6.3 was used during mathematical derivation, proof structuring, verification scripting, and manuscript drafting.

## Package Contents
- `manuscript/Prism_Adjacent_Pairs.tex` — Publication-ready `amsart` pdfLaTeX source (0 errors).
- `manuscript/Prism_Adjacent_Pairs.pdf` — Compiled PDF for inspection.
- `HEXAGON_METADATA.md` — Copy-paste ready submission form fields for `hexagonmath.org`.
- `CITATION.cff` — Standard GitHub/Zenodo citation metadata.
- `LICENSE` — CC BY 4.0 (manuscript/docs) + MIT (verification code).
- `replay/` — Complete independent exact-arithmetic verification suite (`replay.py`, `verify_bases.py`, `verify_atoms.py`, `Prism_Pairs.html`, CSV tables, and `SHA256SUMS`).
- `RELEASE_SHA256SUMS.txt` — SHA-256 integrity manifest for all files in this release.

## Independent Exact-Arithmetic Replay
```bash
cd replay
python3 replay.py
```
Expected result: `PASS: reproduced all four CSVs byte for byte and checked the totals.` (343,739 candidate supports, 14,662 active bases, 14,436 transitions, 0 violations).
