# pca-chemspace

**Phase 11 — Chemical Space PCA Visualization**
Track 1 — Cheminformatics Core

Computes Morgan fingerprints for a compound CSV, reduces to 2D via PCA, and
visualizes the resulting chemical space — colored by activity (pIC50).

## Why PCA on Morgan fingerprints?

Morgan fingerprints encode a compound's local chemical environment as a 2048-bit
binary vector. PCA collapses this high-dimensional space into 2 interpretable axes
so you can visualize structural diversity at a glance. Proximity = structural
similarity; separation = distinct chemistry.

## Quickstart

```bash
python -m venv .venv
.venv/Scripts/pip install -r requirements.txt

PYTHONUTF8=1 .venv/Scripts/python main.py --input data/kras_g12c_inhibitors.csv
# PowerShell:
$env:PYTHONUTF8=1; .venv\Scripts\python main.py --input data\kras_g12c_inhibitors.csv
```

## Outputs

| File | Description |
|---|---|
| `output/pca_coordinates.csv` | PC1, PC2 coordinates + pIC50 per compound |
| `output/pca_chemspace.png` | 2D scatter colored by pIC50 |
| `output/pca_variance.png` | Explained variance per PC + cumulative line |

## CLI flags

| Flag | Default | Description |
|---|---|---|
| `--input` | required | Path to compound CSV |
| `--n-components` | 2 | PCA components to compute |
| `--radius` | 2 | Morgan fingerprint radius (ECFP4 = radius 2) |
| `--nbits` | 2048 | Fingerprint bit length |
| `--output-dir` | output | Output directory |

## Notes

- Invalid or empty SMILES are skipped with a warning; pipeline does not crash.
- PCA requires ≥ 2 valid compounds.
- With small N (e.g., 4), PCA may capture 100% variance in 2–3 PCs — this is expected and mathematically correct, not a bug.
- `pic50` column optional; if absent or all NaN, points are colored by index.
- For >~15 compounds, annotation labels may overlap — consider filtering to top-N by pIC50.
- RDKit is best installed via conda: `conda install -c conda-forge rdkit`
