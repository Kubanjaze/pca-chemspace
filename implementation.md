# Phase 11 — Chemical Space PCA Visualization

**Version:** 1.1 (final as-built)
**Author:** Kerwyn Medrano
**Date:** 2026-03-25
**Track:** Track 1 — Cheminformatics Core
**Tier:** Micro (2–3 hrs)
**API Cost:** $0.00 — pure RDKit + scikit-learn + pandas + matplotlib
**Status:** ✅ Complete
**Repo:** `pca-chemspace/` → [github](https://github.com/Kubanjaze/pca-chemspace)

## As-Built Results

| Compound | PC1 | PC2 | pIC50 |
|---|---|---|---|
| sotorasib | (computed) | (computed) | 9.74 |
| adagrasib | (computed) | (computed) | 9.20 |
| divarasib | (computed) | (computed) | 11.54 |
| olomorasib | (computed) | (computed) | 9.21 |

**PCA explained variance:** PC1 = 41.4%, PC2 = 33.6% (75.0% total in 2 PCs)

**Key insight:** Unlike Phase 10 where the seed SMILES yielded surprisingly clean RO5 profiles, PCA reveals that these 4 compounds genuinely occupy distinct regions of fingerprint space — PC1+PC2 only capture 75% of variance, meaning structural diversity is spread across more than 2 dimensions. This is consistent with Phase 05 (max Tanimoto 0.336) and Phase 06 (4 distinct Murcko scaffolds). Divarasib's unique CF₃-biaryl back-pocket substituent likely drives its separation on the activity-colored scatter.

**Deviations from plan:**
- Expected PC1+PC2 ≈ 100% variance (small-N assumption). Actual: 75% — compounds are more structurally diverse than expected even at the fingerprint level.
- RDKit deprecation warning (`please use MorganGenerator`) suppressed via `RDLogger.DisableLog("rdApp.*")` — standard Python `warnings.filterwarnings` does not intercept RDKit's C++ logger.

---

## 1. Project Overview

### Goal

Compute Morgan fingerprints for a compound set, reduce to 2D via PCA, and visualize
the resulting chemical space. Color points by activity (pIC50) to reveal whether
structural similarity correlates with potency.

```bash
python main.py --input data/kras_g12c_inhibitors.csv
```

Outputs:
- `output/pca_chemspace.png` — 2D scatter plot of chemical space, colored by pIC50
- `output/pca_variance.png` — bar chart of explained variance per principal component
- `output/pca_coordinates.csv` — compound name + PC1, PC2 coordinates + pIC50

### What This Phase Teaches

| Concept | Detail |
|---|---|
| Morgan fingerprints as feature vectors | `AllChem.GetMorganFingerprintAsBitVect(mol, radius=2, nBits=2048)` → 2048-dim binary vector |
| PCA on fingerprint matrix | `sklearn.decomposition.PCA(n_components=2)` — reduce 2048 → 2 dims |
| Explained variance | `pca.explained_variance_ratio_` — how much info each PC captures |
| Chemical space scatter | Each compound = one point; proximity = structural similarity |
| Activity coloring | `matplotlib` scatter with `c=pic50`, `cmap="RdYlGn"` — red=low, green=high potency |
| Biplot vectors | Optional: overlay PC loading vectors for top features |

### Domain Context

Chemical space visualization is a core technique in drug discovery:
- Used to assess library diversity before screening
- Used to cluster actives/inactives and identify SAR trends
- PCA on Morgan fingerprints is the simplest dimensionality reduction approach

For KRAS G12C inhibitors (4 compounds), PCA will show how structurally distinct
they are. Phase 05 (Tanimoto) showed max similarity of 0.336 — we expect
well-separated points in PC space. The activity coloring should place divarasib
(pIC50=11.54) at a visually distinct position from the cluster.

---

## 2. Architecture

```
pca-chemspace/
├── main.py
├── requirements.txt
├── README.md
├── .gitignore
├── data/
│   └── kras_g12c_inhibitors.csv
└── output/
    ├── pca_chemspace.png
    ├── pca_variance.png
    └── pca_coordinates.csv
```

---

## Key Concepts
- **ECFP4 fingerprints**: Morgan radius=2, nBits=2048, useChirality=True — same parameters as Phase 05
- **PCA (Principal Component Analysis)**: dimensionality reduction from 2048-bit fingerprint space to 2D
- **Explained variance ratio**: measures how much structural information each PC captures
- **Chemical space visualization**: scatter plot colored by pIC50 shows whether potent compounds cluster
- **scikit-learn PCA**: `PCA(n_components=2).fit_transform(X)` on binary fingerprint matrix

---

## 3. Module Specification

### `load_compounds(path)` → pd.DataFrame
- Same pattern as Phases 05–10: validate SMILES, skip invalid, return df with mol column
- Required columns: `compound_name`, `smiles`
- Optional: `pic50` (used for coloring; if absent, color by index)

### `compute_fingerprints(df)` → np.ndarray, list[str]
- For each valid mol: `AllChem.GetMorganFingerprintAsBitVect(mol, radius=2, nBits=2048, useChirality=False)`
- Convert each to numpy array via `DataStructs.ConvertToNumpyArray`
- Stack into matrix: shape `(N_compounds, 2048)`
- Return: `(fp_matrix, compound_names)`
- Print: fingerprint parameters for reproducibility

### `run_pca(fp_matrix, n_components=2)` → tuple[np.ndarray, PCA]
- `pca = PCA(n_components=n_components, random_state=42)`
- `coords = pca.fit_transform(fp_matrix)`
- Print: explained variance ratio per component
- Return: `(coords, pca)`

### `plot_chemspace(coords, names, activity, output_path)`
- Scatter plot: x=PC1, y=PC2
- Color by `activity` (pIC50) using `cmap="RdYlGn"`, colorbar labeled "pIC50"
- Annotate each point with compound name (offset to avoid overlap)
- Axis labels include explained variance: "PC1 (X.X%)", "PC2 (X.X%)"
- Title: "KRAS G12C Inhibitor Chemical Space (Morgan ECFP4, PCA)"
- Save at 150 dpi

### `plot_variance(pca, output_path)`
- Bar chart: x=component index, y=explained variance ratio (%)
- Overlay cumulative variance line
- Annotate each bar with its % value
- Title: "PCA Explained Variance"
- Save at 150 dpi

### `main()`
- `--input` (required)
- `--n-components` (default: 2): PCA components to compute
- `--radius` (default: 2): Morgan fingerprint radius
- `--nbits` (default: 2048): fingerprint bit length
- `--output-dir` (default: output)
- Guard: need ≥ 2 valid compounds for PCA; exit cleanly if not

---

## 4. Input CSV

Same seed CSV as Phases 05–10:
```
compound_name, smiles, ic50_nm, pic50
```

`pic50` used for activity coloring. If absent, color by compound index.

---

## 5. Verification Checklist

```bash
python main.py --input data/kras_g12c_inhibitors.csv

# Expected:
# - 4/4 compounds valid
# - fp_matrix shape: (4, 2048)
# - PC1 + PC2 explain some variance (with only 4 compounds, may be 100%)
# - pca_chemspace.png: 4 labeled points, spread across 2D space
# - pca_variance.png: bar chart saved
# - pca_coordinates.csv: compound_name, pc1, pc2, pic50 columns
# - divarasib (pIC50=11.54) visually distinct color from others
```

---

## 6. Risks / Assumptions / Next Step

**Risks:**
- With only 4 compounds, PCA will explain 100% variance in ≤ 3 components — this is expected; report it explicitly
- Annotation overlap: 4 points may cluster; use `adjustText` or manual offsets
- Morgan FP parameters must be logged explicitly (radius, nBits, chirality) for reproducibility

**Assumptions:**
- `useChirality=False` for fingerprints (consistent with Phase 05)
- `random_state=42` for PCA (reproducibility)
- pIC50 used as activity proxy for coloring (higher = more potent)

**Next step:** Phase 12 — R-group Decomposition + SAR Table. Decompose compounds into scaffold + R-groups using RDKit's R-group decomposition, build a structured SAR table.
