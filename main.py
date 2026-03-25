import sys

if sys.platform == "win32":
    import io
    sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")
    sys.stderr = io.TextIOWrapper(sys.stderr.buffer, encoding="utf-8", errors="replace")

import matplotlib
matplotlib.use("Agg")

import argparse
import os
import warnings

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from sklearn.decomposition import PCA

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, DataStructs

RDLogger.DisableLog("rdApp.*")

warnings.filterwarnings("ignore", category=FutureWarning)
warnings.filterwarnings("ignore", message="please use MorganGenerator")


# ---------------------------------------------------------------------------
# 1. Data loading
# ---------------------------------------------------------------------------

def load_compounds(path: str) -> pd.DataFrame:
    """Load compound CSV; validate SMILES; return df with mol and pic50 columns."""
    df = pd.read_csv(path)
    required = {"compound_name", "smiles"}
    missing = required - set(df.columns)
    if missing:
        print(f"ERROR: CSV missing required columns: {missing}")
        sys.exit(1)

    n_total = len(df)

    # Build mol column
    def _parse(row):
        smi = str(row["smiles"]) if pd.notna(row["smiles"]) else ""
        if not smi:
            return None
        return Chem.MolFromSmiles(smi)

    df["mol"] = df.apply(_parse, axis=1)

    # Warn on failures
    invalid = df[df["mol"].isna()]
    for _, row in invalid.iterrows():
        print(f"  [WARN] Invalid/empty SMILES for '{row['compound_name']}' — skipping")

    df = df[df["mol"].notna()].reset_index(drop=True)
    n_valid = len(df)
    print(f"Loaded {n_total} rows — {n_valid} valid, {n_total - n_valid} invalid/empty SMILES skipped.")

    # Handle pic50
    if "pic50" in df.columns:
        df["pic50"] = pd.to_numeric(df["pic50"], errors="coerce")
    else:
        df["pic50"] = np.nan

    return df[["compound_name", "smiles", "mol", "pic50"]]


# ---------------------------------------------------------------------------
# 2. Morgan fingerprints
# ---------------------------------------------------------------------------

def compute_fingerprints(
    df: pd.DataFrame,
    radius: int = 2,
    nbits: int = 2048,
    chirality: bool = False,
) -> tuple[np.ndarray, list[str]]:
    """Compute Morgan ECFP fingerprints; return (fp_matrix, names)."""
    rows = []
    names = []
    for _, row in df.iterrows():
        arr = np.zeros((nbits,), dtype=int)
        fp = AllChem.GetMorganFingerprintAsBitVect(
            row["mol"], radius=radius, nBits=nbits, useChirality=chirality
        )
        DataStructs.ConvertToNumpyArray(fp, arr)
        rows.append(arr)
        names.append(row["compound_name"])

    fp_matrix = np.vstack(rows).astype(float)
    print(f"Fingerprints: radius={radius}, nBits={nbits}, chirality={chirality}. "
          f"Matrix shape: {fp_matrix.shape}")
    return fp_matrix, names


# ---------------------------------------------------------------------------
# 3. PCA
# ---------------------------------------------------------------------------

def run_pca(fp_matrix: np.ndarray, n_components: int) -> tuple[np.ndarray, PCA | None]:
    """Reduce fingerprint matrix to n_components via PCA."""
    N, nbits = fp_matrix.shape

    if N < 2:
        print("Need >= 2 valid compounds for PCA — skipping.")
        return np.empty((0, 0)), None

    effective = min(n_components, N, nbits)
    if effective < n_components:
        print(f"  [INFO] n_components capped from {n_components} to {effective} "
              f"(N={N}, nBits={nbits})")

    pca = PCA(n_components=effective, random_state=42)
    coords = pca.fit_transform(fp_matrix)

    total_var = pca.explained_variance_ratio_.sum()
    for i, ratio in enumerate(pca.explained_variance_ratio_):
        print(f"  PC{i + 1}: {ratio:.1%}")
    if abs(total_var - 1.0) < 1e-6:
        print(f"  Note: {effective} PCs capture 100% of variance (expected for N={N} compounds).")

    return coords, pca


# ---------------------------------------------------------------------------
# 4. Save coordinates CSV
# ---------------------------------------------------------------------------

def save_coordinates(
    coords: np.ndarray,
    names: list[str],
    activity: np.ndarray,
    output_path: str,
) -> None:
    """Write compound_name, pc1, pc2, pic50 to CSV."""
    if coords.size == 0:
        pd.DataFrame(columns=["compound_name", "pc1", "pc2", "pic50"]).to_csv(
            output_path, index=False
        )
        return

    df = pd.DataFrame({
        "compound_name": names,
        "pc1":           np.round(coords[:, 0], 6),
        "pc2":           np.round(coords[:, 1], 6),
        "pic50":         activity,
    })
    df.to_csv(output_path, index=False)
    print(f"Coordinates saved: {output_path}")


# ---------------------------------------------------------------------------
# 5. Chemical space scatter plot
# ---------------------------------------------------------------------------

def plot_chemspace(
    coords: np.ndarray,
    names: list[str],
    activity: np.ndarray,
    pca: PCA,
    output_path: str,
) -> None:
    """2D scatter of PC1 vs PC2, colored by pIC50."""
    if coords.size == 0:
        print("No coordinates — skipping chemspace plot.")
        return

    finite_mask = np.isfinite(activity)
    use_activity = finite_mask.sum() >= 2
    color_values = activity if use_activity else np.arange(len(names), dtype=float)
    cbar_label = "pIC50" if use_activity else "index"

    var = pca.explained_variance_ratio_
    xlabel = f"PC1 ({var[0]:.1%})"
    ylabel = f"PC2 ({var[1]:.1%})" if len(var) > 1 else "PC2"

    fig, ax = plt.subplots(figsize=(8, 6))

    sc = ax.scatter(
        coords[:, 0], coords[:, 1],
        c=color_values,
        cmap="RdYlGn",
        s=100,
        edgecolors="#333333",
        linewidths=0.5,
        zorder=3,
    )
    cbar = plt.colorbar(sc, ax=ax)
    cbar.set_label(cbar_label, fontsize=10)

    # Annotations — fixed screen-space offset, no adjustText dependency
    for i, name in enumerate(names):
        ax.annotate(
            name,
            xy=(coords[i, 0], coords[i, 1]),
            xytext=(8, 4),
            textcoords="offset points",
            fontsize=8,
            ha="left",
            va="bottom",
        )

    ax.set_xlabel(xlabel, fontsize=10)
    ax.set_ylabel(ylabel, fontsize=10)

    title = "KRAS G12C Inhibitor Chemical Space (Morgan ECFP4, PCA)"
    if pca.n_components_ > 2:
        title += f"\n(showing PC1 vs PC2 of {pca.n_components_} computed)"
    ax.set_title(title, fontsize=11, fontweight="bold")

    ax.grid(True, linestyle="--", alpha=0.4)
    ax.spines[["top", "right"]].set_visible(False)

    plt.tight_layout()
    plt.savefig(output_path, dpi=150, bbox_inches="tight")
    plt.close()
    print(f"Chemspace plot saved: {output_path}")


# ---------------------------------------------------------------------------
# 6. Explained variance bar chart
# ---------------------------------------------------------------------------

def plot_variance(pca: PCA | None, output_path: str) -> None:
    """Bar chart of explained variance % per PC with cumulative line."""
    if pca is None:
        print("No PCA object — skipping variance plot.")
        return

    ratios = pca.explained_variance_ratio_
    cumulative = np.cumsum(ratios)
    x = np.arange(1, len(ratios) + 1)

    fig, ax1 = plt.subplots(figsize=(max(6, len(ratios) * 1.2), 5))

    bars = ax1.bar(x, ratios * 100, color="#4a90d9", edgecolor="white",
                   linewidth=0.8, label="Individual")
    ax1.set_xlabel("Principal Component", fontsize=10)
    ax1.set_ylabel("Explained Variance (%)", fontsize=10)
    ax1.set_xticks(x)
    ax1.set_xticklabels([f"PC{i}" for i in x], fontsize=9)
    ax1.set_ylim(0, max(ratios * 100) * 1.25)
    ax1.spines[["top", "right"]].set_visible(False)

    # Annotate bars
    for bar, ratio in zip(bars, ratios):
        ax1.text(
            bar.get_x() + bar.get_width() / 2,
            bar.get_height() + 0.5,
            f"{ratio:.1%}",
            ha="center", va="bottom", fontsize=9, fontweight="bold",
        )

    # Cumulative line on twin axis
    ax2 = ax1.twinx()
    ax2.plot(x, cumulative * 100, color="#e74c3c", marker="o",
             linewidth=1.8, markersize=5, label="Cumulative")
    ax2.set_ylabel("Cumulative Variance (%)", fontsize=10, color="#e74c3c")
    ax2.set_ylim(0, 115)
    ax2.tick_params(axis="y", colors="#e74c3c")
    ax2.spines["right"].set_edgecolor("#e74c3c")
    ax2.axhline(100, color="#e74c3c", linestyle="--", linewidth=0.8, alpha=0.5)

    # Combined legend
    lines1, labels1 = ax1.get_legend_handles_labels()
    lines2, labels2 = ax2.get_legend_handles_labels()
    ax1.legend(lines1 + lines2, labels1 + labels2, fontsize=9, loc="center right")

    ax1.set_title("PCA Explained Variance", fontsize=11, fontweight="bold")
    plt.tight_layout()
    plt.savefig(output_path, dpi=150, bbox_inches="tight")
    plt.close()
    print(f"Variance plot saved: {output_path}")


# ---------------------------------------------------------------------------
# 7. Main
# ---------------------------------------------------------------------------

def main() -> None:
    parser = argparse.ArgumentParser(
        description="Chemical Space PCA Visualization",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--input", required=True, help="Path to compound CSV")
    parser.add_argument("--n-components", type=int, default=2,
                        help="Number of PCA components to compute")
    parser.add_argument("--radius", type=int, default=2,
                        help="Morgan fingerprint radius")
    parser.add_argument("--nbits", type=int, default=2048,
                        help="Fingerprint bit length")
    parser.add_argument("--output-dir", default="output", help="Output directory")
    args = parser.parse_args()

    os.makedirs(args.output_dir, exist_ok=True)
    csv_path    = os.path.join(args.output_dir, "pca_coordinates.csv")
    scatter_path = os.path.join(args.output_dir, "pca_chemspace.png")
    variance_path = os.path.join(args.output_dir, "pca_variance.png")

    # Load
    df = load_compounds(args.input)

    if df.empty:
        save_coordinates(np.empty((0, 0)), [], np.array([]), csv_path)
        print("No valid compounds — exiting.")
        sys.exit(0)

    # Fingerprints
    fp_matrix, names = compute_fingerprints(
        df, radius=args.radius, nbits=args.nbits
    )

    # PCA
    coords, pca = run_pca(fp_matrix, args.n_components)

    # Save CSV
    activity = df["pic50"].to_numpy()
    save_coordinates(coords, names, activity, csv_path)

    # Plots
    print()
    plot_chemspace(coords, names, activity, pca, scatter_path)
    plot_variance(pca, variance_path)

    print("\nDone.")


if __name__ == "__main__":
    main()
