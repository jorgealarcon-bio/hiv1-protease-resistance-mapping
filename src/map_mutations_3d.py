#!/usr/bin/env python3
"""
Step 3: 3D Structural Mapping of Clinical HIV-1 Protease Resistance Mutations (PDB: 2IEN).

Maps position-level Darunavir (DRV) clinical resistance statistics onto the 1.30 A
HIV-1 Protease homodimer crystal structure bound to Darunavir (ligand 017, chains A & B):
  - Computes minimum heavy-atom distance of every residue (1-99) to Darunavir (017)
    across both homodimer chains (taking the shorter contact distance)
  - Computes distance to catalytic triad (Asp25-Thr26-Gly27)
  - Classifies structural mechanism: Active-Site Direct Contact (<=5.0 A),
    Flap Region (45-55), vs. Distal Allosteric / Compensatory (>5.0 A)
  - Tests statistical 3D enrichment of major DRV resistance positions near the drug pocket
  - Generates Publication Figure 2 (fig2_3d_structural_resistance_map.png)
"""

from __future__ import annotations

import argparse
import warnings
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from Bio.PDB import PDBParser
from scipy.stats import mannwhitneyu

warnings.filterwarnings("ignore")

FLAP_RANGE = range(45, 56)
CATALYTIC_TRIAD = {25, 26, 27}


def heavy_coords(res) -> np.ndarray:
    coords = [a.get_coord() for a in res.get_atoms() if (a.element or "").strip().upper() != "H"]
    return np.array(coords, dtype=float) if coords else np.empty((0, 3))


def min_dist_coords(c1: np.ndarray, c2: np.ndarray) -> float:
    if len(c1) == 0 or len(c2) == 0:
        return float("inf")
    diff = c1[:, None, :] - c2[None, :, :]
    return float(np.sqrt(np.sum(diff * diff, axis=-1)).min())


def extract_2ien_geometry(pdb_path: Path) -> pd.DataFrame:
    parser = PDBParser(QUIET=True)
    struct = parser.get_structure("2IEN", str(pdb_path))
    model = struct[0]

    # Collect all Darunavir (017) heavy-atom coordinates across model
    drv_coord_list = []
    cat_coord_list = []
    res_coords_by_pos: dict[int, list[np.ndarray]] = {p: [] for p in range(1, 100)}
    resname_by_pos: dict[int, str] = {}

    for chain in model.get_chains():
        for res in chain.get_residues():
            hetflag, resseq, _ = res.id
            rname = res.get_resname().strip()
            if hetflag != " " and rname == "017":
                drv_coord_list.append(heavy_coords(res))
            elif hetflag == " " and 1 <= resseq <= 99:
                c = heavy_coords(res)
                res_coords_by_pos[resseq].append(c)
                resname_by_pos[resseq] = rname
                if resseq in CATALYTIC_TRIAD:
                    cat_coord_list.append(c)

    if not drv_coord_list:
        raise RuntimeError("Ligand 017 (Darunavir) not found in 2IEN.pdb!")

    drv_coords = np.vstack(drv_coord_list)
    cat_coords = np.vstack(cat_coord_list)

    rows = []
    for pos in range(1, 100):
        # Homodimer symmetry: take minimum contact distance across chain A and chain B
        d_drv = min(min_dist_coords(c, drv_coords) for c in res_coords_by_pos[pos])
        d_cat = min(min_dist_coords(c, cat_coords) for c in res_coords_by_pos[pos])

        if pos in CATALYTIC_TRIAD:
            zone = "Catalytic Triad (25–27)"
        elif d_drv <= 5.0 and pos in FLAP_RANGE:
            zone = "Active-Site Flap (≤5 Å)"
        elif d_drv <= 5.0:
            zone = "Active-Site Pocket (≤5 Å)"
        elif pos in FLAP_RANGE:
            zone = "Flap Hinge/Region (45–55)"
        else:
            zone = "Distal / Compensatory (>5 Å)"

        rows.append(
            {
                "position": pos,
                "pdb_resname": resname_by_pos.get(pos, ""),
                "min_dist_to_drv_A": round(d_drv, 2),
                "min_dist_to_catalytic_A": round(d_cat, 2),
                "in_active_site_5A": bool(d_drv <= 5.0),
                "in_flap_45_55": bool(pos in FLAP_RANGE),
                "structural_zone": zone,
            }
        )
    return pd.DataFrame(rows)


def make_figure2(merged: pd.DataFrame, mw_p: float, out_path: Path) -> None:
    sns.set_theme(style="whitegrid", context="notebook")
    fig = plt.figure(figsize=(14.8, 9.8))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.05, 1.0], width_ratios=[1.45, 1.0], hspace=0.36, wspace=0.28)

    zone_palette = {
        "Active-Site Pocket (≤5 Å)": "#b91c1c",
        "Active-Site Flap (≤5 Å)": "#ea580c",
        "Flap Hinge/Region (45–55)": "#d97706",
        "Distal / Compensatory (>5 Å)": "#2563eb",
        "Catalytic Triad (25–27)": "#7c3aed",
    }

    # Panel A (top spanning full width): Sequence-to-Structure 1D-3D Resistance Track
    ax_top = fig.add_subplot(gs[0, :])
    ax_top.axvspan(45, 55, color="#fef3c7", alpha=0.55, zorder=0, label="Flap Region (45–55)")
    ax_top.axvspan(24.5, 27.5, color="#ede9fe", alpha=0.65, zorder=0, label="Catalytic Triad (D25–G27)")

    bar_colors = [
        zone_palette[z] if sig else "#cbd5e1"
        for z, sig in zip(merged["structural_zone"], merged["is_major_drv_pos"])
    ]
    ax_top.bar(merged["position"], np.maximum(merged["log2_or"], 0), color=bar_colors, width=0.82, edgecolor="none", zorder=2)
    ax_top.axhline(2.0, color="#64748b", linestyle="--", linewidth=1.1, label="Major DRV threshold (OR ≥ 4)")

    # Secondary axis: 3D distance to Darunavir (inverted visual intuition via clean line)
    ax_dist = ax_top.twinx()
    ax_dist.plot(
        merged["position"],
        merged["min_dist_to_drv_A"],
        color="#0f172a",
        linewidth=1.35,
        alpha=0.65,
        linestyle="-",
        label="3D Distance to Darunavir (Å)",
    )
    ax_dist.axhline(5.0, color="#0f172a", linestyle=":", linewidth=1.0, alpha=0.55)
    ax_dist.set_ylabel("Min 3D Distance to Darunavir (Å)", color="#0f172a")
    ax_dist.set_ylim(0, 26)
    ax_dist.grid(False)

    # Label standout clinical positions cleanly
    highlight_pos = [32, 33, 47, 50, 54, 74, 76, 82, 84, 89, 90]
    for _, row in merged[merged["position"].isin(highlight_pos)].iterrows():
        y_pos = max(row["log2_or"], 0) + 0.16
        dx = -1.6 if row["position"] in {32, 89} else (1.5 if row["position"] in {33, 90} else 0.0)
        ax_top.text(
            row["position"] + dx,
            y_pos,
            row["top_mutation"],
            ha="center",
            va="bottom",
            fontsize=8.0,
            fontweight="bold",
            color="#0f172a",
        )

    ax_top.set_xlim(0, 100)
    ax_top.set_ylim(0, max(merged["log2_or"].max() + 1.25, 7.5))
    ax_top.set_title("A. HIV-1 Protease (1–99): Clinical Darunavir Resistance Enrichment Overlaid with 3D Drug Distance (PDB: 2IEN)", fontweight="bold", pad=10)
    ax_top.set_xlabel("Protease Residue Position (1–99)")
    ax_top.set_ylabel("Darunavir Enrichment log2(Odds Ratio)")

    # Combine concise legend
    from matplotlib.patches import Patch
    handles = [
        Patch(facecolor="#b91c1c", label="Major DRV: Active-Site (≤5 Å)"),
        Patch(facecolor="#ea580c", label="Major DRV: Active-Site Flap (≤5 Å)"),
        Patch(facecolor="#d97706", label="Major DRV: Flap Hinge (45–55)"),
        Patch(facecolor="#2563eb", label="Major DRV: Distal/Compensatory (>5 Å)"),
        Patch(facecolor="#cbd5e1", label="Non-major / Polymorphic"),
    ]
    ax_top.legend(handles=handles, frameon=True, fontsize=8.0, ncol=3, loc="upper left")

    # Panel B (bottom left): 3D Distance vs Clinical Resistance Strength
    ax_sc = fig.add_subplot(gs[1, 0])
    for z, grp in merged.groupby("structural_zone"):
        sig_g = grp[grp["is_major_drv_pos"]]
        ns_g = grp[~grp["is_major_drv_pos"]]
        if len(ns_g) > 0:
            ax_sc.scatter(ns_g["min_dist_to_drv_A"], ns_g["log2_or"], color="#cbd5e1", s=30, alpha=0.75, zorder=2)
        if len(sig_g) > 0:
            ax_sc.scatter(
                sig_g["min_dist_to_drv_A"],
                sig_g["log2_or"],
                color=zone_palette[z],
                s=68,
                alpha=0.92,
                edgecolors="white",
                linewidth=0.6,
                label=z,
                zorder=4,
            )

    ax_sc.axvline(5.0, color="#b91c1c", linestyle="--", linewidth=1.3)
    ax_sc.axhline(2.0, color="#64748b", linestyle="--", linewidth=1.1)
    ax_sc.axvspan(0, 5.0, color="#fef2f2", alpha=0.45, zorder=0)

    offsets = {
        32: (0.65, 0.55),
        47: (0.75, -0.75),
        84: (-1.75, -0.55),
        82: (-1.55, -0.55),
        76: (0.65, -0.45),
        54: (0.65, 0.65),
        33: (0.95, -0.45),
        90: (0.75, 0.55),
        11: (0.55, 0.45),
        10: (-1.35, 0.65),
        71: (0.55, 0.45),
    }
    for _, row in merged[merged["is_major_drv_pos"]].iterrows():
        p = int(row["position"])
        if p in offsets:
            dx, dy = offsets[p]
            ax_sc.annotate(
                row["top_mutation"],
                xy=(row["min_dist_to_drv_A"], row["log2_or"]),
                xytext=(row["min_dist_to_drv_A"] + dx, row["log2_or"] + dy),
                fontsize=8.1,
                fontweight="bold",
                color="#0f172a",
                arrowprops=dict(arrowstyle="-", color="#94a3b8", lw=0.7),
            )

    ax_sc.text(0.4, 6.9, "Direct Pocket\nContacts (≤5 Å)", fontsize=8.5, fontweight="bold", color="#991b1b")
    ax_sc.text(13.0, 6.9, "Distal Allosteric /\nCompensatory Shell", fontsize=8.5, fontweight="bold", color="#1e40af")
    ax_sc.set_xlim(0, 22.5)
    ax_sc.set_ylim(-1.6, 7.6)
    ax_sc.set_title("B. Mechanistic Classification: 3D Distance vs. Resistance Odds", fontweight="bold", pad=10)
    ax_sc.set_xlabel("Minimum Heavy-Atom Distance to Darunavir in 2IEN (Å)")
    ax_sc.set_ylabel("Darunavir Enrichment log2(Odds Ratio)")
    ax_sc.legend(frameon=True, fontsize=7.8, loc="lower right")

    # Panel C (bottom right): 3D Proximity Enrichment Boxplot (Major DRV vs Other Positions)
    ax_box = fig.add_subplot(gs[1, 1])
    plot_b = merged.copy()
    plot_b["Group"] = np.where(plot_b["is_major_drv_pos"], "Major DRV\nPositions", "Other Protease\nPositions")
    sns.boxplot(
        data=plot_b,
        x="Group",
        y="min_dist_to_drv_A",
        palette={"Major DRV\nPositions": "#fca5a5", "Other Protease\nPositions": "#cbd5e1"},
        width=0.5,
        fliersize=0,
        ax=ax_box,
    )
    sns.stripplot(
        data=plot_b,
        x="Group",
        y="min_dist_to_drv_A",
        palette={"Major DRV\nPositions": "#991b1b", "Other Protease\nPositions": "#475569"},
        size=4.8,
        alpha=0.8,
        jitter=0.16,
        ax=ax_box,
    )
    med_maj = merged.loc[merged["is_major_drv_pos"], "min_dist_to_drv_A"].median()
    med_oth = merged.loc[~merged["is_major_drv_pos"], "min_dist_to_drv_A"].median()
    p_str = f"p = {mw_p:.2e}" if mw_p < 0.001 else f"p = {mw_p:.3f}"
    ax_box.text(
        0.5,
        22.5,
        f"Mann-Whitney U: {p_str}\nMedian: {med_maj:.1f} Å vs. {med_oth:.1f} Å",
        ha="center",
        va="top",
        fontsize=8.6,
        fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#991b1b", alpha=0.92),
    )
    ax_box.axhline(5.0, color="#b91c1c", linestyle="--", linewidth=1.1, alpha=0.7)
    ax_box.set_ylim(0, 24.5)
    ax_box.set_title("C. 3D Active-Site Enrichment Test", fontweight="bold", pad=10)
    ax_box.set_xlabel("")
    ax_box.set_ylabel("Min Distance to Darunavir (Å)")

    fig.suptitle(
        "3D Structural Mapping of Clinical Darunavir Resistance onto HIV-1 Protease (PDB: 2IEN, 1.30 Å)",
        fontsize=14.0,
        fontweight="bold",
        y=0.98,
    )
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description="Map clinical HIV-1 PR resistance onto PDB 2IEN.")
    parser.parse_args()

    root = Path(__file__).resolve().parents[1]
    pdb_path = root / "data" / "raw" / "2IEN.pdb"
    pos_path = root / "results" / "tables" / "position_drv_association.csv"
    out_table = root / "results" / "tables" / "structural_3d_resistance_map.csv"
    fig_path = root / "results" / "figures" / "fig2_3d_structural_resistance_map.png"

    geom_df = extract_2ien_geometry(pdb_path)
    pos_df = pd.read_csv(pos_path)
    merged = pos_df.merge(geom_df, on="position", how="inner")
    merged.to_csv(out_table, index=False)

    maj = merged[merged["is_major_drv_pos"]]
    oth = merged[~merged["is_major_drv_pos"]]
    _, mw_p = mannwhitneyu(maj["min_dist_to_drv_A"], oth["min_dist_to_drv_A"], alternative="less")

    make_figure2(merged, float(mw_p), fig_path)

    print("=== 3D Structural Resistance Mapping Summary (PDB: 2IEN) ===")
    print(f"Total major DRV resistance positions (FDR<0.01, OR>=4): {len(maj)}")
    print(
        f"Median 3D distance to Darunavir: Major={maj['min_dist_to_drv_A'].median():.2f} A "
        f"vs Other={oth['min_dist_to_drv_A'].median():.2f} A (Mann-Whitney one-sided p={mw_p:.3e})"
    )
    print("\nBreakdown of Major DRV Positions by Structural Mechanism:")
    print(maj.groupby("structural_zone")["top_mutation"].apply(list).to_string())
    print("\nTop 12 Major DRV Positions (with 3D distance):")
    print(
        maj.sort_values("odds_ratio", ascending=False)
        .head(12)[["top_mutation", "res_mut_pct", "sus_mut_pct", "odds_ratio", "min_dist_to_drv_A", "structural_zone"]]
        .to_string(index=False)
    )
    print(f"\nSaved:\n  - {out_table}\n  - {fig_path}")


if __name__ == "__main__":
    main()
