#!/usr/bin/env python3
"""
Step 2: Clinical Genotype-Phenotype Biostatistics Across 8 FDA-Approved HIV-1 Protease Inhibitors.

Analyzes Stanford HIVdb PI_DataSet.txt (n=2,171 clinical isolates):
  - Position-level and specific-mutation Fisher's exact tests + Benjamini-Hochberg FDR
    for Darunavir (DRV) High-Resistance (>=10x fold-change) vs. Susceptible (<3x)
  - Genetic barrier analysis (mutation burden required for >=10x resistance across all 8 PIs)
  - Cross-resistance Spearman correlation matrix across 8 PIs
  - Generates Publication Figure 1 (fig1_clinical_resistance_landscape.png)
"""

from __future__ import annotations

import argparse
import warnings
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy.stats import fisher_exact, mannwhitneyu, spearmanr

warnings.filterwarnings("ignore")

# Standard HIV-1 Subtype B Consensus Protease sequence (99 aa, Stanford HIVdb / HXB2)
HIV1_PR_CONSENSUS = (
    "PQITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMNLPGRWKPKMIGGIGGFIKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNF"
)
DRUGS = ["NFV", "IDV", "SQV", "ATV", "LPV", "FPV", "TPV", "DRV"]
VALID_AA = set("ACDEFGHIKLMNPQRSTVWY")


def bh_fdr(pvals: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg FDR correction."""
    p = np.asarray(pvals, dtype=float)
    n = len(p)
    order = np.argsort(p)
    ranked = p[order]
    q = np.empty(n, dtype=float)
    prev = 1.0
    for i in range(n - 1, -1, -1):
        val = min(prev, ranked[i] * n / (i + 1))
        q[i] = val
        prev = val
    out = np.empty(n, dtype=float)
    out[order] = q
    return out


def parse_aa_tokens(cell: str) -> set[str]:
    """
    Parse a Stanford HIVdb genotype cell:
      '-' -> consensus wild-type (returns empty mutation set)
      '.', '~', '#', '*', '' -> missing/indel (returns empty)
      'V' or 'I/V' or 'IV' -> returns set of mutated canonical amino acids
    """
    if not isinstance(cell, str):
        return set()
    s = cell.strip().upper()
    if not s or s in {"-", ".", "~", "#", "*"}:
        return set()
    # Extract canonical amino acid letters (handles mixtures like 'I/V' or 'IV')
    return {ch for ch in s if ch in VALID_AA}


def compute_mutation_burden(df: pd.DataFrame) -> np.ndarray:
    p_cols = [f"P{i}" for i in range(1, 100)]
    mat = df[p_cols].values
    counts = np.zeros(len(df), dtype=int)
    for idx in range(len(df)):
        c = 0
        for pos_idx, cell in enumerate(mat[idx]):
            wt = HIV1_PR_CONSENSUS[pos_idx]
            aas = parse_aa_tokens(cell)
            if aas and any(a != wt for a in aas):
                c += 1
        counts[idx] = c
    return counts


def run_drv_associations(df: pd.DataFrame, high_cut: float = 10.0, low_cut: float = 3.0):
    drv_df = df[df["DRV"].notna()].copy()
    drv_df["DRV"] = drv_df["DRV"].astype(float)
    drv_df["log10_DRV"] = np.log10(np.clip(drv_df["DRV"].values, 0.05, None))

    res_mask = (drv_df["DRV"] >= high_cut).values
    sus_mask = (drv_df["DRV"] < low_cut).values
    n_res = int(res_mask.sum())
    n_sus = int(sus_mask.sum())

    pos_rows = []
    mut_rows = []

    for pos in range(1, 100):
        col = f"P{pos}"
        wt = HIV1_PR_CONSENSUS[pos - 1]
        cells = drv_df[col].tolist()
        parsed = [parse_aa_tokens(c) for c in cells]

        # Position-level mutation (any non-WT amino acid)
        is_mut = np.array([any(a != wt for a in s) for s in parsed], dtype=bool)
        a = int((is_mut & res_mask).sum())
        b = int(((~is_mut) & res_mask).sum())
        c = int((is_mut & sus_mask).sum())
        d = int(((~is_mut) & sus_mask).sum())
        _, pval = fisher_exact([[a, b], [c, d]], alternative="two-sided")
        # Haldane-Anscombe corrected Odds Ratio for finite log2(OR)
        or_val = ((a + 0.5) * (d + 0.5)) / ((b + 0.5) * (c + 0.5))

        med_fc_mut = float(drv_df.loc[is_mut, "DRV"].median()) if is_mut.sum() >= 3 else np.nan
        med_fc_wt = float(drv_df.loc[~is_mut, "DRV"].median()) if (~is_mut).sum() >= 3 else np.nan

        # Most common mutant amino acid in DRV-resistant isolates
        aa_counts_res: dict[str, int] = {}
        for flag, s in zip(res_mask, parsed):
            if flag:
                for aa in s:
                    if aa != wt:
                        aa_counts_res[aa] = aa_counts_res.get(aa, 0) + 1
        top_aa = max(aa_counts_res, key=aa_counts_res.get) if aa_counts_res else ""

        pos_rows.append(
            {
                "position": pos,
                "wt_aa": wt,
                "top_res_aa": top_aa,
                "top_mutation": f"{wt}{pos}{top_aa}" if top_aa else f"{wt}{pos}",
                "res_mut_n": a,
                "res_mut_pct": round(100.0 * a / n_res, 2),
                "sus_mut_n": c,
                "sus_mut_pct": round(100.0 * c / n_sus, 2),
                "odds_ratio": round(or_val, 3),
                "log2_or": round(float(np.log2(or_val)), 3),
                "median_drv_fc_mut": round(med_fc_mut, 2) if pd.notna(med_fc_mut) else np.nan,
                "median_drv_fc_wt": round(med_fc_wt, 2) if pd.notna(med_fc_wt) else np.nan,
                "fisher_p": pval,
            }
        )

        # Specific amino-acid substitution level (count >= 10 across DRV cohort)
        all_aas = sorted({aa for s in parsed for aa in s if aa != wt})
        for aa in all_aas:
            has_sub = np.array([aa in s for s in parsed], dtype=bool)
            total_sub = int(has_sub.sum())
            if total_sub < 10:
                continue
            sa = int((has_sub & res_mask).sum())
            sb = int(((~has_sub) & res_mask).sum())
            sc = int((has_sub & sus_mask).sum())
            sd = int(((~has_sub) & sus_mask).sum())
            _, spval = fisher_exact([[sa, sb], [sc, sd]], alternative="two-sided")
            sor = ((sa + 0.5) * (sd + 0.5)) / ((sb + 0.5) * (sc + 0.5))
            med_sub = float(drv_df.loc[has_sub, "DRV"].median())
            _, mw_p = mannwhitneyu(drv_df.loc[has_sub, "DRV"], drv_df.loc[~has_sub, "DRV"], alternative="two-sided")

            mut_rows.append(
                {
                    "mutation": f"{wt}{pos}{aa}",
                    "position": pos,
                    "wt_aa": wt,
                    "mut_aa": aa,
                    "total_n": total_sub,
                    "res_n": sa,
                    "res_pct": round(100.0 * sa / n_res, 2),
                    "sus_n": sc,
                    "sus_pct": round(100.0 * sc / n_sus, 2),
                    "odds_ratio": round(sor, 3),
                    "log2_or": round(float(np.log2(sor)), 3),
                    "median_drv_fc": round(med_sub, 2),
                    "fisher_p": spval,
                    "mw_fc_p": mw_p,
                }
            )

    pos_df = pd.DataFrame(pos_rows)
    pos_df["fdr_q"] = bh_fdr(pos_df["fisher_p"].values)
    pos_df["neg_log10_fdr"] = -np.log10(np.clip(pos_df["fdr_q"].values, 1e-300, 1.0))
    pos_df["is_major_drv_pos"] = (pos_df["fdr_q"] < 0.01) & (pos_df["odds_ratio"] >= 4.0)

    mut_df = pd.DataFrame(mut_rows)
    mut_df["fdr_q"] = bh_fdr(mut_df["fisher_p"].values)
    mut_df["neg_log10_fdr"] = -np.log10(np.clip(mut_df["fdr_q"].values, 1e-300, 1.0))
    mut_df = mut_df.sort_values(["fdr_q", "odds_ratio"], ascending=[True, False]).reset_index(drop=True)
    return pos_df, mut_df, drv_df


def compute_genetic_barrier_and_crossres(df: pd.DataFrame):
    barrier_rows = []
    for drug in DRUGS:
        sub = df[df[drug].notna()].copy()
        sub[drug] = sub[drug].astype(float)
        res = sub[sub[drug] >= 10.0]
        sus = sub[sub[drug] < 3.0]
        barrier_rows.append(
            {
                "drug": drug,
                "n_valid": len(sub),
                "n_high_res": len(res),
                "pct_high_res": round(100.0 * len(res) / len(sub), 1),
                "median_muts_high_res": round(float(res["n_pr_mutations"].median()), 1),
                "iqr_muts_high_res": round(
                    float(res["n_pr_mutations"].quantile(0.75) - res["n_pr_mutations"].quantile(0.25)), 1
                ),
                "median_muts_susc": round(float(sus["n_pr_mutations"].median()), 1),
                "median_fc_all": round(float(sub[drug].median()), 2),
            }
        )
    barrier_df = pd.DataFrame(barrier_rows).sort_values("median_muts_high_res").reset_index(drop=True)

    # Cross-resistance Spearman correlation matrix on log10(FC)
    corr_mat = pd.DataFrame(index=DRUGS, columns=DRUGS, dtype=float)
    for d1 in DRUGS:
        for d2 in DRUGS:
            if d1 == d2:
                corr_mat.loc[d1, d2] = 1.0
                continue
            pair = df[[d1, d2]].dropna()
            if len(pair) >= 20:
                rho = spearmanr(
                    np.log10(np.clip(pair[d1].astype(float).values, 0.05, None)),
                    np.log10(np.clip(pair[d2].astype(float).values, 0.05, None)),
                ).statistic
                corr_mat.loc[d1, d2] = round(float(rho), 3)
            else:
                corr_mat.loc[d1, d2] = np.nan
    return barrier_df, corr_mat


def make_figure1(
    mut_df: pd.DataFrame,
    barrier_df: pd.DataFrame,
    corr_mat: pd.DataFrame,
    drv_df: pd.DataFrame,
    full_df: pd.DataFrame,
    out_path: Path,
) -> None:
    sns.set_theme(style="whitegrid", context="notebook")
    fig, axes = plt.subplots(2, 2, figsize=(14.5, 11.2))
    fig.subplots_adjust(hspace=0.36, wspace=0.28)

    # Panel A: Volcano Plot for specific DRV resistance mutations
    ax = axes[0, 0]
    y_cap = np.minimum(mut_df["neg_log10_fdr"].values, 65.0)
    x_vals = mut_df["log2_or"].values
    sig_res = (mut_df["fdr_q"] < 0.01) & (mut_df["log2_or"] >= 2.0)
    sig_other = (mut_df["fdr_q"] < 0.01) & (~sig_res)
    ns_mask = mut_df["fdr_q"] >= 0.01

    ax.scatter(x_vals[ns_mask], y_cap[ns_mask], color="#cbd5e1", s=26, alpha=0.8, label="Not significant (FDR ≥ 0.01)")
    ax.scatter(x_vals[sig_other], y_cap[sig_other], color="#64748b", s=30, alpha=0.8, label="Moderate / Protective")
    ax.scatter(
        x_vals[sig_res],
        y_cap[sig_res],
        color="#b91c1c",
        s=46,
        alpha=0.88,
        edgecolors="white",
        linewidth=0.4,
        label=f"Strong DRV Resistance (n={int(sig_res.sum())})",
    )
    ax.axhline(2.0, color="#475569", linestyle="--", linewidth=1.1)
    ax.axvline(2.0, color="#475569", linestyle="--", linewidth=1.1)

    # Label top key clinical DRV mutations cleanly without crowding
    top_to_label = ["L33F", "I84V", "V32I", "L90M", "M46I", "I47V", "I54L", "I54M", "L89V", "I50V"]
    offsets = {
        "L33F": (-1.15, 2.5),
        "I84V": (-1.05, -4.5),
        "V32I": (0.40, 2.0),
        "L90M": (-1.05, 3.0),
        "M46I": (-1.15, 3.5),
        "I47V": (0.45, 2.0),
        "I54L": (0.45, -1.5),
        "I54M": (0.45, 1.5),
        "L89V": (-1.15, -4.0),
        "I50V": (0.55, 2.5),
    }
    sub_lbl = mut_df[mut_df["mutation"].isin(top_to_label)]
    for _, row in sub_lbl.iterrows():
        m = row["mutation"]
        yv = min(row["neg_log10_fdr"], 65.0)
        dx, dy = offsets.get(m, (0.15, 1.2))
        ax.annotate(
            m,
            xy=(row["log2_or"], yv),
            xytext=(row["log2_or"] + dx, yv + dy),
            fontsize=8.2,
            fontweight="bold",
            color="#7f1d1d",
            arrowprops=dict(arrowstyle="-", color="#94a3b8", lw=0.7),
        )

    ax.set_xlim(-3.2, 8.2)
    ax.set_ylim(-2, 70)
    ax.set_title("A. Darunavir (DRV) Resistance Mutations Volcano Plot", fontweight="bold", pad=10)
    ax.set_xlabel("log2(Odds Ratio) [DRV ≥10× vs. <3×]")
    ax.set_ylabel("-log10(Benjamini-Hochberg FDR q-value)")
    ax.legend(frameon=True, fontsize=8.0, loc="upper left")

    # Panel B: Genetic Barrier across 8 Protease Inhibitors
    ax = axes[0, 1]
    drug_order = barrier_df["drug"].tolist()
    b_rows = []
    for d in drug_order:
        sub = full_df[full_df[d].notna()].copy()
        sub[d] = sub[d].astype(float)
        res_m = sub.loc[sub[d] >= 10.0, "n_pr_mutations"]
        for v in res_m:
            b_rows.append({"Drug": d, "Mutations": v})
    bdf = pd.DataFrame(b_rows)
    pal = {d: ("#b91c1c" if d == "DRV" else ("#0f766e" if d in {"TPV", "LPV"} else "#94a3b8")) for d in drug_order}
    sns.boxplot(data=bdf, x="Drug", y="Mutations", order=drug_order, palette=pal, width=0.58, fliersize=2.0, ax=ax)
    for idx, row in barrier_df.iterrows():
        ax.text(
            idx,
            row["median_muts_high_res"] + 0.55,
            f"{row['median_muts_high_res']:.0f}",
            ha="center",
            va="bottom",
            fontsize=8.5,
            fontweight="bold",
            color="#0f172a",
            bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.8),
        )
    ax.set_title("B. Genetic Barrier: Mutations Required for ≥10× Resistance", fontweight="bold", pad=10)
    ax.set_xlabel("FDA-Approved Protease Inhibitor (Ordered by Barrier)")
    ax.set_ylabel("Number of Protease Mutations per Isolate")

    # Panel C: Cross-Resistance Heatmap across 8 PIs
    ax = axes[1, 0]
    sns.heatmap(
        corr_mat.astype(float),
        annot=True,
        fmt=".2f",
        cmap="YlGnBu",
        vmin=0.35,
        vmax=1.0,
        linewidths=0.6,
        cbar_kws={"label": "Spearman ρ (log10 Fold-Change)"},
        annot_kws={"size": 8.5, "weight": "bold"},
        ax=ax,
    )
    ax.set_title("C. Clinical Cross-Resistance Across 8 Protease Inhibitors", fontweight="bold", pad=10)

    # Panel D: Darunavir Fold-Change Escalation by Mutation Burden
    ax = axes[1, 1]
    bins = [-1, 3, 7, 11, 15, 50]
    labels = ["0–3", "4–7", "8–11", "12–15", "≥16"]
    drv_plot = drv_df.copy()
    drv_plot["mut_bin"] = pd.cut(drv_plot["n_pr_mutations"], bins=bins, labels=labels)
    sns.boxplot(
        data=drv_plot,
        x="mut_bin",
        y="log10_DRV",
        color="#fee2e2",
        width=0.56,
        fliersize=2.3,
        ax=ax,
    )
    ax.axhline(np.log10(3.0), color="#0f766e", linestyle="--", linewidth=1.3, label="Susceptible (< 3×)")
    ax.axhline(np.log10(10.0), color="#b91c1c", linestyle="--", linewidth=1.3, label="High Resistance (≥ 10×)")

    # Annotate % high resistant per bin cleanly at top
    bin_pcts = drv_plot.groupby("mut_bin", observed=False)["DRV"].apply(lambda s: 100.0 * (s >= 10.0).mean())
    bin_ns = drv_plot.groupby("mut_bin", observed=False)["DRV"].count()
    for idx, lbl in enumerate(labels):
        ax.text(
            idx,
            2.72,
            f"{bin_pcts[lbl]:.0f}% ≥10×\n(n={int(bin_ns[lbl])})",
            ha="center",
            va="top",
            fontsize=8.0,
            fontweight="bold",
            color="#7f1d1d",
        )
    ax.set_ylim(-0.9, 2.85)
    ax.set_title("D. Darunavir High Genetic Barrier: Potency vs. Mutation Load", fontweight="bold", pad=10)
    ax.set_xlabel("Accumulated HIV-1 Protease Mutations")
    ax.set_ylabel("log10(Darunavir Fold-Change Resistance)")
    ax.legend(frameon=True, fontsize=8.2, loc="lower right")

    fig.suptitle(
        "Clinical HIV-1 Protease Drug Resistance Landscape (Stanford HIVdb, n = 2,171 Isolates)",
        fontsize=14.2,
        fontweight="bold",
        y=0.98,
    )
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description="Statistical analysis of HIV-1 protease resistance mutations.")
    parser.parse_args()

    root = Path(__file__).resolve().parents[1]
    raw_tsv = root / "data" / "raw" / "PI_DataSet.txt"
    table_dir = root / "results" / "tables"
    fig_path = root / "results" / "figures" / "fig1_clinical_resistance_landscape.png"

    df = pd.read_csv(raw_tsv, sep="\t", na_values=["NA", ""], low_memory=False)
    df["n_pr_mutations"] = compute_mutation_burden(df)

    pos_df, mut_df, drv_df = run_drv_associations(df)
    barrier_df, corr_mat = compute_genetic_barrier_and_crossres(df)

    pos_df.to_csv(table_dir / "position_drv_association.csv", index=False)
    mut_df.to_csv(table_dir / "mutation_drv_association.csv", index=False)
    barrier_df.to_csv(table_dir / "drug_genetic_barrier_summary.csv", index=False)
    corr_mat.to_csv(table_dir / "drug_cross_resistance_spearman.csv")

    make_figure1(mut_df, barrier_df, corr_mat, drv_df, df, fig_path)

    print("=== Top 12 Darunavir Resistance Mutations (Fisher Exact + BH-FDR) ===")
    print(
        mut_df.head(12)[
            ["mutation", "res_pct", "sus_pct", "odds_ratio", "median_drv_fc", "fdr_q"]
        ].to_string(index=False)
    )
    print("\n=== Genetic Barrier Across 8 Protease Inhibitors ===")
    print(barrier_df.to_string(index=False))
    print("\n=== Major DRV-Associated Positions (FDR < 0.01 & OR >= 4.0) ===")
    maj = pos_df[pos_df["is_major_drv_pos"]].sort_values("odds_ratio", ascending=False)
    print(f"Count: {len(maj)} positions -> {maj['top_mutation'].tolist()}")
    print(f"\nSaved Figure 1: {fig_path}")


if __name__ == "__main__":
    main()
