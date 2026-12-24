"""Derive BLOSUM-style matrices from simulated blocks, see what the clustering
threshold changes, and test what the matrix is worth in a search.
Writes figures/demo.png and results/summary.csv."""
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

from blosum import (AMINO_ACIDS, N_AA, exchangeability, simulate_blocks,
                    pair_counts, log_odds_matrix, relative_entropy,
                    local_align_score, embedded_motif_pair, random_pair)

SEED = 79
N_BLOCKS = 150
N_SEQS = 16
BLOCK_LEN = 40
THRESHOLDS = [0.45, 0.62, 0.80, 0.95]
GAP = 8.0
N_PAIRS = 150
FLANK = 60
MOTIF = 30
TEST_DIVERGENCES = [0.6, 1.2, 1.8, 2.4]
THRESHOLD_TEST_DIVERGENCES = [1.2, 1.8]
N_BATCHES = 3
IDENTITY_MATRIX = np.where(np.eye(N_AA, dtype=bool), 4.0, -2.0)


def auc(positive, negative):
    u = mannwhitneyu(positive, negative, alternative="greater").statistic
    return float(u / (len(positive) * len(negative)))


def test_batch(rng, divergence):
    pairs = [embedded_motif_pair(rng, divergence, MOTIF, FLANK)
             for _ in range(N_PAIRS)]
    decoys = [random_pair(rng, 2 * FLANK + MOTIF) for _ in range(N_PAIRS)]
    identity = float(np.mean([
        (a[FLANK:FLANK + MOTIF] == b[FLANK:FLANK + MOTIF]).mean()
        for a, b in pairs]))
    return pairs, decoys, identity


def search_auc(matrix, pairs, decoys, gap=GAP):
    pos = [local_align_score(matrix, a, b, gap) for a, b in pairs]
    neg = [local_align_score(matrix, a, b, gap) for a, b in decoys]
    return auc(pos, neg)


def main():
    os.makedirs("figures", exist_ok=True)
    os.makedirs("results", exist_ok=True)
    rng = np.random.default_rng(SEED)

    blocks = simulate_blocks(rng, N_BLOCKS, N_SEQS, BLOCK_LEN,
                             depth_range=(0.05, 1.0))

    matrices, rows = {}, []
    truth = exchangeability()
    off = ~np.eye(N_AA, dtype=bool)
    for threshold in THRESHOLDS:
        counts, mean_clusters = pair_counts(blocks, threshold)
        m = log_odds_matrix(counts)
        matrices[threshold] = m
        rows.append(dict(table="matrix", threshold=threshold,
                         mean_clusters_per_block=mean_clusters,
                         relative_entropy_bits=relative_entropy(counts),
                         diagonal_mean=float(np.diag(m).mean()),
                         offdiagonal_mean=float(m[off].mean()),
                         corr_with_true_exchangeability=float(
                             np.corrcoef(m[off], np.log(truth[off]))[0, 1])))
    mdf = pd.DataFrame(rows)

    # Does the matrix earn its keep against naive identity scoring?
    rows = []
    for divergence in TEST_DIVERGENCES:
        pairs, decoys, identity = test_batch(rng, divergence)
        for name, matrix in (("log-odds (62%)", matrices[0.62]),
                             ("identity +4/-2", IDENTITY_MATRIX)):
            rows.append(dict(table="scoring", divergence=divergence,
                             motif_identity=identity, scheme=name,
                             auc=search_auc(matrix, pairs, decoys)))
    sdf = pd.DataFrame(rows)

    # Does the clustering threshold matter? Repeat batches give the noise floor.
    rows = []
    for divergence in THRESHOLD_TEST_DIVERGENCES:
        for batch in range(N_BATCHES):
            pairs, decoys, identity = test_batch(rng, divergence)
            for threshold in THRESHOLDS:
                rows.append(dict(table="threshold", divergence=divergence,
                                 batch=batch, threshold=threshold,
                                 auc=search_auc(matrices[threshold], pairs,
                                                decoys)))
    tdf_raw = pd.DataFrame(rows)
    tdf = (tdf_raw.groupby(["divergence", "threshold"], as_index=False)
                  .agg(auc_mean=("auc", "mean"), auc_sd=("auc", "std"))
                  .assign(table="threshold"))

    pd.concat([mdf, sdf, tdf], ignore_index=True).to_csv(
        "results/summary.csv", index=False)

    fig, axes = plt.subplots(1, 3, figsize=(16, 4.8))

    ax = axes[0]
    m = matrices[0.62]
    im = ax.imshow(m, cmap="RdBu_r", vmin=-6, vmax=10)
    ax.set_xticks(range(N_AA), AMINO_ACIDS, fontsize=6)
    ax.set_yticks(range(N_AA), AMINO_ACIDS, fontsize=6)
    r = mdf.loc[mdf.threshold == 0.62, "corr_with_true_exchangeability"].iloc[0]
    ax.set_title(f"Derived from blocks, clustering at 62%\n"
                 f"off-diagonal r = {r:.2f} with the true exchange rates")
    fig.colorbar(im, ax=ax, label="score (half bits)")

    ax = axes[1]
    ax.plot(mdf.threshold, mdf.relative_entropy_bits, "o-", color="#4C72B0")
    ax.set_xlabel("Clustering threshold (the number in the name)")
    ax.set_ylabel("Relative entropy (bits)", color="#4C72B0")
    ax.tick_params(axis="y", labelcolor="#4C72B0")
    ax.set_title("What the number changes")
    ax.grid(alpha=0.3)
    ax2 = ax.twinx()
    ax2.plot(mdf.threshold, mdf.mean_clusters_per_block, "s--", color="#C44E52")
    ax2.set_ylabel(f"clusters per block (of {N_SEQS})", color="#C44E52")
    ax2.tick_params(axis="y", labelcolor="#C44E52")

    ax = axes[2]
    for name, style in (("log-odds (62%)", "o-"), ("identity +4/-2", "s--")):
        sub = sdf[sdf.scheme == name].sort_values("motif_identity")
        ax.plot(sub.motif_identity * 100, sub.auc, style, label=name)
    spread = tdf.groupby("divergence").auc_mean.agg(lambda v: v.max() - v.min())
    ax.set_xlabel("Identity across the buried motif (%)")
    ax.set_ylabel("AUC, true motif pair vs decoy")
    ax.set_title("Scoring scheme vs clustering threshold\n"
                 f"(threshold spread: {spread.max():.3f} AUC)")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)

    fig.suptitle("BLOSUM from scratch: a log-odds ratio, and a clustering threshold",
                 fontsize=13)
    fig.tight_layout()
    fig.savefig("figures/demo.png", dpi=130)

    print(mdf.to_string(index=False, float_format=lambda v: f"{v:.3f}"))
    print()
    print(sdf.to_string(index=False, float_format=lambda v: f"{v:.3f}"))
    print()
    print(tdf.to_string(index=False, float_format=lambda v: f"{v:.4f}"))
    print("\nsome entries from the 62% matrix:")
    for a, b in (("L", "I"), ("L", "V"), ("K", "R"), ("D", "E"), ("W", "W"),
                 ("C", "C"), ("W", "D"), ("G", "W")):
        i, j = AMINO_ACIDS.index(a), AMINO_ACIDS.index(b)
        print(f"  {a}-{b}: {matrices[0.62][i, j]:+.0f}")


if __name__ == "__main__":
    main()
