"""Build a BLOSUM-style substitution matrix from aligned blocks.

A substitution matrix is not a table of chemical similarity. It is a log-odds
ratio: how often two residues are aligned in real homologous blocks, against
how often they would be aligned by chance. Change which blocks you count — or
how you weight them — and you get a different matrix, which is the whole
meaning of the number in "BLOSUM62".
"""
import numpy as np
from scipy.linalg import expm

AMINO_ACIDS = list("ACDEFGHIKLMNPQRSTVWY")
N_AA = len(AMINO_ACIDS)

# Background frequencies, roughly those of natural proteins.
BACKGROUND = np.array([0.074, 0.025, 0.054, 0.054, 0.047, 0.074, 0.026, 0.068,
                       0.058, 0.099, 0.025, 0.045, 0.039, 0.034, 0.052, 0.057,
                       0.051, 0.073, 0.013, 0.032])
BACKGROUND = BACKGROUND / BACKGROUND.sum()

# Three properties per residue, used to build an exchangeability matrix:
# hydropathy (Kyte-Doolittle), volume (cubic Angstrom / 100), charge.
HYDROPATHY = np.array([1.8, 2.5, -3.5, -3.5, 2.8, -0.4, -3.2, 4.5, -3.9, 3.8,
                       1.9, -3.5, -1.6, -3.5, -4.5, -0.8, -0.7, 4.2, -0.9, -1.3])
VOLUME = np.array([0.89, 1.09, 1.11, 1.38, 1.90, 0.60, 1.53, 1.67, 1.69, 1.67,
                   1.63, 1.14, 1.13, 1.44, 1.73, 0.89, 1.16, 1.40, 2.28, 1.94])
CHARGE = np.array([0, 0, -1, -1, 0, 0, 0.1, 0, 1, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0],
                  dtype=float)


def exchangeability():
    """Symmetric exchange rates: chemically similar residues swap more often.

    This is the 'biology' the simulation knows. The point of the exercise is
    to recover it from alignments without being told.
    """
    h = (HYDROPATHY[:, None] - HYDROPATHY[None, :]) / 4.0
    v = (VOLUME[:, None] - VOLUME[None, :]) / 0.6
    c = (CHARGE[:, None] - CHARGE[None, :]) / 1.0
    distance = np.sqrt(h ** 2 + v ** 2 + c ** 2)
    s = np.exp(-distance)
    np.fill_diagonal(s, 0.0)
    return s


def rate_matrix():
    """Q with the given background as its stationary distribution, scaled to
    one expected substitution per site per unit time."""
    q = exchangeability() * BACKGROUND[None, :]
    np.fill_diagonal(q, -q.sum(axis=1))
    scale = -(BACKGROUND * np.diag(q)).sum()
    return q / scale


def transition_matrix(t):
    return expm(rate_matrix() * t)


def simulate_blocks(rng, n_blocks=400, n_seqs=16, block_len=50,
                    depth_range=(0.08, 1.4)):
    """Aligned blocks, each from a small balanced tree of its own depth.

    Two things matter here. First, a tree rather than a star, so sequences fall
    into related groups. Second, blocks differ in how diverged they are — some
    families are tight, some ancient. Real block databases look like that, and
    it is what gives the clustering threshold something to do.
    """
    blocks, depths = [], []
    for _ in range(n_blocks):
        depth = float(rng.uniform(*depth_range))
        depths.append(depth)
        root = rng.choice(N_AA, size=block_len, p=BACKGROUND)
        seqs = [root]
        while len(seqs) < n_seqs:
            branch = depth / np.log2(len(seqs) + 1)
            seqs = [evolve(rng, s, branch) for s in seqs for _ in range(2)]
        blocks.append(np.array(seqs[:n_seqs]))
    return blocks


def evolve(rng, seq, t):
    """One branch of length t under the rate matrix above."""
    p = transition_matrix(t)
    out = np.empty_like(seq)
    for a in range(N_AA):
        mask = seq == a
        n = int(mask.sum())
        if n:
            out[mask] = rng.choice(N_AA, size=n, p=p[a])
    return out


def cluster_weights(block, identity_threshold):
    """BLOSUM's clustering step: sequences at least `identity_threshold`
    identical are merged into one cluster, and each cluster counts once.

    Without it, a block holding forty near-identical sequences would dominate
    the counts. The threshold is the number in the matrix's name.
    """
    n = len(block)
    parent = list(range(n))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for i in range(n):
        for j in range(i + 1, n):
            if (block[i] == block[j]).mean() >= identity_threshold:
                a, b = find(i), find(j)
                if a != b:
                    parent[a] = b
    clusters = {}
    for i in range(n):
        clusters.setdefault(find(i), []).append(i)
    weights = np.zeros(n)
    for members in clusters.values():
        weights[members] = 1.0 / len(members)
    return weights, len(clusters)


def pair_counts(blocks, identity_threshold=0.62):
    """Weighted counts of every aligned pair, across every column of every
    block. Pairs inside one cluster count less, in proportion to its size."""
    counts = np.zeros((N_AA, N_AA))
    n_clusters = []
    for block in blocks:
        w, k = cluster_weights(block, identity_threshold)
        n_clusters.append(k)
        for i in range(len(block)):
            for j in range(i + 1, len(block)):
                weight = w[i] * w[j]
                if weight == 0:
                    continue
                np.add.at(counts, (block[i], block[j]), weight)
                np.add.at(counts, (block[j], block[i]), weight)
    return counts, float(np.mean(n_clusters))


def log_odds_matrix(counts, half_bits=True):
    """s(a,b) = 2 log2 ( observed pair frequency / expected from the margins ).

    The expected frequency uses the marginals of the counted pairs themselves,
    so the matrix is internally consistent with the blocks it came from.
    """
    q = counts / counts.sum()
    p = q.sum(axis=1)
    expected = np.outer(p, p)
    with np.errstate(divide="ignore", invalid="ignore"):
        s = np.log2(q / expected)
    s = np.nan_to_num(s, neginf=-6.0)
    if half_bits:
        s = np.round(2 * s)
    return s


def score_pair(matrix, a, b):
    return float(matrix[a, b].sum())


def relative_entropy(counts):
    """The matrix's information content in bits per position — how far the
    observed pair frequencies sit from chance. BLOSUM62 is about 0.7 bits."""
    q = counts / counts.sum()
    p = q.sum(axis=1)
    expected = np.outer(p, p)
    with np.errstate(divide="ignore", invalid="ignore"):
        term = q * np.log2(q / expected)
    return float(np.nansum(term))


def local_align_score(matrix, a, b, gap=8.0):
    """Smith-Waterman best local score, linear gap penalty.

    Vectorised a row at a time. The left-neighbour term is a running maximum
    of (row[k] + gap*k), so one `np.maximum.accumulate` does the whole row.
    """
    n, m = len(a), len(b)
    sub = matrix[np.ix_(a, b)]
    prev = np.zeros(m + 1)
    best = 0.0
    index = np.arange(m + 1)
    for i in range(n):
        base = np.zeros(m + 1)
        np.maximum(prev[:-1] + sub[i], prev[1:] - gap, out=base[1:])
        np.maximum(base, 0.0, out=base)
        # left-gap term, resolved in one pass
        running = np.maximum.accumulate(base + gap * index)
        cur = np.maximum(base, running - gap * index)
        best = max(best, float(cur.max()))
        prev = cur
    return best


def embedded_motif_pair(rng, divergence, motif_len=30, flank=60):
    """A homologous motif of the given divergence, buried in unrelated
    sequence on both sides. This is what a database search actually faces."""
    root = rng.choice(N_AA, size=motif_len, p=BACKGROUND)
    motif_a = evolve(rng, root, divergence / 2)
    motif_b = evolve(rng, root, divergence / 2)
    def bury(motif):
        left = rng.choice(N_AA, size=flank, p=BACKGROUND)
        right = rng.choice(N_AA, size=flank, p=BACKGROUND)
        return np.concatenate([left, motif, right])
    return bury(motif_a), bury(motif_b)


def random_pair(rng, length):
    return (rng.choice(N_AA, size=length, p=BACKGROUND),
            rng.choice(N_AA, size=length, p=BACKGROUND))
