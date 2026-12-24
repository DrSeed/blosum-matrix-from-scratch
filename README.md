# BLOSUM Matrix From Scratch

> Build the matrix from aligned blocks, and the 62 stops being folklore: it is a clustering threshold. It changes the matrix a lot and changes search performance by 0.014 AUC.

## Demo Output

![Demo](figures/demo.png)

Produced by `demo.py` from simulated protein blocks: the derived 20x20 matrix, what the clustering threshold actually changes, and how the matrix performs against naive identity scoring when searching for a buried motif.

## Why This Exists

A substitution matrix is not a table of chemical similarity. It is a log-odds ratio — how often two residues appear aligned in real homologous blocks, divided by how often they would be by chance — and every number in it is a statement about a particular collection of alignments. Deriving one yourself is about forty lines of code, and doing it is the fastest way to stop treating BLOSUM62 as a constant of nature.

## How It Works

| Function | What it does |
|----------|--------------|
| `exchangeability` / `rate_matrix` | The "biology" the simulation knows: chemically similar residues swap more often. The exercise is to recover it from alignments |
| `simulate_blocks` | Aligned blocks, each from its own small tree with its own depth, so some families are tight and some ancient |
| `cluster_weights` | BLOSUM's clustering step — sequences above the identity threshold are merged and the cluster counts once |
| `pair_counts` | Weighted counts of every aligned pair in every column |
| `log_odds_matrix` | s(a,b) = 2 log2 (observed / expected), rounded to half bits |
| `relative_entropy` | The matrix's information content in bits per position |
| `local_align_score` | Smith-Waterman with a linear gap penalty, vectorised a row at a time |

## Results

150 blocks of 16 sequences, 40 columns each.

The derived matrix reproduces real BLOSUM structure without being told any chemistry: W-W +9 and C-C +5 (rare residues, so an aligned pair is strong evidence), L-I +1, L-V +1, K-R +1, D-E +1, and W-D -2, G-W -2. The off-diagonal scores correlate at r = 0.85 with the log of the true exchange rates used to generate the data.

What the clustering threshold changes:

| Threshold | Clusters per block (of 16) | Relative entropy | Mean diagonal | Mean off-diagonal |
|-----------|---------------------------|------------------|---------------|-------------------|
| 45% | 4.5  | 0.183 bits | +4.00 | -0.47 |
| 62% | 8.0  | 0.204 bits | +4.05 | -0.51 |
| 80% | 12.2 | 0.283 bits | +4.50 | -0.64 |
| 95% | 15.5 | 0.474 bits | +5.20 | -0.98 |

A stricter threshold merges fewer sequences, so more near-identical pairs survive into the counts, so the matrix looks more confident — 2.6 times the information content between 45% and 95%. That is a large change in the numbers.

Now the part worth sitting with. Searching for a 30-residue homologous motif buried in 120 residues of unrelated sequence, 150 true pairs against 150 decoys:

| Motif identity | Log-odds matrix | Identity scoring (+4/-2) |
|----------------|-----------------|--------------------------|
| 56% | 1.000 | 0.993 |
| 32% | **0.920** | 0.732 |
| 22% | **0.703** | 0.612 |
| 14% | 0.526 | 0.572 |

The log-odds matrix is worth a great deal against naive identity scoring in the twilight zone — 0.920 against 0.732 at 32% identity. At 14% identity neither works; both are near chance and the ordering between them is noise.

But comparing the four thresholds against each other on the same task:

| Divergence | 45% | 62% | 80% | 95% | SD between repeat batches |
|------------|-----|-----|-----|-----|---------------------------|
| moderate | 0.909 | 0.908 | 0.915 | 0.907 | 0.007 - 0.015 |
| distant  | 0.687 | 0.690 | 0.686 | 0.677 | 0.013 - 0.025 |

The entire spread across thresholds is 0.014 AUC, which is smaller than the variation between repeat batches of the same test. Changing the threshold transforms the matrix and barely moves the result. The reason is in the arithmetic: scaling every score by a constant cannot change the ranking of ungapped alignments at all, and most of what the threshold does is change the scale. What is left matters only through its interaction with the gap penalty.

## When NOT to Use This

- **For production searching.** Use the real BLOSUM62 or a modern alternative. This derivation is for understanding, and it is fitted to simulated blocks.
- **As evidence that matrix choice never matters.** It matters at the extremes — BLOSUM45 for remote homology, BLOSUM80 for close — and it matters more with real blocks, which differ in composition and not only in divergence. What the demo shows is that the effect is smaller than its reputation and smaller than the gap penalty's.
- **For DNA.** Four nucleotides, usually symmetric and uninformative; a simple match/mismatch score plus a good gap model does the job.
- **Without the clustering step.** Skip it and one over-sampled family dominates the counts. That is what clustering is for, and it is the part people leave out when they reimplement this.

## The Uncomfortable Truth

BLOSUM62, the most-used scoring matrix in biology, was computed by a program with a bug in it: the clustering step was not applied as the paper described. When the calculation was redone correctly in 2008, the corrected matrix performed *worse* in database searches than the buggy one everybody had been using for sixteen years. Nobody noticed for sixteen years because the difference was small — which is the same thing this demo finds from the other direction. The matrix is doing less of the work than the reverence suggests.

## Further Reading

- Dayhoff M. O., Schwartz R. M. & Orcutt B. C. "A model of evolutionary change in proteins." Atlas of Protein Sequence and Structure (1978).
- Altschul S. F. "Amino acid substitution matrices from an information theoretic perspective." Journal of Molecular Biology (1991).
- Henikoff S. & Henikoff J. G. "Amino acid substitution matrices from protein blocks." PNAS (1992).
- Eddy S. R. "Where did the BLOSUM62 alignment score matrix come from?" Nature Biotechnology (2004).
- Styczynski M. P., Jensen K. L., Rigoutsos I. & Stephanopoulos G. "BLOSUM62 miscalculations improve search performance." Nature Biotechnology (2008).
