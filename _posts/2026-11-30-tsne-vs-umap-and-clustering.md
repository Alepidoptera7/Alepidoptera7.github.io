---
title: "t-SNE vs UMAP, and a practical logic for clustering"
description: The mathematical formulation of t-SNE and UMAP, what their objectives do and do not preserve, code to make and compare both, and a step-by-step approach to choosing a clustering method and resolution.
tags: [single-cell, visualization, clustering, python, tutorial]
math: true
---

## Nonlinear dimensionality reduction by neighbour embedding

t-SNE and UMAP are nonlinear dimensionality-reduction methods. Let
$$X = \{x_1, \dots, x_N\} \subset \mathbb{R}^D$$ be the data, here cells
described by the expression of $$D$$ highly variable genes. Both methods
seek a low-dimensional configuration
$$Y = \{y_1, \dots, y_N\} \subset \mathbb{R}^d$$, with $$d \ll D$$ and
most often $$d = 2$$, whose pairwise relationships resemble those in
$$X$$. They belong to the family of *neighbour-embedding* methods (Böhm,
Berens & Kobak, 2022), which share three components:

1. a set of **input affinities** that describe, for each point, which other
   points are its near neighbours in $$\mathbb{R}^D$$;
2. a **similarity kernel** in $$\mathbb{R}^d$$ that turns embedding distances
   into comparable affinities;
3. a **loss function** comparing the two. Its gradient decomposes into
   *attraction* between neighbours and *repulsion* between all pairs.

The reason for working with *local* affinities is the **manifold hypothesis**:
high-dimensional data tend to concentrate near a manifold of much lower
intrinsic dimension. For single-cell data this is biologically plausible.
Although each cell is measured on thousands of genes, cell states vary along a
comparatively small number of coordinated programmes, such as lineage,
differentiation stage and cell cycle. On a curved manifold, Euclidean distance
in $$\mathbb{R}^D$$ approximates the intrinsic (geodesic) distance only over
short ranges. Neighbour embeddings therefore trust small distances and
deliberately discard large ones, in the tradition of Isomap and locally linear
embedding.

Both losses are non-convex. The resulting embedding is therefore a local
optimum that depends on the initialisation and the random seed, which limits
how the resulting coordinates can be interpreted.

## t-SNE

### Input affinities: a Gaussian neighbour-selection model

The probabilistic language of t-SNE comes from its predecessor, Stochastic
Neighbour Embedding (Hinton & Roweis, 2002). For each point $$x_i$$, a
Gaussian kernel centred on $$x_i$$ defines a distribution over the other
points:

$$
p_{j \mid i} = \frac{\exp\!\left(-\lVert x_i - x_j \rVert^2 / 2\sigma_i^2\right)}
{\sum_{k \neq i} \exp\!\left(-\lVert x_i - x_k \rVert^2 / 2\sigma_i^2\right)},
\qquad p_{i \mid i} = 0 .
$$

Here $$p_{j \mid i}$$ is the probability that $$x_i$$ would select $$x_j$$ as its
neighbour if neighbours were sampled in proportion to their density under that
Gaussian. This is the basis of the "probabilities" in t-SNE: a kernel-density
model of neighbour choice, not a generative model of the data.

The bandwidth $$\sigma_i$$ is set separately for each point. A binary search
finds the $$\sigma_i$$ at which the *perplexity* of $$P_i$$ equals a
user-specified value:

$$
\mathrm{Perp}(P_i) = 2^{H(P_i)}, \qquad
H(P_i) = -\sum_{j} p_{j \mid i} \log_2 p_{j \mid i} .
$$

Perplexity can be read as the effective number of neighbours. Values of 5–50
are typical, with 30 a common default. Because $$\sigma_i$$ shrinks in dense
regions and grows in sparse ones, every point ends up with the same effective
neighbourhood size. In practice, $$p_{j \mid i}$$ is computed only over about
$$3 \times$$ perplexity nearest neighbours and set to zero elsewhere
(van der Maaten, 2014).

The conditional probabilities are symmetrised into a joint distribution over
pairs:

$$
p_{ij} = \frac{p_{j \mid i} + p_{i \mid j}}{2N},
\qquad \sum_{i \neq j} p_{ij} = 1 .
$$

### Output affinities: a heavy-tailed kernel

In the embedding, similarities are measured with a Student's *t* kernel with
one degree of freedom (a Cauchy kernel), normalised over all pairs:

$$
q_{ij} = \frac{\left(1 + \lVert y_i - y_j \rVert^2\right)^{-1}}
{\sum_{k \neq l} \left(1 + \lVert y_k - y_l \rVert^2\right)^{-1}} .
$$

The heavy tail addresses the *crowding problem* (van der Maaten & Hinton,
2008). Two dimensions do not have room for all the points that are
moderately distant from a given point in $$\mathbb{R}^D$$. A heavy-tailed
kernel lets moderately dissimilar points be placed much further apart in the
embedding than they are in the data, which produces t-SNE's well-separated
clusters.

### Objective: Kullback–Leibler divergence

t-SNE minimises the Kullback–Leibler divergence of $$Q$$ from $$P$$:

$$
C = \mathrm{KL}(P \,\Vert\, Q) = \sum_{i \neq j} p_{ij} \log \frac{p_{ij}}{q_{ij}}
  = \underbrace{\sum_{i \neq j} p_{ij} \log p_{ij}}_{\text{constant in } Y}
  \; - \; \sum_{i \neq j} p_{ij} \log q_{ij} .
$$

Since the first term does not depend on $$Y$$, minimising $$C$$ is equivalent
to maximising the cross-entropy term $$\sum_{i \neq j} p_{ij} \log q_{ij}$$.
That term is the expected log-likelihood of the embedding's pair distribution
$$Q$$ under the data's pair distribution $$P$$. This is the precise sense in
which t-SNE can be said to maximise a likelihood. There is no likelihood for
the data $$X$$ themselves, only agreement between two distributions over pairs
of points.

The asymmetry of the KL divergence determines what t-SNE preserves. A pair
with large $$p_{ij}$$ (true neighbours) placed far apart, giving small
$$q_{ij}$$, incurs a large cost. A pair with small $$p_{ij}$$ placed close
together incurs very little. The objective therefore enforces local
neighbourhoods and is largely indifferent to large-scale arrangement.

The gradient has a simple physical interpretation:

$$
\frac{\partial C}{\partial y_i}
= 4 \sum_{j \neq i} \left(p_{ij} - q_{ij}\right)
\left(1 + \lVert y_i - y_j \rVert^2\right)^{-1} \left(y_i - y_j\right).
$$

The $$p_{ij}$$ terms act as springs pulling neighbours together; the
$$q_{ij}$$ terms push all points apart.

### Optimisation in practice

The objective is minimised by gradient descent with momentum. During an
initial phase of *early exaggeration*, all $$p_{ij}$$ are multiplied by a
factor (typically 12 for the first 250 iterations), which strengthens attraction
and lets clusters form before fine structure is refined. Exact gradients cost
$$O(N^2)$$. The Barnes–Hut approximation reduces this to $$O(N \log N)$$
(van der Maaten, 2014), and FFT-accelerated interpolation (FIt-SNE) to
roughly $$O(N)$$ (Linderman *et al.*, 2019). Historically $$Y$$ was
initialised randomly. Initialising from the first two principal components
preserves considerably more global structure (Kobak & Berens, 2019) and is now
the default in scikit-learn.

## UMAP

### The manifold assumptions

UMAP, *Uniform Manifold Approximation and Projection* (McInnes, Healy &
Melville, 2018), makes the manifold hypothesis explicit. It assumes that:

1. the data are **uniformly distributed** on a Riemannian manifold
   $$\mathcal{M}$$;
2. the Riemannian metric is **locally constant**, or can be approximated as
   such; and
3. the manifold is **locally connected**.

Real data are almost never sampled uniformly. UMAP resolves this by giving up
a single global metric. Instead, it gives each point its own local metric,
scaled so that, under each point's local metric, the data are uniformly
distributed. In practice, distances around $$x_i$$ are measured in units of
the distance to its $$k$$-th nearest neighbour: in dense regions a unit of
distance is short, in sparse regions it is long. Under assumption 2, each
of these local metrics is valid within a neighbourhood. Under assumption 3,
every point must be connected to at least one neighbour.

The result is a family of local metric spaces that are mutually incompatible:
the distance from $$x_i$$ to $$x_j$$ need not equal the distance from
$$x_j$$ to $$x_i$$. UMAP reconciles them using fuzzy topology. Each local
neighbourhood is encoded as a fuzzy simplicial set, in which an edge's
membership strength expresses how confidently the two points are connected
on $$\mathcal{M}$$. The local sets are then merged by a fuzzy union into a
single weighted graph that approximates the manifold's topology. The embedding
is constructed as a fuzzy simplicial set in $$\mathbb{R}^2$$ whose structure
is as close as possible to this one.

Each formula below implements one of these steps.

### Input affinities: a fuzzy neighbourhood graph

For each point, let $$\rho_i$$ be the distance to its nearest neighbour, and let
$$k$$ be the `n_neighbors` parameter. Directed membership strengths are
defined over the $$k$$ nearest neighbours as

$$
v_{j \mid i} = \exp\!\left( -\frac{\max\left(0,\, d(x_i, x_j) - \rho_i\right)}{\sigma_i} \right),
$$

where $$\sigma_i$$ is chosen so that
$$\sum_{j} v_{j \mid i} = \log_2 k$$. The normalisation by $$\sigma_i$$ is
the local metric that makes the data appear uniform around $$x_i$$
(assumption 1). Subtracting $$\rho_i$$ implements local connectivity
(assumption 3): every point is fully connected ($$v = 1$$) to at least its
nearest neighbour, however isolated it is. Computationally, choosing
$$\sigma_i$$ per point plays the same role as perplexity calibration in
t-SNE. The two directions, which come from two different local metrics, are
reconciled with a fuzzy-set union (the probabilistic t-conorm):

$$
v_{ij} = v_{j \mid i} + v_{i \mid j} - v_{j \mid i}\, v_{i \mid j} .
$$

Unlike t-SNE's $$p_{ij}$$, these weights are **not normalised** to sum to one.

### Output similarities

In the embedding, similarity is

$$
w_{ij} = \left(1 + a \lVert y_i - y_j \rVert^{2b}\right)^{-1},
$$

where $$a$$ and $$b$$ are fitted from the `min_dist` and `spread`
parameters. With $$a = b = 1$$ this is exactly t-SNE's Cauchy kernel without
normalisation. Smaller `min_dist` values correspond to kernels that allow
tighter packing.

### Objective: fuzzy-set cross-entropy

UMAP minimises a binary cross-entropy summed over all pairs:

$$
\mathcal{L} = \sum_{i \neq j}
\Big[ \underbrace{v_{ij} \log \frac{v_{ij}}{w_{ij}}}_{\text{attraction}}
\; + \; \underbrace{(1 - v_{ij}) \log \frac{1 - v_{ij}}{1 - w_{ij}}}_{\text{repulsion}} \Big].
$$

Because there is no global normalisation constant, the loss decomposes over
pairs. It can be optimised by stochastic gradient descent, sampling edges of
the graph for attraction and random non-neighbours (*negative sampling*) for
repulsion, at a cost roughly linear in $$N$$. By default the embedding is
initialised with a spectral layout (Laplacian eigenmaps) of the graph.

### Theory and practice

The manifold derivation tells us what UMAP assumes, and therefore where it can
mislead. Discrete cell types are better described as several separate
manifolds than as one connected manifold; UMAP's local-connectivity
assumption still forces every point to have neighbours, which can link
populations that are biologically distinct. The uniformity assumption means
that sampling density is treated as an artefact to be corrected rather than
as signal.

Two later analyses refine how UMAP should be understood. Damrich & Hamprecht
(2021) showed that, because of negative sampling, the loss UMAP actually
optimises differs from the stated cross-entropy and corresponds to much
stronger attraction relative to repulsion. Böhm, Berens & Kobak (2022) placed
t-SNE and UMAP on a single *attraction–repulsion spectrum*. On this view, UMAP
behaves approximately like t-SNE with exaggerated attraction, which accounts
for its more compact clusters and more continuous structures. Separately,
Kobak & Linderman (2021) showed that UMAP's reputation for preserving global
structure comes largely from its spectral initialisation. t-SNE initialised
from PCA performs comparably.

## Side by side

| | t-SNE | UMAP |
|:--|:--|:--|
| Input affinities | Gaussian conditional probabilities; bandwidth set by perplexity; symmetrised by averaging; normalised over all pairs | Exponential membership strengths shifted by nearest-neighbour distance; bandwidth set by $$k$$; symmetrised by fuzzy union; unnormalised |
| Embedding kernel | Student's *t*, one degree of freedom: $$(1 + d^2)^{-1}$$ | $$(1 + a\,d^{2b})^{-1}$$, with $$a, b$$ from `min_dist` and `spread` |
| Loss | $$\mathrm{KL}(P \,\Vert\, Q)$$ | Binary (fuzzy-set) cross-entropy |
| Optimisation | Gradient descent with early exaggeration; Barnes–Hut or FFT approximation | Stochastic gradient descent with negative sampling |
| Cost | $$O(N \log N)$$ (Barnes–Hut), about $$O(N)$$ (FIt-SNE) | About $$O(N)$$ per epoch |
| Default initialisation | PCA (scikit-learn 1.2+); random in older implementations | Spectral layout of the neighbour graph |
| Embedding new points | Not in the original method; supported by some implementations (e.g. openTSNE) | Supported (`transform`) |
| Main parameters | Perplexity (≈ 30) | `n_neighbors` (15), `min_dist` (0.1 in umap-learn, 0.5 in scanpy) |

## What can and cannot be inferred from an embedding

The formulation above determines which properties of t-SNE and UMAP
coordinates reflect properties of the data.

**Supported by the method:**
- **Local neighbourhoods.** Both losses heavily penalise separating true
  neighbours, so points whose embedding coordinates are close are generally
  neighbours in $$\mathbb{R}^D$$.
- **Annotation.** Labelling embedded points with gene expression, sample,
  batch or quality-control metrics shows how these variables vary across local
  neighbourhoods. This is the most defensible use of an embedding.

**Not supported by the method:**
- **Cluster size and density.** The per-point bandwidths ($$\sigma_i$$)
  deliberately equalise effective neighbourhood size, removing density
  information. In UMAP this follows directly from the assumption that data
  are uniformly distributed on the manifold. Density-preserving variants exist
  (densMAP, den-SNE; Narayan, Berger & Cho, 2021). A dense population and a diffuse one of the same size can
  occupy similar areas in the embedding.
- **Distances between clusters.** The KL objective barely penalises
  misplacing dissimilar pairs, and the heavy-tailed kernel stretches moderate
  distances. The separation between clusters is therefore weakly constrained
  and depends on initialisation, exaggeration and seed.
- **Axes and orientation.** The loss is invariant to rotation, reflection
  and translation, so the axes carry no meaning.
- **Topology.** Continuous trajectories may be broken into discrete islands,
  and distinct populations may be merged, depending on parameters.

Chari & Pachter (2023) quantified these distortions on single-cell data and
argued against using two-dimensional embeddings for quantitative inference.

> t-SNE and UMAP coordinates are the solution of an optimisation that
> approximates neighbourhood relationships. They are suitable for displaying
> results, not for measuring them. Clustering, distance calculations and
> trajectory inference belong in the original high-dimensional space; the
> two-dimensional embedding is then used to display their results.

## Example: PBMC 3k in scanpy

This uses the classic 10x Genomics dataset of about 2,700 blood cells, which
scanpy downloads for you. The code was written for scanpy 1.10 or later.

```bash
mamba create -n embed -c conda-forge python=3.12 scanpy python-igraph leidenalg umap-learn scikit-learn matplotlib
mamba activate embed
```

### Standard preprocessing

```python
import numpy as np
import matplotlib.pyplot as plt
import scanpy as sc

adata = sc.datasets.pbmc3k()
adata.var_names_make_unique()

# Basic QC
sc.pp.filter_cells(adata, min_genes=200)
sc.pp.filter_genes(adata, min_cells=3)
adata.var["mt"] = adata.var_names.str.startswith("MT-")
sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], inplace=True)
adata = adata[adata.obs["pct_counts_mt"] < 5].copy()

# Normalise, log-transform, pick informative genes
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)
sc.pp.highly_variable_genes(adata, n_top_genes=2000)
adata = adata[:, adata.var["highly_variable"]].copy()

# Neighbour graph computed directly on the highly variable genes
sc.pp.neighbors(adata, n_neighbors=15, use_rep="X")
```

The neighbour graph built here is the foundation for UMAP **and** for
clustering. Both use the same idea of "who is close to whom", computed on the
2,000 highly variable genes.

### Cluster, then embed both ways

```python
# Leiden clustering on the high-dimensional neighbour graph,
# not on embedding coordinates
sc.tl.leiden(adata, resolution=0.5, flavor="igraph", n_iterations=2,
             directed=False, key_added="leiden_0.5")

# The two embeddings, from the same genes
sc.tl.umap(adata)                       # uses the neighbour graph
sc.tl.tsne(adata, use_rep="X", perplexity=30)

fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
sc.pl.tsne(adata, color="leiden_0.5", ax=axes[0], show=False,
           title="t-SNE (perplexity 30)", legend_loc="on data")
sc.pl.umap(adata, color="leiden_0.5", ax=axes[1], show=False,
           title="UMAP (n_neighbors 15)", legend_loc="on data")
plt.tight_layout()
plt.savefig("tsne_vs_umap.png", dpi=150)
```

The flavor, iteration and direction settings are given explicitly because
scanpy's Leiden defaults are changing in its next major version. Being
explicit keeps your results the same when you upgrade.

Both embeddings carry the same cluster labels, because the labels come from
a single clustering of the neighbour graph. The positions of the clusters
differ. In t-SNE embeddings of these data the clusters are typically of
similar size and evenly separated, whereas UMAP typically places the T and NK
cell clusters adjacent to each other and the monocyte and dendritic cell
clusters together.

### See how much the settings matter

To make the point concrete, run both methods directly on the same expression
matrix with different settings. These use scikit-learn and umap-learn
directly, so they work the same way regardless of scanpy version.

```python
import umap
from sklearn.manifold import TSNE

X = adata.X.toarray()              # cells x highly variable genes
labels = adata.obs["leiden_0.5"].cat.codes

def show(ax, emb, title):
    ax.scatter(emb[:, 0], emb[:, 1], c=labels, s=2, cmap="tab20")
    ax.set_title(title, fontsize=10)
    ax.set_xticks([]); ax.set_yticks([])

fig, axes = plt.subplots(2, 3, figsize=(13, 8))

# Row 1: t-SNE at three perplexities
for ax, perp in zip(axes[0], [5, 30, 300]):
    emb = TSNE(perplexity=perp, init="pca", random_state=0).fit_transform(X)
    show(ax, emb, f"t-SNE, perplexity={perp}")

# Row 2: UMAP with different neighbourhood sizes and packing
for ax, (nn, md) in zip(axes[1], [(5, 0.1), (15, 0.5), (100, 0.5)]):
    emb = umap.UMAP(n_neighbors=nn, min_dist=md, random_state=0).fit_transform(X)
    show(ax, emb, f"UMAP, n_neighbors={nn}, min_dist={md}")

plt.tight_layout()
plt.savefig("embedding_parameters.png", dpi=150)
```

And the random seed alone:

```python
fig, axes = plt.subplots(1, 3, figsize=(13, 4))
for ax, seed in zip(axes, [0, 1, 2]):
    emb = umap.UMAP(random_state=seed).fit_transform(X)
    show(ax, emb, f"UMAP, seed={seed}")
plt.tight_layout()
plt.savefig("umap_seeds.png", dpi=150)
```

The cluster labels are identical across these embeddings because they come
from one clustering run. The size, separation and position of each cluster in
the embedding change with the parameters and the seed. Relative position in
an embedding is therefore not, on its own, evidence of a biological
relationship.

### The same in Seurat

```r
library(Seurat)
library(patchwork)

pbmc <- NormalizeData(pbmc) |>
  FindVariableFeatures(nfeatures = 2000) |>
  ScaleData()
hvg <- VariableFeatures(pbmc)

pbmc <- FindNeighbors(pbmc, features = hvg)
pbmc <- FindClusters(pbmc, resolution = 0.5, algorithm = 4)   # 4 = Leiden
pbmc <- RunUMAP(pbmc, features = hvg)
pbmc <- RunTSNE(pbmc, features = hvg, perplexity = 30)

DimPlot(pbmc, reduction = "tsne", label = TRUE) +
  DimPlot(pbmc, reduction = "umap", label = TRUE)
```

Here `pbmc` is a Seurat object created from the same 10x data with
`Read10X()` and `CreateSeuratObject()`, after the same QC filtering. Seurat
runs Leiden through the leidenbase R package, so no Python setup is needed.

## A practical logic for clustering

### Rule 1: cluster in the high-dimensional space, not on embedding coordinates

Never use the t-SNE or UMAP coordinates as the input to clustering for your
final results. For the reasons given in "What can and cannot be inferred from an embedding" above,
those coordinates distort distances and densities, and change with the seed.
Cluster on:

- the **neighbour graph** built from the expression data, as above; or
- a **batch-corrected representation** if you have several samples or
  batches (e.g. Harmony or scVI), so you don't get clusters that are really
  just batches.

### Rule 2: for single-cell data, use a graph and Leiden

The standard approach, used by both scanpy and Seurat, is:

1. Build a k-nearest-neighbour graph of cells from their expression profiles
   (`n_neighbors` around 10–30).
2. Find communities in that graph with the **Leiden** algorithm.

Leiden (Traag, Waltman & van Eck, 2019) improves on the older Louvain
algorithm, which can produce clusters that aren't even internally connected.
Graph clustering scales to millions of cells and doesn't need you to say how
many clusters you expect. Instead, its **resolution** parameter controls how
fine-grained the clusters are.

### Rule 3: choose the resolution on purpose

There's no single "correct" number of clusters. Different resolutions answer
different questions, such as "T cells vs B cells" or "naive vs memory CD4 T
cells". Make the choice with evidence:

**a. Scan a range and see how clusters split.**

```python
resolutions = [0.2, 0.4, 0.6, 0.8, 1.0, 1.5]
for r in resolutions:
    sc.tl.leiden(adata, resolution=r, flavor="igraph", n_iterations=2,
                 directed=False, key_added=f"leiden_{r}")
    print(r, adata.obs[f"leiden_{r}"].nunique(), "clusters")
```

Well-behaved data shows clusters **splitting** as resolution rises, rather
than being reshuffled. In R, the `clustree` package draws this as a tree
across resolutions, which makes unstable splits easy to spot.

**b. Check stability by reclustering subsamples.**

Real clusters should survive if you drop 20% of the cells and recluster. The
adjusted Rand index (ARI) measures agreement: 1 means identical, around 0
means no better than chance.

```python
from sklearn.metrics import adjusted_rand_score

def subsample_stability(adata, res, frac=0.8, n_rounds=5):
    scores = []
    for i in range(n_rounds):
        rng = np.random.default_rng(i)
        idx = rng.choice(adata.n_obs, int(frac * adata.n_obs), replace=False)
        sub = adata[idx].copy()
        sc.pp.neighbors(sub, n_neighbors=15, use_rep="X")
        sc.tl.leiden(sub, resolution=res, flavor="igraph", n_iterations=2,
                     directed=False, key_added="sub")
        full = adata.obs[f"leiden_{res}"].iloc[idx]
        scores.append(adjusted_rand_score(full, sub.obs["sub"]))
    return np.mean(scores)

for r in resolutions:
    print(f"resolution {r}: stability ARI = {subsample_stability(adata, r):.2f}")
```

Stability usually drops as resolution rises. A sharp drop is a sign you've
started splitting noise.

**c. Check that every cluster has its own markers.**

This is the most important check. A cluster is only worth keeping if some
genes clearly distinguish it from the others.

```python
key = "leiden_0.5"
sc.tl.rank_genes_groups(adata, key, method="wilcoxon")
sc.pl.rank_genes_groups_dotplot(adata, n_genes=4)

# Known PBMC markers, to label clusters
markers = {
    "T cells": ["CD3E", "IL7R", "CD8A"],
    "B cells": ["MS4A1", "CD79A"],
    "NK cells": ["GNLY", "NKG7"],
    "CD14 monocytes": ["CD14", "LYZ"],
    "FCGR3A monocytes": ["FCGR3A", "MS4A7"],
    "Dendritic cells": ["FCER1A", "CST3"],
    "Platelets": ["PPBP"],
}
sc.pl.dotplot(adata, markers, groupby=key)
```

- Two clusters with the same markers? Merge them, or lower the resolution.
- One cluster with two clear marker sets? Raise the resolution, or
  **subcluster** just that group (`sc.tl.leiden(..., restrict_to=(key, ["3"]))`).
- A cluster defined only by mitochondrial genes, ribosomal genes or high
  counts? Probably low-quality cells or doublets, not a cell type. Go back to
  QC.

**d. Colour the UMAP by sample and QC metrics.**

A cluster that comes from one sample, or that lines up with
`pct_counts_mt` or `total_counts`, is a warning sign.

```python
sc.pl.umap(adata, color=["leiden_0.5", "total_counts", "pct_counts_mt"], ncols=3)
```

### Rule 4: outside single-cell data, match the method to the question

| Situation | Method | Notes |
|:--|:--|:--|
| Thousands of cells or more | kNN graph + Leiden | Tune resolution as above |
| Bulk RNA-seq samples (tens to hundreds) | Hierarchical clustering on correlation of top variable genes | Shows structure at every level; pair it with a heatmap |
| You know how many groups to expect, roughly round and similar in size | k-means | Fast; you must choose *k*; use silhouette scores to compare choices |
| Groups of different shapes and densities, with outliers | HDBSCAN | No *k* needed; labels outliers as noise; struggles in very high dimensions |
| You want a probability for each assignment | Gaussian mixture model | Choose the number of components with BIC |
| Exploratory partitioning of an existing embedding | Clustering on UMAP coordinates | Inherits the embedding's distortions; not for final results |

For bulk RNA-seq, here's a quick sample-level clustering in R, starting from
the DESeq2 object (`dds`) built in my kallisto vs STAR post:

```r
library(DESeq2)

vsd <- vst(dds)                                      # variance-stabilised counts
top <- head(order(rowVars(assay(vsd)), decreasing = TRUE), 500)
d   <- as.dist(1 - cor(assay(vsd)[top, ]))           # correlation distance
hc  <- hclust(d, method = "average")
plot(hc, main = "Samples, top 500 variable genes")
cutree(hc, k = 2)                                    # group labels for 2 clusters
```

If samples cluster by batch, extraction date or sequencing run rather than by
condition, you've learned something important before running any statistics.

### A checklist

1. QC first: remove empty droplets, low-quality cells and doublets (e.g.
   scDblFinder, scrublet).
2. Normalise and select highly variable genes.
3. If there are several samples or batches, integrate (Harmony, scVI) and
   cluster on the integrated space.
4. Build the neighbour graph and run Leiden at several resolutions.
5. Pick a resolution using splitting behaviour, subsample stability and,
   above all, marker genes.
6. Annotate clusters with known markers; merge or subcluster as needed.
7. Only then compute the t-SNE or UMAP embedding and use it to display the
   results, annotated by cluster, sample and key genes.

## Summary

- **t-SNE and UMAP** both preserve local neighbourhoods and both distort
  everything else. UMAP is faster and the usual default. With PCA
  initialisation, t-SNE does about as well on global structure.
- **Do not take measurements from embedding coordinates.** Cluster sizes,
  distances between clusters, densities and axes are not meaningful.
  Annotating the embedding with genes, samples and QC metrics is.
- **Cluster on the neighbour graph in the high-dimensional (or integrated)
  space** with Leiden, and choose the resolution with stability checks and
  marker genes, not from the appearance of the embedding.

## References

- van der Maaten L., Hinton G. (2008). Visualizing data using t-SNE.
  *Journal of Machine Learning Research* 9:2579–2605.
  [jmlr.org](https://jmlr.org/papers/v9/vandermaaten08a.html)
- Hinton G., Roweis S. (2002). Stochastic neighbor embedding.
  *Advances in Neural Information Processing Systems* 15:857–864.
- van der Maaten L. (2014). Accelerating t-SNE using tree-based algorithms.
  *Journal of Machine Learning Research* 15:3221–3245.
  [jmlr.org](https://jmlr.org/papers/v15/vandermaaten14a.html)
- Linderman G.C. *et al.* (2019). Fast interpolation-based t-SNE for improved
  visualization of single-cell RNA-seq data. *Nature Methods* 16:243–245.
  [doi:10.1038/s41592-018-0308-4](https://doi.org/10.1038/s41592-018-0308-4)
- McInnes L., Healy J., Melville J. (2018). UMAP: Uniform Manifold
  Approximation and Projection for dimension reduction.
  [arXiv:1802.03426](https://arxiv.org/abs/1802.03426)
- Becht E. *et al.* (2019). Dimensionality reduction for visualizing
  single-cell data using UMAP. *Nature Biotechnology* 37:38–44.
  [doi:10.1038/nbt.4314](https://doi.org/10.1038/nbt.4314)
- Kobak D., Berens P. (2019). The art of using t-SNE for single-cell
  transcriptomics. *Nature Communications* 10:5416.
  [doi:10.1038/s41467-019-13056-x](https://doi.org/10.1038/s41467-019-13056-x)
- Kobak D., Linderman G.C. (2021). Initialization is critical for preserving
  global data structure in both t-SNE and UMAP. *Nature Biotechnology*
  39:156–157.
  [doi:10.1038/s41587-020-00809-z](https://doi.org/10.1038/s41587-020-00809-z)
- Narayan A., Berger B., Cho H. (2021). Assessing single-cell transcriptomic
  variability through density-preserving data visualization.
  *Nature Biotechnology* 39:765–774.
  [doi:10.1038/s41587-020-00801-7](https://doi.org/10.1038/s41587-020-00801-7)
- Damrich S., Hamprecht F.A. (2021). On UMAP's true loss function.
  *Advances in Neural Information Processing Systems* 34:5798–5809.
- Böhm J.N., Berens P., Kobak D. (2022). Attraction-repulsion spectrum in
  neighbor embeddings. *Journal of Machine Learning Research* 23(95):1–32.
  [jmlr.org](https://jmlr.org/papers/v23/21-0055.html)
- Traag V.A., Waltman L., van Eck N.J. (2019). From Louvain to Leiden:
  guaranteeing well-connected communities. *Scientific Reports* 9:5233.
  [doi:10.1038/s41598-019-41695-z](https://doi.org/10.1038/s41598-019-41695-z)
- Chari T., Pachter L. (2023). The specious art of single-cell genomics.
  *PLOS Computational Biology* 19(8):e1011288.
  [doi:10.1371/journal.pcbi.1011288](https://doi.org/10.1371/journal.pcbi.1011288)
- Heumos L. *et al.* (2023). Best practices for single-cell analysis across
  modalities. *Nature Reviews Genetics* 24:550–572.
  [doi:10.1038/s41576-023-00586-w](https://doi.org/10.1038/s41576-023-00586-w)
- Wolf F.A., Angerer P., Theis F.J. (2018). SCANPY: large-scale single-cell
  gene expression data analysis. *Genome Biology* 19:15.
  [doi:10.1186/s13059-017-1382-0](https://doi.org/10.1186/s13059-017-1382-0)
