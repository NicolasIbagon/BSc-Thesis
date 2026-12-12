<div align="center">

# Graph-based detection of genetic modules and candidate proteins associated with colorectal cancer

**BSc thesis · Systems and Computing Engineering · Pontificia Universidad Javeriana Cali · July 2022**

*"Desarrollo e implementación de una estrategia integrativa para la detección de nuevos módulos genéticos y nuevos genes asociados al inicio y desarrollo del cáncer colorectal"*

[![Thesis PDF](https://img.shields.io/badge/Thesis-PDF%20(Spanish)-B31B1B?logo=adobeacrobatreader&logoColor=white)](Documents/Thesis_Ibagon_Arce.pdf)
![Javeriana Cali](https://img.shields.io/badge/Javeriana%20Cali-2022-1F3B73)
![Python](https://img.shields.io/badge/Python-3.7-3776AB?logo=python&logoColor=white)
![NetworkX](https://img.shields.io/badge/NetworkX-2.6.3-2C7BB6)
![scikit-learn](https://img.shields.io/badge/scikit--learn-1.0.2-F7931E?logo=scikitlearn&logoColor=white)
![pulearn](https://img.shields.io/badge/PU%20Learning-pulearn-6A4CE2)
![Jupyter](https://img.shields.io/badge/Jupyter-notebooks-F37626?logo=jupyter&logoColor=white)
[![License: MIT](https://img.shields.io/badge/License-MIT-2EA44F)](LICENSE)

**Juan David Arce Rentería · Nicolás Ibagón Rivera**  
Director: Dr. Mauricio Alberto Quimbaya Gómez · Co-director: Chrystian Camilo Sosa Arango

</div>

<table align="center">
<tr>
<td align="center"><b>~17,784</b><br/><sub>proteins in the PPI network</sub></td>
<td align="center"><b>5</b><br/><sub>community detection algorithms</sub></td>
<td align="center"><b>85</b><br/><sub>known colorectal cancer proteins</sub></td>
<td align="center"><b>79</b><br/><sub>proposed candidate proteins</sub></td>
</tr>
</table>

<p align="center">
<a href="#overview">Overview</a> ·
<a href="#methods">Methods</a> ·
<a href="#results">Results</a> ·
<a href="#limitations">Limitations</a> ·
<a href="#repository-structure">Repository</a> ·
<a href="#citation">Citation</a>
</p>

---

## Overview

The thesis asks how graph theory, applied to protein–protein interaction (PPI) networks, can be combined with machine learning to identify proteins and interaction modules associated with the onset or progression of colorectal cancer.

We worked on the human interactome published by Gysi et al. (PNAS, 2021), built from 21 public databases of experimentally obtained interactions and provided by the thesis supervisor. Each protein is a node and each physical interaction is an edge. The analyzed network has about **17,784 proteins**.

The work has four stages, one per specific objective:

1. **Biological weighting.** Each protein receives a weight according to the cancer-related gene lists it appears in. Each edge weight is the sum of the weights of its two proteins.
2. **Topology analysis.** Degree, degree distribution, betweenness and closeness centrality, hubs, and the relationship between connectivity and functional weight.
3. **Community detection.** Five algorithms, modular and overlapping, to look for modules enriched in colorectal cancer genes.
4. **Machine learning.** Node2Vec+ embeddings plus topological features, used first with oversampling (SMOTE / G-SMOTE) and then with **Positive-Unlabeled (PU) Learning** to propose new candidate proteins.

```mermaid
flowchart LR
    A[Human PPI network<br/>Gysi et al. 2021] --> B[Biological weighting<br/>6 cancer gene lists]
    B --> C[Topology analysis<br/>degree, betweenness, closeness]
    B --> D[Community detection<br/>Louvain, GMC, LPA, IPCA, Angel]
    B --> E[Node2Vec+ embeddings<br/>128 dims + 3 topological features]
    C --> E
    E --> F[SMOTE / G-SMOTE<br/>4 classifiers]
    E --> G[PU Learning<br/>bagging]
    D --> H[Proposed 30-gene module]
    G --> I[79 candidate proteins]

    classDef data fill:#cce3fd,stroke:#257de0,color:#191919
    classDef step fill:#f5f5f5,stroke:#999999,color:#191919
    classDef out fill:#d4f5ec,stroke:#00a888,color:#191919
    class A data
    class B,C,D,E,F,G step
    class H,I out
```

---

## Methods

### 1. Biological weighting of the network

Each protein gets a weight from six cancer-related gene lists; colorectal cancer genes and driver genes count double.

<details>
<summary><b>Show the weighting table</b></summary>

| Category | Proteins | Source | Weight |
|---|---:|---|---:|
| Cancer-associated (canonical) | 591 | Dressler et al. 2022 | 0.125 |
| Candidate cancer-associated | 2,613 | Dressler et al. 2022 | 0.125 |
| Genomic instability | 439 | Knijnenburg et al. 2015 | 0.125 |
| **Colorectal cancer (known positives)** | **85** | Zhunussova et al. 2019 | **0.25** |
| Driver genes | 446 | Dietlein et al. 2020 | 0.25 |
| Cancer hallmarks | 5,215 | Hanahan & Weinberg 2000/2011 | 0.125 |

</details>

Node weight: *W(u) = Σ wᵢ* over the categories of *u*. Edge weight: *W(e) = W(u) + W(v)*. Edges with weight 0 and the nodes they leave isolated are removed before community detection.

### 2. Topology analysis

Degree, betweenness and closeness centrality were computed in Cytoscape 3.9.2. The degree distribution is consistent with a scale-free network: most proteins have 0 to 20 interactions and hubs are under 2% of nodes. Degree and functional weight correlate with R² = 0.59 across the whole network and R² = 0.87 among colorectal cancer and genomic-instability proteins.

<p align="center"><img src="docs/figures/degree_distribution.png" width="640" alt="Degree distribution of the PPI network on a log-log scale"/></p>

### 3. Community detection

| Algorithm | Type | Communities | Communities with colorectal cancer proteins |
|---|---|---:|---:|
| Asynchronous Label Propagation | modular | 122 | 3 |
| **Greedy Modularity (GMC)** | modular | **44** | **11** |
| Louvain | modular | 9 | 9 |
| IPCA | overlapping | 1,709 | 742 |
| Angel | overlapping | 128 | 3 |

Greedy Modularity gave the most biologically meaningful partition. From it we propose a module of **30 colorectal cancer genes** (including ATM, BRCA1, BRCA2, TP53, CHEK2, MSH6, CDH1, CDKN2A and STK11) inside a community of 2,069 proteins.

<p align="center"><img src="docs/figures/gmc_communities.png" width="640" alt="Known colorectal cancer genes per Greedy Modularity community"/></p>

### 4. Machine learning

- **Features:** 128-dimensional Node2Vec+ embeddings (PecanPy, weighted, *p = q = 1*) plus degree, betweenness and closeness: 131 features per protein, standardized.
- **Strategy 1, oversampling:** SMOTE and G-SMOTE with logistic regression, random forest, KNN and LDA. No model reached the acceptance threshold (recall ≥ 0.8 on the positive class), so this strategy was discarded.
- **Strategy 2, PU Learning:** only 85 proteins are known positives; the rest are treated as *unlabeled*, not as negatives. We used transductive PU bagging (Mordelet & Vert) with `pulearn`, plus a two-step variant, and evaluated the same four classifiers. A protein is proposed as a candidate when at least two accepted models give it a probability ≥ 0.9.

---

## Results

> [!NOTE]
> These are **in silico** predictions: the 79 proteins are *proposed* candidates for further study, not validated cancer genes.

PU Learning proposed **79 candidate proteins** potentially associated with colorectal cancer, among them ETS1, CTNNB1, AR, CREBBP, AKT1, MAPK1, SMARCA4, SRC, HIF1A and PARP1. Fourteen of them had no prior cancer annotation in the lists used (for example YBX1, JUND, FOSL2, GINS2 and NOTCH2NLA).

| PU model (positive class) | Precision | Recall | F1 |
|---|---:|---:|---:|
| Logistic regression | 0.03 | 1.00 | 0.06 |
| Random forest | 0.02 | 1.00 | 0.04 |
| KNN | 0.18 | 0.42 | 0.25 |
| LDA | 0.03 | 1.00 | 0.05 |

## Limitations

- The candidates are **in silico predictions without experimental validation**.
- **Precision is low (0.02–0.03).** The models were selected for recall, so they flag many unlabeled proteins; the probability threshold and the two-model agreement rule are the filter on top of that. Recall was measured on the same known positives used for training, so it is optimistic.
- There are only 85 known positives. More confirmed colorectal cancer proteins would be needed to retrain and evaluate the models properly.
- Community detection, apart from the GMC module, was not useful for predicting individual proteins.

---

## Repository structure

```
BSc-Thesis/
├── Code/
│   ├── Deteccion_de_comunidades.py   # Builds the weighted PPI graph and runs community detection (NetworkX)
│   ├── SMOTE_GSMOTE.ipynb            # Preprocessing, overlapping communities (cdlib: Angel, IPCA),
│   │                                 # Strategy 1: SMOTE + LR / KNN / LDA / QDA / RF
│   └── Pu_Learning.ipynb             # Strategy 2: PU bagging (pulearn) with RF, KNN, LR, LDA,
│                                     # two-step PU variant and candidate selection (p ≥ 0.9)
├── docs/
│   ├── figures/                      # Figures used in this README
│   └── make_figures.py               # Regenerates them from the Excel files
└── Documents/
    ├── Thesis_Ibagon_Arce.pdf        # Full thesis (Spanish)
    ├── Criteria.xlsx                 # Biological criteria and weights per protein, node/edge tables,
    │                                 # degree frequencies and connectivity weights
    └── Communities/                  # Community assignments per algorithm
        ├── louvain_algorithm.xlsx
        ├── Louvain.gephi
        ├── greedy_modularity_excel.xlsx
        ├── asyn_lpa_communities_excel.xlsx
        ├── v2_ipca_algorithm.xlsx
        └── new_angel_algorithm.xlsx
```

## Running the code

The code is kept as it was used for the thesis (comments are in Spanish). It expects input files that are **not included** in this repository:

- `pnas.2025581118.sd02.csv`: the PPI edge list from the supplementary data of Gysi et al. (2021).
- `resultado_pecanpy.emb`: Node2Vec+ embeddings, generated with  
  `pecanpy --input <edges> --output resultado_pecanpy.emb --mode PreCompFirstOrder --extend --weighted --p 1 --q 1`
- `train.csv` / `attempt2.csv`: positive labels and topological features per protein.

Main dependencies: `networkx`, `pandas`, `numpy`, `scikit-learn`, `imbalanced-learn`, `pulearn`, `cdlib`, `gensim`, `pecanpy`, `matplotlib`, `seaborn`. File paths in `Deteccion_de_comunidades.py` are absolute and need to be adjusted.

## Tools

Python 3.7 · NetworkX 2.6.3 · scikit-learn 1.0.2 · pulearn · cdlib · imbalanced-learn · PecanPy (Node2Vec+) · Cytoscape 3.9.2 · Gephi · R 4.1.3 · Excel

## Main references

<details>
<summary><b>Show references</b></summary>

- Gysi, D. M., et al. (2021). Network medicine framework for identifying drug-repurposing opportunities for COVID-19. *PNAS*, 118(19).
- Mordelet, F., & Vert, J.-P. (2014). A bagging SVM to learn from positive and unlabeled examples. *Pattern Recognition Letters*, 37.
- Liu, R., & Krishnan, A. (2021). PecanPy: a fast, efficient and parallelized Python implementation of node2vec. *Bioinformatics*, 37(19).
- Blondel, V. D., et al. (2008). Fast unfolding of communities in large networks. *J. Stat. Mech.*


</details>

The full bibliography is in the thesis PDF.

## Citation

```
Arce Rentería, J. D., & Ibagón Rivera, N. (2022). Desarrollo e implementación de una estrategia
integrativa para la detección de nuevos módulos genéticos y nuevos genes asociados al inicio y
desarrollo del cáncer colorectal [BSc thesis, Pontificia Universidad Javeriana Cali].
```

## License

The code in this repository is released under the [MIT License](LICENSE). The thesis document is © 2022 its authors.
