# CellTypist Performance in Classification of Single Immune Cells

## Task: _Where do cell-type predictions agree and where do they diverge?_

An analysis of how the pretrained CellTypist **`Immune_All_Low`** model labels healthy immune cells from the **Human Immune Health Atlas**: where it agrees with the atlas annotations, where it does not, and which genes drive its decisions. <br>
As an addition, we trained multilayer perceptron (MLP) on the atlas labels to have a non-linear model to compare CellTypist performance with.

**Team:** Four Degrees of Freedom (JKU Linz): Shungo Ikeda, Arina Tsvetkova, Mohamed Ebrahem, Florian Mertens

---

## Overview

The project has two phases.

| Phase | Question | Approach |
|---|---|---|
| **I: Model behaviour** | How do the models label the cells, and how stable are the predictions? | Baseline CellTypist predictions, confusion matrices, UMAPs; MLP trained for comparison |
| **II: What the models learned** | Why do the models make the predictions seen in Phase I? | CellTypist cluster components overview, within-class cell–cell correlation, weights and per-gene contributions, label-mismatch analysis; MLP neuron activations, cell-type similarity, and decision genes |

The atlas annotations are used as reference labels, not as unambiguous ground truth. Atlas labels and CellTypist classes do not always share names or levels of detail, and biological heterogeneity adds further ambiguity, so a prediction that does not match the atlas label is **not automatically a model error**. All comparisons are descriptive.

## Models

### CellTypist `Immune_All_Low` (primary model)

Used as released, without retraining.

- Multinomial logistic regression (a linear classifier) over **98 immune cell types**
- Trained on **6,639 genes**, of which **6,089** are found in our dataset (CellTypist predicts from them)
- Expects log1p-normalised expression scaled to 10,000 counts per cell

Links: [CellTypist models](https://www.celltypist.org/models) · [Domínguez Conde et al., *Science* 2022](https://www.science.org/doi/10.1126/science.abl5197) (*Cross-tissue immune cell analysis reveals tissue-specific features in humans*) · [Teichlab/celltypist](https://github.com/Teichlab/celltypist)

### MLP (comparison model)

A scikit-learn `MLPClassifier` trained on the original atlas `cell_type` labels (36 classes).

| Setting | Value |
|---|---|
| Input | log1p expression of the 2,000 most variable genes, chosen on training cells only|
| Hidden layers | 256 → 128 (ReLU) |
| Regularisation / batch size / max. iterations | `alpha = 1e-3` / 256 / 60 |
| Split | stratified 80/20 train/test (`random_state = 0`): 43,380 training and 10,845 test cells |


## Dataset

**Human Immune Health Atlas** (Gong et al., 2025, [*Nature*](https://doi.org/10.1038/s41586-025-09686-5)), retrieved through [CELLxGENE Census](https://cellxgene.cziscience.com/collections/77f9d7e9-5675-49c3-abed-ce02f39eef1b), Census release **`2025-11-08`**.

We use a balanced subsample of **54,225 cells from 24 healthy donors**, 8 donors in each age group (`<18`, `18–45`, `>45`). The cells were selected as follows:

1. Healthy donors only (`disease = normal`).
2. Donors need at least 2,000 eligible cells covering at least 8 atlas cell types.
3. Up to 100 cells are sampled per donor × atlas cell type.
4. Donor × cell-type groups with fewer than 10 cells are dropped.
5. Random seed `42`. The selected cell IDs are stored in [`data/iha_sample_ids.csv`](data/iha_sample_ids.csv).

Each cell is identified by its Census `soma_joinid`, which is the join key for every per-cell table in this project (in some CSVs the column is called `cell_id`).

In the analysis, the age group stratification was discarded (in spite of we released it in the midpoint submission) to have moderate workload and presentation volume.

## Label handling

Three label columns are kept side by side, and none of them overwrites another:

| Column | Content |
|---|---|
| `cell_type` | Original atlas annotation, never modified |
| `predicted_labels` | CellTypist output |
| `dataset_labels` | Atlas labels after our manual harmonisation (merging synonyms) |

The mapping is stored in a separate csv and is an analysis choice. Atlas types without a clear CellTypist counterpart keep their original label. For ordering and grouping plots, each label is also assigned to a high-level lineage (B cells, T cells, monocytes, …) taken from the [CellTypist Wiki](https://github.com/Teichlab/celltypist_wiki).

## Limitations

- Atlas annotations may differ from CellTypist classes in specificity and biological interpretation, so disagreement with an atlas label does not necessarily mean the prediction is wrong. The harmonised labels are our own manual choice.
- CellTypist (linear) and the MLP (non-linear) work differently, so their internal representations and feature-importance measures are not directly equivalent.
- The interpretability analyses describe model behaviour; they do not by themselves establish causal links between genes, neurons and predictions.

## Use of AI tools

Generative AI was used as a support tool for exploring analysis options, writing plotting code and refining figures. The work was split between an "AI pair" and a "human pair"; their interactions are logged in [`ai-interactions/`](ai-interactions/), the midpoint reflection is in [`ai_reflection_midpoint.md`](ai_reflection_midpoint.md), and the final reflection is in  [`ai_reflection_final.md`](ai_reflection_final.md).

## Team

| Name | GitHub |
|---|---|
| Shungo Ikeda | [@shn-ike](https://github.com/shn-ike) |
| Arina Tsvetkova | [@artsvetkova](https://github.com/artsvetkova) |
| Mohamed Ebrahem | [@almaghawry23](https://github.com/almaghawry23) |
| Florian Mertens | [@MertensFlo](https://github.com/MertensFlo) |

Workload was shared equally.
