# Medulloblastoma molecular subgroup classification

A reproducible machine learning project in R investigating whether transcriptomic profiles can distinguish the four major molecular subgroups of medulloblastoma (WNT, SHH, Group3 and Group4) using a small subset of expression features.

## Project background

This project extends my coursework in the PhD-level course *Artificial Intelligence and Machine Learning for Biomedical and Clinical Research*. Building on my original analysis, I developed a reproducible R workflow with stricter separation of model development and evaluation, an assessment of potential batch effects, and a systematic investigation of feature selection and model sparsity.

## Research questions

- **Classification (completed):** Can medulloblastoma molecular subgroups be accurately classified using gene expression profiles, and which transcriptional features contribute to their discrimination?
- **Regression (planned):** Which transcriptional features are associated with MYC expression in medulloblastoma, and are these associations independent of molecular subgroup membership?

## Dataset

The analysis uses [GSE85217](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE85217), comprising 763 primary medulloblastoma samples and 21,641 gene-level expression features from [Cavalli et al. (2017), *Intertumoral Heterogeneity within Medulloblastoma Subgroups*, Cancer Cell](https://doi.org/10.1016/j.ccell.2017.05.005).

My original coursework used the [Medulloblastoma omics data collection on Kaggle](https://www.kaggle.com/datasets/alexandervc/medulloblastoma-omics-data). This extended analysis retrieves the expression data and sample metadata directly from GEO to improve data provenance and reproducibility.

The deposited microarray data were previously quality-controlled, RMA-normalized and log2-transformed using a custom Brainarray chip definition file. All expression features were initially retained, including those without an HGNC symbol.

## Methodology

- Data quality assessment, exploratory PCA and sample correlation analysis.
- Stratified 80/20 split (612 training and 151 test samples), with five-fold cross-validation on the training set.
- Multinomial Ridge, LASSO and Elastic Net logistic regression, compared with a majority-class baseline. Feature standardization and regularized feature selection were performed within fitting partitions. Hyperparameters were selected using macro F1-score.
- Scan-date-grouped cross-validation to assess sensitivity to potential technical variation, and 50 LASSO fits to assess feature selection stability.
- Separate binary LASSO classification of Group3 versus Group4.

**Model selection rationale:** The dataset contains substantially more gene expression features (21,641) than training samples (612), increasing the risk of overfitting. Regularized logistic regression was selected to address this issue while enabling the investigation of individual gene contributions to molecular subgroup classification.

| Model | Rationale |
|---|---|
| Majority baseline | Provides a reference based on subgroup frequencies alone. |
| Ridge (L2) | Shrinks coefficients while retaining all features, providing a reference without explicit feature selection. |
| LASSO (L1) | Sets some coefficients to zero, enabling feature selection and the development of sparse gene panels. |
| Elastic Net (L1 + L2) | Combines shrinkage and feature selection and can retain groups of correlated expression features. |

Using the same logistic regression framework allows comparison of regularization strategies without changing the underlying model family.

```mermaid
flowchart TD
    A[("GSE85217<br/>763 tumors | 21,641 features")] --> B["Data preparation and quality control"]
    B --> C("Stratified 80/20 split")

    C --> D["Training set<br/>612 samples"]
    C --> T["Held-out test set<br/>151 samples"]

    subgraph DEV["MODEL DEVELOPMENT"]
        direction TB
        D --> E["Exploratory analysis<br/>PCA and scan-date assessment"]
        E --> F["Five-fold cross-validation<br/>Ridge, Elastic Net and LASSO<br/>Select lambda using macro F1"]
        F -.-> G["Robustness and sparsity<br/>Grouped CV | Feature stability"]
        F --> P["Select preferred configuration<br/>48-feature LASSO"]
        P --> H["Finalize models on training data<br/>Multiclass and Group3 vs Group4"]
    end

    subgraph TEST["FINAL EVALUATION"]
        direction TB
        J["Held-out evaluation<br/>Fixed models, no further tuning"]
        J --> K["Preferred model results<br/>97.35% accuracy | 96.72% macro F1"]
    end

    H --> J
    T --> J

    classDef data fill:#F1F4F7,stroke:#60758A,color:#203040,stroke-width:1.5px;
    classDef train fill:#E6F2FA,stroke:#0077BB,color:#15384D,stroke-width:1.5px;
    classDef heldout fill:#FFF0E1,stroke:#EE7733,color:#603515,stroke-width:2px;
    classDef preferred fill:#DDF3EE,stroke:#009988,color:#134B42,stroke-width:2px;
    classDef diagnostic fill:#F1F4F7,stroke:#718096,color:#34465A,stroke-dasharray:4 3;

    class A,B,C data;
    class D,E,F,H train;
    class T,J heldout;
    class P,K preferred;
    class G diagnostic;
    style DEV fill:#F5FAFD,stroke:#93B8D0,color:#15384D,stroke-width:1px;
    style TEST fill:#FFFAF3,stroke:#E3B58C,color:#603515,stroke-width:1px;
```

| Step | Aim |
|---|---|
| 00. Project setup | Establish a consistent R environment and reproducible analysis settings. |
| 01. Data acquisition | Retrieve expression data and sample metadata directly from GEO. |
| 02. Data cleaning and QC | Verify data integrity, sample alignment and feature annotations. |
| 03. Data partitioning | Separate training and test samples and establish stratified CV folds. |
| 03b. Batch effect exploration | Assess potential technical variation associated with scan dates. |
| 04. Exploratory analysis | Examine expression distributions, subgroup separation and feature variability. |
| 05. Classification | Develop and compare classifiers, assess robustness and feature stability, and select a parsimonious model. |
| 07. Model evaluation | Evaluate finalized classifiers on held-out samples and visualize their performance. |

## Key results

A **48-feature LASSO model**, selected before test evaluation based on the cross-validation trade-off between predictive performance and model complexity, correctly classified **147 of 151 held-out samples (97.35%)** while retaining only 0.22% of the original expression features.

| Model | Features | CV macro F1 | Test accuracy | Test macro F1 |
|---|---:|---:|---:|---:|
| Majority baseline | 0 | 14.95% | 43.05% | 15.05% |
| Ridge | 21,641 | 97.99% | 98.01% | 97.37% |
| Elastic Net | 263 | 98.02% | 98.01% | 97.33% |
| LASSO | 113 | 98.17% | 97.35% | 96.72% |
| LASSO (preferred) | 48 | 97.51% | 97.35% | 96.72% |

Feature counts refer to models fitted on the full training set. The 48- and 113-feature LASSO models produced identical test predictions. Scan-date-grouped CV of LASSO achieved a macro F1-score of 98.19% after retuning lambda. The stability analysis of the 113-feature configuration identified eight features selected in all 50 fits. The separate 50-feature binary classifier achieved 95.70% test accuracy on 93 Group3/Group4 samples.

![LASSO model sparsity and performance](results/figures/12_lasso_panel_performance.png)

![Cross-validation versus held-out testing](results/figures/17_classification_performance.png)

Additional results: [PCA](results/figures/03_pca.png) · [Test confusion matrices](results/figures/14_test_confusion_matrices.png) · [Feature stability](results/figures/16_lasso_feature_stability.png) · [Result tables](results/tables/).

## Reproducibility

Developed in R 4.4.1 with package versions recorded in `renv.lock`. From the repository root, run:

```r
renv::restore()
source("run_all.R")
```

The pipeline downloads the public GEO data, prepares the dataset, fits the classification models and generates the results. The scan-date analysis requires downloading approximately 3 GB of raw CEL data, with additional disk space for extraction. Raw data, checkpoints and fitted model objects are excluded from version control and regenerated locally.

- `scripts/`: numbered analysis scripts
- `results/figures/`: PNG and PDF figures
- `results/tables/`: evaluation metrics, predictions and selected feature annotations

## Limitations and future work

The original microarray normalization preceded the project-specific data split. Thus, despite training-only model development, this analysis does not fully reproduce prospective independent sample processing. The test set is from the same previously explored cohort and provides internal, not external, validation. Published subgroup labels were informed partly by expression data, so the task is reproduction of existing molecular labels rather than independent clinical diagnosis.

Scan date is an incomplete batch proxy, so residual technical variation cannot be excluded. No additional batch correction was applied. CV results used for tuning may be optimistic, panel size selection is exploratory, and selection frequencies from overlapping fits do not establish validated biomarkers.

**Project status:** Classification complete. MYC expression regression, detailed biological interpretation and independent external validation are planned future work.

## Acknowledgements

After completing my initial project during the course, I used OpenAI's ChatGPT as an AI assistant to revise the project. Specifically, ChatGPT helped me with R code development and debugging, improving reproducibility, and documentation. I executed the analyses, reviewed the outputs and made the final methodological decisions.
