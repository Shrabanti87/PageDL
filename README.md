# PageDL

**PageDL** is an R package for predicting clinical outcomes from **bulk** or
**cell-type-specific** molecular data. It supports binary outcomes such as
treatment response, multiclass outcomes such as molecular subtype, survival,
and continuous outcomes. Users can supply curated pathways, cell-state
signatures, or spatial niche gene sets. Optional literature evidence and LLM
tools can help identify relevant pathways or assign prior weights to supplied
gene sets.

PageDL fits models for each pathway in bulk data, or for each pathway and cell
type in cell-type-specific data. A second-stage ensemble combines the model
predictions. Users can select pathways by predictive performance and genes
within pathways by importance and stability. For cell-type-specific analyses,
an entropy-based index summarizes whether a pathway's predictive signal is
concentrated in one or a few cell types or spread across them.

## What PageDL Is For

PageDL is designed for analyses where the user has:

- an omics matrix, such as RNA expression or protein abundance, measured in bulk
  or resolved by cell type;
- pathway or gene-set definitions, for example MSigDB/Reactome/KEGG/user lists;
- an outcome, such as response/non-response, survival time/status, subtype, or
  a continuous phenotype/score;
- optional celltype names and aliases;
- optional literature prior information.

The main idea is:

```text
omics data + pathway definitions + outcome
        -> pathway models (bulk) or pathway-by-cell-type models
        -> base learners and ensembles
        -> AUC/C-index, SP95, pathway selection, gene selection
```

## Important LLM Design Choice

PageDL should **not** rely on an LLM to invent complete gene sets from scratch.
LLMs often return very small marker-style lists, such as 2-3 genes, which are
not ideal for pathway-based prediction.

The recommended PageDL workflow is:

1. Provide curated pathways/gene sets, such as MSigDB signatures.
2. Let the LLM curate disease/outcome-relevant **biological concepts** and/or
   score prior evidence.
3. PageDL maps those concepts back to the user-provided pathway list and runs
   only the matched curated pathways.

For example:

```text
LLM concept: AKT_activation
Matched user/MSigDB pathway: HALLMARK_PI3K_AKT_MTOR_SIGNALING
Genes used for modeling: genes from the supplied MSigDB pathway
```

This keeps PageDL literature-aware while keeping gene membership curated,
interpretable, and large enough for prediction.

In `pathway_select()`, this behavior is controlled by:

```r
llm.mode = "curate"
llm.curate.action = "match_pathways"
```

For example, if the user supplies 1000 MSigDB/user pathways and the LLM
curates concepts that match 100 of them, PageDL runs those 100 matched
user-provided pathways. The mapping is returned in:

```r
res$llm.concept.map
```

Users who want to model raw LLM gene sets directly can instead set
`llm.curate.action = "add_signatures"`, although this is less recommended
because LLM gene lists can be small or incomplete.

## Installation

Install PageDL from GitHub:

```r
if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
remotes::install_github("Shrabanti87/PageDL@main", upgrade = "never")
```

If the GitHub API returns HTTP 401 and you already have PageDL's R dependencies
installed, use the public source archive:

```r
archive <- tempfile(fileext = ".tar.gz")
url <- "https://github.com/Shrabanti87/PageDL/archive/refs/heads/main.tar.gz"
stopifnot(download.file(url, archive, mode = "wb") == 0L)
install.packages(archive, repos = NULL, type = "source")
```

Install from a local checkout:

```r
install.packages("remotes")
remotes::install_local(".")
```

Load the package:

```r
library(PageDL)
```

Check model backend versions:

```r
pagedl_model_info()
```

## Quick Start: Reproduce the Binary Example

This example uses the bundled protein data and two fixed pathways. It runs
three repeats of 3-fold CV, then evaluates the combined pathway models on the
separate bundled test set. It does not use an LLM or require an API key.

```r
library(PageDL)
packageVersion("PageDL")
data(pagedl_example)
data(pagedl_test_example)

x <- pagedl_example$data_to_pass
y <- pagedl_example$outcome
pathways <- pagedl_example$pathways[c("akt", "complement")]
models <- c("RF", "EN")

# 1. Per-pathway AUC and SP95
set.seed(1)
path_res <- pathway_select(
  outcome.type = "binary", outcome = y, data = x, features = pathways,
  models.indiv = models, iter = 3, num.folds = 3,
  ensemble = TRUE, models.ens = "EN"
)
print(round(path_res$auc, 3))
print(round(path_res$SP.95, 3))

# 2. Training CV with both pathways, one row per ensemble model
set.seed(1)
train_res <- Train_perform_CV(
  outcome.type = "binary", outcome = y, train_data = x, features = pathways,
  models.indiv = models, iter = 3, num.folds = 3,
  ensemble = TRUE, models.ens = "EN"
)
print(train_res[, c("model", "auc", "sp95")], row.names = FALSE)

# 3. Independent test with both pathways, one row per ensemble model
set.seed(1)
test_res <- Test_perform(
  outcome.type = "binary", outcome = y, train_data = x, features = pathways,
  test_data = pagedl_test_example$test_data,
  test_outcome = pagedl_test_example$test_outcome,
  models.indiv = models, ensemble = TRUE, models.ens = "EN"
)
print(test_res[, c("model", "auc", "sp95")], row.names = FALSE)
```

Reference results from PageDL 0.0.5, rounded to three decimals:

| Evaluation | Model | AUC | SP95 |
| --- | --- | ---: | ---: |
| Training CV | `EN.ens` | 0.874 | 0.478 |
| Training CV | `Weighted` | 0.852 | 0.522 |
| Training CV | `Simple` | 0.874 | 0.435 |
| Independent test | `EN.ens` | 0.827 | 0.000 |
| Independent test | `WeightedAvg` | 0.792 | 0.000 |
| Independent test | `SimpleAvg` | 0.822 | 0.143 |

SP95 is sensitivity at 95% specificity. Results can vary with R and model
backend versions. Run `pagedl_model_info()` to record your backend versions.

## Main Functions

- `pathway_select()`: select predictive pathways or pathway-celltypes.
- `gene_select()`: select genes within selected pathways.
- `Train_perform_CV()`: estimate training performance by cross-validation.
- `Test_perform()`: evaluate independent test-set performance.
- `Gene_Train_perform_CV()`: estimate gene-level training performance without
  pathway aggregation.
- `Gene_Test_perform()`: evaluate gene-level independent test-set performance.
- `llm_literature_signatures()`: curate/score literature priors using PubMed,
  PubTator3, OpenAI, or a custom local LLM such as Ollama.
- `plot_pathway_selection()`: plot AUC/C-index by SP95.
- `plot_gene_selection()`: plot gene-selection ranking/stability.
- `plot_roc_curve()`: plot ROC curves.
- `launch_pagedl_demo()`: open the bundled Shiny demo.

## Supported Model Abbreviations

PageDL can use these base learners, depending on the outcome type:

- `XG`: XGBoost
- `RF`: random forest
- `EN`: elastic net
- `GB`: gradient boosting
- `KNN`: k-nearest neighbors
- `SVM`: support vector machine
- `NB`: naive Bayes
- `DCT`: decision tree
- `NN`: neural network
- `ADB`: AdaBoost
- `MB`: model-based boosting

Ensemble outputs use names such as `RF.ens`, `SVM.ens`, `XG.ens`,
`SimpleAvg`, and `WeightedAvg`, depending on the models requested.

## Example Data

PageDL includes small example datasets for package demos:

```r
data(pagedl_example)
data(pagedl_test_example)

x <- pagedl_example$data_to_pass
y <- pagedl_example$outcome
pathways <- pagedl_example$pathways

test_x <- pagedl_test_example$test_data
test_y <- pagedl_test_example$test_outcome
```

Expected input format:

- `data`: samples as rows and features/genes as columns.
- `outcome`: vector, factor, or survival outcome object/data frame expected by
  the chosen function.
- `features`: named list where each element is a character vector of genes.

Example:

```r
pathways <- list(
  AKT = c("AKT1", "PIK3CA", "PTEN", "MTOR"),
  DNA_repair = c("BRCA1", "BRCA2", "RAD51", "ERCC1", "XRCC3")
)
```

## 1. Pathway Selection For Binary Outcomes

```r
set.seed(1)

path_res <- pathway_select(
  outcome.type = "binary",
  outcome = y,
  data = x,
  features = pathways[1:5],
  models.indiv = c("RF", "EN", "DCT"),
  iter = 5,
  num.folds = 3,
  ensemble = TRUE,
  models.ens = c("RF", "EN"),
  num.sel.path = 3,
  fs.AUC.cut = 0.60,
  fs.sp.cut = 0.05
)

path_res$auc
path_res$SP.95
path_res$selection.table
```

Plot pathway selection:

```r
plot_pathway_selection(path_res)
```

For celltype-aware runs, PageDL also reports an entropy-based celltype
specificity index for each parent pathway. Values closer to 1 mean the
predictive signal is concentrated in one celltype; values closer to 0 mean the
signal is spread across celltypes.

```r
ct_res$celltype.map
ct_res$celltype.specificity
ct_res$celltype.specificity.by.model
```

### Optional Fast Hyperparameter Tuning

For a more data-adaptive run, set `auto.tune = TRUE`. PageDL samples
`tune.n` candidate parameter settings for each selected model, scores them by
quick internal CV on the pathway data, then runs the main repeated CV with the
best setting for that pathway.

```r
tuned_path_res <- pathway_select(
  outcome.type = "binary",
  outcome = y,
  data = x,
  features = pathways[1:5],
  models.indiv = c("RF", "EN", "GB"),
  iter = 5,
  num.folds = 3,
  auto.tune = TRUE,
  tune.method = "random",
  tune.n = 5,
  tune.folds = 2,
  tune.iter = 1
)

tuned_path_res$auc
tuned_path_res$SP.95
tuned_path_res$tuning.table
```

`tune.method = "random"` is the recommended fast option. `"grid"` is available
for small searches. `"successive_halving"`, `"hyperband"`, and `"bayes"` are
accepted as API values and currently use the same fast random-search backend.
The same `auto.tune`, `tune.method`, `tune.n`, `tune.folds`, `tune.iter`, and
`tune.models` arguments are available in `Train_perform_CV()`, `Test_perform()`,
and `gene_select()`.

## 2. Survival Outcomes

For survival outcomes, PageDL uses C-index as the primary metric when
available, while also supporting time-dependent AUC/SP95 where implemented.

```r
surv_res <- pathway_select(
  outcome.type = "survival",
  outcome = survival_outcome,
  survdays = "time",
  data = x,
  features = pathways[1:5],
  models.indiv = c("RF", "EN", "GB"),
  iter = 5,
  num.folds = 3,
  ensemble = TRUE,
  models.ens = c("RF", "EN")
)

surv_res$C.index
surv_res$SP.95
```

## 3. Categorical Outcomes

```r
cat_res <- pathway_select(
  outcome.type = "categorical",
  outcome = subtype,
  data = x,
  features = pathways[1:5],
  models.indiv = c("RF", "EN", "DCT"),
  iter = 5,
  num.folds = 3
)

cat_res$auc
cat_res$SP.95
```

## 4. Continuous Outcomes

For continuous outcomes, PageDL fits regression models and returns all four
metrics: `C.index`, `R2`, `MAE`, and `RMSE`. The user can decide which metric to
use for selection and reporting. Here C-index is a rank-concordance metric: it
measures how often the predicted values correctly rank pairs of samples by the
observed continuous outcome.

```r
continuous_y <- as.numeric(scale(rowMeans(x[, 1:5, drop = FALSE])))

cont_res <- pathway_select(
  outcome.type = "continuous",
  outcome = continuous_y,
  data = x,
  features = pathways[1:5],
  models.indiv = c("XG", "RF", "EN", "GB", "KNN", "SVM", "DCT", "NN", "MB"),
  iter = 5,
  num.folds = 3,
  continuous.metric = "cindex",
  ensemble = TRUE,
  models.ens = c("RF", "EN", "GB")
)

cont_res$R2
cont_res$RMSE
cont_res$MAE
cont_res$C.index
```

Use `continuous.metric = "r2"`, `"cindex"`, `"mae"`, or `"rmse"` to choose the
pathway-selection criterion. For `MAE` and `RMSE`, PageDL ranks pathways by
lower error internally, while still returning the original error values.

`NB` is classification-only and is skipped for continuous outcomes. `ADB` is
implemented as a squared-error gradient boosting fallback for regression.

## 5. Celltype-Aware Pathway Mapping

If the data columns encode gene and celltype-specific expression, PageDL can
evaluate pathway-celltype tasks. Provide the celltypes and optional aliases.

```r
celltypes <- c("CAF", "CD4_Tcells", "CD8_Tcells", "Macrophages")

celltype_aliases <- list(
  CAF = c("caf", "fibroblast", "stromal"),
  CD4_Tcells = c("cd4", "tcell", "t cells", "immune"),
  CD8_Tcells = c("cd8", "tcell", "t cells", "immune"),
  Macrophages = c("macrophage", "myeloid", "immune")
)

ct_res <- pathway_select(
  outcome.type = "binary",
  outcome = y,
  data = celltype_specific_x,
  features = pathways,
  celltypes = celltypes,
  celltype.aliases = celltype_aliases,
  models.indiv = c("RF", "EN"),
  iter = 5,
  num.folds = 3
)
```

Rules:

- If a pathway name does not contain a celltype/alias, PageDL can map it across
  the supplied celltypes.
- If a pathway name contains a celltype/alias, PageDL restricts that pathway to
  matching celltypes.
- Users control mapping through `celltype.aliases`.

## 6. Literature Priors With Existing MSigDB/User Pathways

If your pathway list already contains MSigDB signatures, use LLM/literature
support mainly for **prior weights** and **concept matching**, not for final
gene membership.

### PubMed count prior, no LLM

```r
pubmed_res <- llm_literature_signatures(
  disease = "high-grade serous ovarian cancer",
  outcome.context = "platinum resistance",
  features = pathways,
  mode = "prior",
  prior.method = "pubmed_count",
  email = "your.email@example.com"
)

pubmed_res$evidence[, c("pathway", "pubmed.count", "pubmed.score", "prior")]
```

### PubTator3 prior, no LLM

PubTator3 is an online NCBI service; no local PubTator installation is needed.

```r
pubtator_res <- llm_literature_signatures(
  disease = "high-grade serous ovarian cancer",
  outcome.context = "platinum resistance",
  features = pathways,
  mode = "prior",
  prior.method = "pubtator",
  pubmed.max = 20,
  email = "your.email@example.com"
)

pubtator_res$evidence[, c("pathway", "pubtator.count",
                          "pubtator.score", "prior")]
```

### Hybrid PubMed + PubTator + LLM prior

```r
hybrid_res <- llm_literature_signatures(
  disease = "high-grade serous ovarian cancer",
  outcome.context = "platinum resistance",
  features = pathways,
  mode = "prior",
  prior.method = "hybrid",
  hybrid.weights = c(pubmed_count = 0.25, pubtator = 0.25, llm = 0.50),
  model = "gpt-4o-mini",
  pubmed = FALSE,
  temperature = NULL
)

hybrid_res$evidence
hybrid_res$pathway.prior
```

### OpenAI setup

Create an API key from the OpenAI dashboard, then set it in R:

```r
Sys.setenv(OPENAI_API_KEY = "sk-proj-your_real_key_here")
```

Then call:

```r
llm_res <- llm_literature_signatures(
  disease = "high-grade serous ovarian cancer",
  outcome.context = "platinum resistance",
  features = pathways,
  mode = "prior",
  model = "gpt-4o-mini",
  pubmed = FALSE,
  temperature = NULL
)
```

### Ollama/local LLM setup

Install Ollama from <https://ollama.com/download>, then in Terminal:

```bash
ollama pull qwen2.5:7b
ollama serve
```

In R:

```r
ollama_llm <- function(prompt) {
  req <- httr2::request("http://localhost:11434/api/generate") |>
    httr2::req_body_json(list(
      model = "qwen2.5:7b",
      prompt = prompt,
      stream = FALSE
    ))
  res <- httr2::req_perform(req)
  out <- jsonlite::fromJSON(httr2::resp_body_string(res))
  out$response
}

ollama_res <- llm_literature_signatures(
  disease = "high-grade serous ovarian cancer",
  outcome.context = "platinum resistance",
  features = pathways,
  mode = "prior",
  provider = "custom",
  llm.fn = ollama_llm,
  pubmed = FALSE
)
```

## LLM Modes

- `llm.mode = "none"`: no LLM/literature curation.
- `llm.mode = "prior"`: score user-provided pathways only.
- `llm.mode = "curate"`: curate disease/outcome-relevant concepts, score their
  literature priors, map those concepts to user-provided pathways/MSigDB lists,
  and run only the matched pathways using the user-provided genes.

PageDL reports literature support separately from data performance:

```r
path_res$data.metric    # AUC or C-index matrix
path_res$SP.95          # SP95 matrix
path_res$Prior.weight   # literature prior matrix/vector
path_res$llm$evidence   # evidence table
path_res$llm.concept.map # concept-to-user-pathway mapping for curate mode
```

The user can then apply study-specific cutoffs for data metric, SP95, and prior
weight.

## 7. Gene Selection Within Pathways

`gene_select()` ranks genes within selected pathways using native model
importance where available. For `NN`, PageDL uses permutation importance because
neural networks do not expose a simple native coefficient/variable-importance
table. Importance scores from different models are converted to within-run
percentiles, then summarized with stability.

```r
gene_res <- gene_select(
  outcome.type = "binary",
  outcome = y,
  data = x,
  features = path_res$features,
  models = c("RF", "EN", "DCT", "GB"),
  iter = 10,
  num.folds = 3,
  min.pathway.size = 30,
  gene.stability.quantile = 0.75,
  gene.min.stability = 0.25,
  max.genes = 30
)

head(gene_res$ranking)
gene_res$selected.features
plot_gene_selection(gene_res)
```

Gene-level literature priors can also be requested:

```r
gene_res <- gene_select(
  outcome.type = "binary",
  outcome = y,
  data = x,
  features = path_res$features,
  models = c("RF", "EN"),
  iter = 10,
  num.folds = 3,
  gene.prior.method = "hybrid",
  disease = "high-grade serous ovarian cancer",
  outcome.context = "platinum resistance"
)
```

Continuous outcomes are also supported in `gene_select()`:

```r
gene_cont <- gene_select(
  outcome.type = "continuous",
  outcome = continuous_y,
  data = x,
  features = cont_res$features,
  models = c("XG", "RF", "GB", "EN", "MB", "DCT", "NN"),
  iter = 5,
  num.folds = 3,
  min.pathway.size = 30,
  max.genes = 30
)

gene_cont$selected.features
head(gene_cont$ranking)
```

## 8. Training CV And Independent Test Performance

Pass the selected pathway list in a single call to combine the pathway
predictions. These examples report one row per ensemble model.

```r
train_res <- Train_perform_CV(
  outcome.type = "binary",
  outcome = y,
  train_data = x,
  features = path_res$features,
  models.indiv = c("RF", "EN", "DCT"),
  iter = 10,
  num.folds = 3,
  ensemble = TRUE,
  models.ens = c("RF", "EN")
)

train_res[, c("model", "auc", "sp95")]
```

Independent test set:

```r
test_res <- Test_perform(
  outcome.type = "binary",
  outcome = y,
  train_data = x,
  test_data = test_x,
  test_outcome = test_y,
  features = path_res$features,
  models.indiv = c("RF", "EN", "DCT"),
  ensemble = TRUE,
  models.ens = c("RF", "EN")
)

test_res[, c("model", "auc", "sp95")]
```

Gene-level training/test performance:

Use these functions when the model should be fit directly on selected genes or
features instead of pathway-level blocks. Base learners are fit on the gene
matrix; ensemble models are then fit on the base-learner prediction columns.
If `models.indiv = NULL`, PageDL uses all models supported by the selected
outcome type.

```r
selected_genes <- unique(unlist(path_res$features))

gene_train_res <- Gene_Train_perform_CV(
  outcome.type = "binary",
  outcome = y,
  train_data = x,
  genes = selected_genes,
  iter = 10,
  num.folds = 3
)

gene_train_res[, c("model", "auc", "sp95")]

gene_test_res <- Gene_Test_perform(
  outcome.type = "binary",
  outcome = y,
  train_data = x,
  test_data = test_x,
  test_outcome = test_y,
  genes = selected_genes
)

gene_test_res[, c("model", "auc", "sp95")]
```

Continuous training/test examples:

```r
train_cont <- Train_perform_CV(
  outcome.type = "continuous",
  outcome = continuous_y,
  train_data = x,
  features = cont_res$features,
  models.indiv = c("RF", "EN", "GB"),
  iter = 10,
  num.folds = 3,
  ensemble = TRUE,
  models.ens = c("RF", "EN")
)

train_cont$R2
train_cont$RMSE
train_cont$C.index

test_cont <- Test_perform(
  outcome.type = "continuous",
  outcome = continuous_y,
  train_data = x,
  test_data = test_x,
  test_outcome = continuous_test_y,
  features = cont_res$features,
  models.indiv = c("RF", "EN", "GB"),
  ensemble = TRUE,
  models.ens = c("RF", "EN")
)

test_cont$R2
test_cont$RMSE
test_cont$C.index
```

## 9. Parallel Computing

PageDL uses the `future` backend.

Pathway-level parallelism:

```r
path_res <- pathway_select(
  outcome.type = "binary",
  outcome = y,
  data = x,
  features = pathways,
  models.indiv = c("RF", "EN"),
  iter = 100,
  num.folds = 3,
  parallel.pathways = TRUE,
  workers = future::availableCores()
)
```

Iteration-level parallelism:

```r
train_res <- Train_perform_CV(
  outcome.type = "binary",
  outcome = y,
  train_data = x,
  features = path_res$features,
  models.indiv = c("RF", "EN"),
  iter = 100,
  num.folds = 3,
  parallel.iter = TRUE,
  workers = future::availableCores()
)
```

## 10. Shiny Demo

PageDL includes a lightweight Shiny app for demos and collaborator
walkthroughs:

```r
library(PageDL)
launch_pagedl_demo()
```

**Curate signatures for a new disease.** In **Standalone Literature Demo**,
leave **Literature Demo Mode** set to **Curate signatures** and enter a
**Disease** and **Outcome Context**. For example, enter `atopic dermatitis or
food allergy` and `first diagnosis in the first year of life`. Choose a
configured LLM provider (Ollama or OpenAI) and check **Use PubMed Abstract
Context** to retrieve abstracts online. Then click **Run LLM Signature
Demo**. The app shows the proposed signatures, gene lists, prior scores and
reported PMIDs. Verify the proposed gene lists and citations against the
papers before modeling.

Standalone curation does not use the ovarian dataset, selected pathways,
or any assay-specific gene filter. **Min Curated Genes** still applies to the
unique gene symbols in each signature. **Score selected pathways** is a
separate literature mode that uses the pathways selected in the ovarian
example. Both literature modes run without training a prediction model.

The **Ovarian Prediction Example** separately demonstrates pathway and
gene selection, training and independent test performance, and plots.
Use R scripts or HPC/server jobs for large analyses.
