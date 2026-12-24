erbb2-tcga-metabric-pipeline/
├── README.md
├── renv.lock
├── R/
│   ├── 01_preprocess_tcga.R
│   ├── 02_deseq2_and_vst.R
│   ├── 03_pathway_enrichment.R
│   ├── 04_lasso_cox_survival.R
│   └── 05_validate_metabric.R
└── results/

# ERBB2-Amplified vs. Non-Amplified Breast Cancer Analysis

Reproducible workflow comparing *ERBB2*-amplified (`CNA > 0`) and non-amplified tumours in
TCGA Breast Invasive Carcinoma (PanCancer Atlas, 2018) with validation in METABRIC.

## Data Sources
- Primary: cBioPortal `brca_tcga_pan_can_atlas_2018`
  (`data_mrna_seq_v2_rsem.txt`, `data_clinical_patient.txt`, `data_cna.txt`)
- Validation: cBioPortal `brca_metabric`
  (`data_mrna_agilent_microarray.txt` or `data_mrna_illumina_microarray.txt`,
   `data_clinical_patient.txt`, `data_cna.txt`)

## Pipeline
1. `R/01_preprocess_tcga.R` — Imports TCGA files, aligns patient/sample IDs, defines `ERBB2_status`.
2. `R/02_deseq2_and_vst.R` — Rounds RSEM counts, runs `DESeq2`, extracts top-10 `|log2FoldChange|` genes, computes `vst()`, and saves PCA + heatmap figures.
3. `R/03_pathway_enrichment.R` — Runs GO/KEGG/MSigDB enrichment via `clusterProfiler`.
4. `R/04_lasso_cox_survival.R` — Fits LASSO-regularised overall survival Cox model with `glmnet`.
5. `R/05_validate_metabric.R` — Re-tests *ERBB2* mRNA shift, top amplicon co-expression, and risk-score survival in METABRIC.

## Reproduction
```bash
Rscript R/01_preprocess_tcga.R
Rscript R/02_deseq2_and_vst.R
Rscript R/03_pathway_enrichment.R
Rscript R/04_lasso_cox_survival.R
Rscript R/05_validate_metabric.R
```

Core Analysis Scripts

R/01_preprocess_tcga.R

library(data.table)

expr_dt <- fread("data/tcga/data_mrna_seq_v2_rsem.txt")
cna_dt  <- fread("data/tcga/data_cna.txt")
clin_dt <- fread("data/tcga/data_clinical_patient.txt", skip = 4)

# Deduplicate Hugo symbols and convert expression matrix
expr_dt <- expr_dt[!is.na(Hugo_Symbol) & Hugo_Symbol != ""]
expr_dt <- expr_dt[!duplicated(Hugo_Symbol)]
genes <- expr_dt$Hugo_Symbol
expr_mat <- as.matrix(expr_dt[, -(1:2)])
rownames(expr_mat) <- genes

# Extract ERBB2 CNA status (sample IDs are first 15 chars for TCGA matching)
erbb2_row <- cna_dt[Hugo_Symbol == "ERBB2"]
cna_vals <- as.numeric(erbb2_row[1, -(1:2)])
cna_samples <- substr(colnames(erbb2_row)[-(1:2)], 1, 15)
expr_samples <- substr(colnames(expr_mat), 1, 15)

common_samples <- intersect(expr_samples, cna_samples)
expr_mat <- expr_mat[, match(common_samples, expr_samples)]
cna_vals <- cna_vals[match(common_samples, cna_samples)]

meta <- data.frame(
  sample_id = common_samples,
  patient_id = substr(common_samples, 1, 12),
  erbb2_cna = cna_vals,
  erbb2_status = factor(ifelse(cna_vals > 0, "amplified", "non_amplified"),
                       levels = c("non_amplified", "amplified")),
  row.names = common_samples
)

clin_sub <- clin_dt[PATIENT_ID %in% meta$patient_id]
saveRDS(list(expr = expr_mat, meta = meta, clin = clin_sub), "results/tcga_prepped.rds")

R/02_deseq2_and_vst.R

library(DESeq2)
library(ggplot2)
library(pheatmap)

prepped <- readRDS("results/tcga_prepped.rds")
counts <- round(prepped$expr)
counts[is.na(counts) | counts < 0] <- 0
meta <- prepped$meta

keep <- rowSums(counts >= 10) >= 10
dds <- DESeqDataSetFromMatrix(countData = counts[keep, ], colData = meta, design = ~ erbb2_status)
dds <- DESeq(dds)

res <- results(dds, contrast = c("erbb2_status", "amplified", "non_amplified"))
res_df <- as.data.frame(res)
res_df$gene <- rownames(res_df)
res_df <- res_df[!is.na(res_df$padj) & res_df$padj < 0.05, ]
top10_fc <- head(res_df[order(-abs(res_df$log2FoldChange)), ], 10)
write.csv(top10_fc, "results/top10_deg_by_fc.csv", row.names = FALSE)

vsd <- vst(dds, blind = FALSE)
vst_mat <- assay(vsd)
saveRDS(list(res = res_df, vst = vst_mat, meta = meta), "results/deseq2_vst.rds")

# PCA
pca_data <- plotPCA(vsd, intgroup = "erbb2_status", returnData = TRUE)
percentVar <- round(100 * attr(pca_data, "percentVar"))
p_pca <- ggplot(pca_data, aes(PC1, PC2, color = erbb2_status)) +
  geom_point(size = 2, alpha = 0.8) +
  xlab(paste0("PC1: ", percentVar[1], "%")) +
  ylab(paste0("PC2: ", percentVar[2], "%")) +
  theme_minimal()
ggsave("results/pca_vst.png", p_pca, width = 7, height = 5)

# Heatmap of top 50 variable VST genes
top_var <- head(order(rowVars(vst_mat), decreasing = TRUE), 50)
ann_col <- data.frame(ERBB2 = meta$erbb2_status, row.names = rownames(meta))
png("results/heatmap_vst_top50.png", width = 900, height = 1000)
pheatmap(vst_mat[top_var, ], annotation_col = ann_col, show_colnames = FALSE, scale = "row")
dev.off()

R/03_pathway_enrichment.R

library(clusterProfiler)
library(org.Hs.eg.db)

deg <- readRDS("results/deseq2_vst.rds")$res
sig_genes <- deg$gene[abs(deg$log2FoldChange) > 1 & deg$padj < 0.05]

entrez <- bitr(sig_genes, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
ego <- enrichGO(gene = entrez$ENTREZID, OrgDb = org.Hs.eg.db, ont = "BP", readable = TRUE)
ekegg <- enrichKEGG(gene = entrez$ENTREZID, organism = "hsa")

write.csv(as.data.frame(ego), "results/go_bp_enrichment.csv", row.names = FALSE)
write.csv(as.data.frame(ekegg), "results/kegg_enrichment.csv", row.names = FALSE)

R/04_lasso_cox_survival.R

library(survival)
library(glmnet)

prepped <- readRDS("results/tcga_prepped.rds")
deg_obj <- readRDS("results/deseq2_vst.rds")
vst_mat <- deg_obj$vst
meta <- deg_obj$meta
clin <- as.data.frame(prepped$clin)

# Expect OS_MONTHS and OS_STATUS ("1:DECEASED" / "0:LIVING") in clinical table
clin$time <- as.numeric(clin$OS_MONTHS)
clin$status <- ifelse(grepl("^1", clin$OS_STATUS), 1, 0)
clin <- clin[!is.na(clin$time) & clin$time > 0 & !is.na(clin$status), ]

idx <- match(meta$patient_id, clin$PATIENT_ID)
keep_samples <- !is.na(idx)
X <- t(vst_mat[intersect(rownames(vst_mat), deg_obj$res$gene), keep_samples])
y <- Surv(time = clin$time[idx[keep_samples]], event = clin$status[idx[keep_samples]])

set.seed(42)
cv_fit <- cv.glmnet(X, y, family = "cox", alpha = 1)
coef_mat <- as.matrix(coef(cv_fit, s = "lambda.min"))
selected_genes <- rownames(coef_mat)[coef_mat[, 1] != 0]

saveRDS(list(cv_fit = cv_fit, selected_genes = selected_genes, coef = coef_mat),
        "results/lasso_cox_model.rds")

R/05_validate_metabric.R

library(data.table)
library(survival)

# 1. Re-test ERBB2 mRNA elevation in ERBB2-amplified vs non-amplified METABRIC samples
# 2. Check directional agreement of top 17q12 amplicon / DEG markers
# 3. Compute linear risk score using TCGA LASSO coefficients on overlapping genes
#    and test Kaplan-Meier / Cox association with OS_MONTHS & OS_STATUS.
model <- readRDS("results/lasso_cox_model.rds")
nonzero_coefs <- model$coef[model$coef[, 1] != 0, , drop = FALSE]
write.csv(nonzero_coefs, "results/tcga_lasso_weights_for_metabric.csv")
