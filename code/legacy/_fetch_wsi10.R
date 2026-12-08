# 下载 10 例 TCGA-COAD 诊断切片（Fig 7 流程验证用）
source("scripts/00_common.R")
suppressPackageStartupMessages(library(TCGAbiolinks))
q <- GDCquery(project = "TCGA-COAD", data.category = "Biospecimen",
              data.type = "Slide Image", experimental.strategy = "Diagnostic Slide")
res <- getResults(q)
res <- res[!duplicated(substr(res$cases, 1, 12)), ]
res <- head(res, 10)
if (!nrow(res)) stop("No diagnostic slides found")
q2 <- GDCquery(project = "TCGA-COAD", data.category = "Biospecimen",
               data.type = "Slide Image", experimental.strategy = "Diagnostic Slide",
               barcode = res$cases)
GDCdownload(q2, directory = file.path(DATA, "WSI"), method = "api", files.per.chunk = 2)
cat("downloaded files:\n"); print(list.files(file.path(DATA, "WSI"), recursive = TRUE, full.names = TRUE))
cat("cases:\n"); print(res$cases)
