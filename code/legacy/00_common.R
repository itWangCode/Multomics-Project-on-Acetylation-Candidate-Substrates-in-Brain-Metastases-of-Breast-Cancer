# =============================================================================
# 00_common.R —— 全局路径、常量与通用函数
# 用途：所有分析脚本共用的路径定义、酶清单、绘图主题与出图函数。
# 输入：无（仅定义常量；路径不存在时自动创建输出目录）。
# 输出：无（source 后提供变量与函数）。
# 依赖包：data.table、ggplot2、qs2（按需）。
# 约定：脚本内不写死绝对路径，一律用下方 PROJ/DATA/INPUT/RES 变量。
# =============================================================================

# ---- 一、路径 ----
.find_project_root <- function() {
  supplied <- Sys.getenv("BCMC_PROJECT_ROOT", unset = "")
  if (nzchar(supplied)) return(normalizePath(supplied, winslash = "/", mustWork = TRUE))
  src <- unlist(lapply(sys.frames(), function(f) if (!is.null(f$ofile)) f$ofile else NULL))
  candidates <- c(if (length(src)) dirname(normalizePath(tail(src, 1), winslash = "/", mustWork = FALSE)), getwd())
  candidates <- unique(unlist(lapply(candidates, function(x) c(x, dirname(x), dirname(dirname(x)), dirname(dirname(dirname(x)))))))
  for (candidate in unique(candidates)) {
    if (dir.exists(file.path(candidate, "data", "references", "derived"))) return(candidate)
    if (dir.exists(file.path(candidate, "BCMC", "data", "references", "derived"))) return(file.path(candidate, "BCMC"))
    if (dir.exists(file.path(candidate, "inputs"))) return(candidate)
    if (dir.exists(file.path(candidate, "data", "legacy", "inputs"))) return(candidate)
    if (dir.exists(file.path(candidate, "BCMC", "data", "legacy", "inputs"))) return(file.path(candidate, "BCMC"))
  }
  stop("Cannot locate project; set BCMC_PROJECT_ROOT to the project root.")
}
PROJ <- .find_project_root()
.sources <- unlist(lapply(sys.frames(), function(f) if (!is.null(f$ofile)) f$ofile else NULL))
.callers <- basename(.sources[basename(.sources) != "00_common.R"])
.caller <- if(length(.callers)) tail(.callers,1) else ""
.kind <- if (grepl("^(10_scRNA|11_scRNA)", .caller)) "single_cell" else if (grepl("^(2[0-6]_ST)", .caller)) "spatial" else "bulk"
DATA <- file.path(PROJ, "data", .kind, "coad")
INPUT <- file.path(PROJ, "data", "references")
RES <- Sys.getenv("BCMC_RESULTS_DIR", unset = file.path(PROJ, "results", "legacy"))
LOGS <- file.path(PROJ, "logs")
TEMP <- file.path(PROJ, "results", "legacy", "_cache")
for (lib in c(file.path(PROJ, "environment", "R-library"))) {
  if (dir.exists(lib)) .libPaths(c(lib, .libPaths()))
}

# 本地 TCGA 泛癌配套数据（用户提供，见 plan/analysis_plan.md §2）
PANCAN <- Sys.getenv("BCMC_PANCAN_DIR", unset = file.path(PROJ, "data", "bulk", "pancancer"))

for (d in c(DATA, INPUT, RES, LOGS, TEMP)) dir.create(d, showWarnings = FALSE, recursive = TRUE)

# ---- 二、酶清单（正文 Fig 1A：15 乙酰转移酶 + 18 去乙酰化酶）----
# 注：Fig 1A 用 KAT 旧编号标注（KAT3A/KAT3B），表达矩阵用 HGNC 现行符号
#     （CREBBP/EP300），因此分析用符号、图内标签用旧编号，二者一一对应。
KAT <- c("KAT2A","KAT2B","CREBBP","EP300","KAT5","KAT6A","KAT6B","KAT7","KAT8",
         "CLOCK","KAT14","ESCO1","ESCO2","HAT1","ATAT1")
KDAC <- c("HDAC1","HDAC2","HDAC3","HDAC4","HDAC5","HDAC6","HDAC7","HDAC8","HDAC9",
          "HDAC10","HDAC11","SIRT1","SIRT2","SIRT3","SIRT4","SIRT5","SIRT6","SIRT7")
ENZYMES <- c(KAT, KDAC)
ENZYME_LABEL <- c(KAT2A="KAT2A", KAT2B="KAT2B", CREBBP="KAT3A", EP300="KAT3B",
                  KAT5="KAT5", KAT6A="KAT6A", KAT6B="KAT6B", KAT7="KAT7", KAT8="KAT8",
                  CLOCK="CLOCK", KAT14="KAT14", ESCO1="ESCO1", ESCO2="ESCO2",
                  HAT1="HAT1", ATAT1="ATAT1",
                  HDAC1="HDAC1", HDAC2="HDAC2", HDAC3="HDAC3", HDAC4="HDAC4",
                  HDAC5="HDAC5", HDAC6="HDAC6", HDAC7="HDAC7", HDAC8="HDAC8",
                  HDAC9="HDAC9", HDAC10="HDAC10", HDAC11="HDAC11",
                  SIRT1="SIRT1", SIRT2="SIRT2", SIRT3="SIRT3", SIRT4="SIRT4",
                  SIRT5="SIRT5", SIRT6="SIRT6", SIRT7="SIRT7")

# TCGA 癌种缩写（33 个，与 PANCAN/TCGAdata_TPM 文件名一致）
CANCERS33 <- c("ACC","BLCA","BRCA","CESC","CHOL","COAD","DLBC","ESCA","GBM","HNSC",
               "KICH","KIRC","KIRP","LAML","LGG","LIHC","LUAD","LUSC","MESO","OV",
               "PAAD","PCPG","PRAD","READ","SARC","SKCM","STAD","TGCT","THCA","THYM",
               "UCEC","UCS","UVM")

# ---- 三、绘图主题（图内文字全英文）----
suppressPackageStartupMessages({
  if (requireNamespace("ggplot2", quietly = TRUE)) library(ggplot2)
})

# Do not load data.table while sourcing shared paths/constants. The bundled
# Windows data.table 1.18.6.1 (built for R 4.5.3) stalls in dyn.load on this host's
# R 4.6.1. qs2/glmnet were independently run successfully; this is not a blanket
# claim that all packages built for an older R release fail.
legacy_require <- function(package, attach = TRUE) {
  location <- find.package(package, quiet = TRUE)
  if (!length(location)) stop("Missing legacy dependency '", package,
    "'. Install it into ", file.path(PROJ, "environment", "R-library"),
    " using a version built for R ", getRversion(), ".", call. = FALSE)
  if (package == "data.table" && !isNamespaceLoaded(package)) {
    metadata <- readRDS(file.path(location, "Meta", "package.rds"))
    built_r <- as.character(metadata$Built$R)
    minor <- function(v) paste(strsplit(as.character(v), ".", fixed = TRUE)[[1]][1:2], collapse = ".")
    if (package_version(metadata$DESCRIPTION[["Version"]]) == "1.18.6.1" &&
        minor(built_r) == "4.5" && minor(getRversion()) == "4.6") {
      stop("Known native-load incompatibility: bundled data.table 1.18.6.1 was built for R ",
        built_r, " but this session uses R ", getRversion(),
        ". Loading its DLL hangs on this host. Reinstall data.table built for this R release, ",
        "or use a matching R 4.5 runtime. The audited COAD runner uses qs2/glmnet and does not require data.table.",
        call. = FALSE)
    }
  }
  if (!requireNamespace(package, quietly = TRUE)) stop("Cannot load legacy dependency '", package,
    "'; reinstall a build matching this R runtime.", call. = FALSE)
  if (attach && !paste0("package:", package) %in% search())
    suppressPackageStartupMessages(library(package, character.only = TRUE))
  invisible(TRUE)
}

# Active bindings return the real exported function on first use, preserving
# data.table's non-standard evaluation. Merely sourcing this file loads no DLL.
.legacy_lazy_export <- function(symbol, package, target) {
  if (exists(symbol, envir = target, inherits = FALSE)) return(invisible(NULL))
  binding <- local({
    pkg <- package; name <- symbol
    function(value) {
      if (!missing(value)) stop("Cannot replace lazy legacy dependency binding: ", name)
      legacy_require(pkg)
      getExportedValue(pkg, name)
    }
  })
  makeActiveBinding(symbol, binding, target)
  invisible(NULL)
}
for (.symbol in c("fread", "fwrite", "data.table", "as.data.table", "rbindlist", "setnames",
                  "setorder", "setcolorder", "setDF", "copy", "melt", "dcast", "CJ", "uniqueN")) {
  .legacy_lazy_export(.symbol, "data.table", environment())
}

BCMC_SOFT_PALETTE <- c("#6F93AA", "#C58D88", "#87A58D", "#A391B3", "#BEA16F", "#77A39E", "#99A9BC", "#C1A893")
theme_pub <- function(base_size = 10) {
  theme_classic(base_size = base_size, base_family = "Times New Roman") +
    theme(
      axis.text   = element_text(colour = "black"),
      axis.title  = element_text(colour = "black"),
      strip.background = element_rect(fill = "grey95", colour = NA),
      strip.text  = element_text(face = "bold", colour = "black"),
      plot.title  = element_text(face = "bold", hjust = 0),
      legend.key.size = unit(0.9, "lines")
    )
}

# 出图：PDF嵌入字体、SVG保留文字、PNG预览；需要svglite支持可编辑SVG。
# 作用：统一保存图形，保证同一张图两种格式内容一致。
# 参数：p 图对象；name 文件名主干（不含扩展名）；w/h 英寸；dir 输出目录（默认 RES 下按图分目录）。
# 返回：无返回值，直接写文件。
save_fig <- function(p, name, w = 7, h = 5, dir = RES) {
  if (!requireNamespace("svglite", quietly=TRUE)) stop("Editable SVG export requires svglite; install it in the project R library.")
  p <- p + theme(text=element_text(family="Times New Roman"))
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  pdf_path <- file.path(dir, paste0(name, ".pdf"))
  png_path <- file.path(dir, paste0(name, ".png"))
  svg_path <- file.path(dir, paste0(name, ".svg"))
  ggsave(pdf_path, p, width = w, height = h, device = cairo_pdf)
  ggsave(svg_path, p, width = w, height = h, device = svglite::svglite)
  ggsave(png_path, p, width = w, height = h, dpi = 300)
  invisible(c(pdf_path, svg_path, png_path))
}

# 读取一个癌种的 TCGA TPM 矩阵（行 = 基因，列 = 样本；含 TCGA normal）
# 作用：避免每个脚本重复处理 45 MB–700 MB 的文本矩阵。
# 参数：cancer 癌种缩写；genes 需要提取的基因向量（NULL 表示全部，慎用）；path 数据目录。
# 返回：data.table，列 = gene + 样本列；附带属性 sample_type（Tumor/Normal 向量）。
read_tcga_tpm <- function(cancer, genes = NULL, path = file.path(PANCAN, "TCGAdata_TPM")) {
  f <- file.path(path, paste0("TCGA-", cancer, "_TPM.txt"))
  if (!file.exists(f)) stop("missing file: ", f)
  legacy_require("data.table")
  dt <- data.table::fread(f, header = TRUE, data.table = FALSE)
  # 第一列无表头（fread 读成 V1 或空名），统一命名为 gene
  names(dt)[1] <- "gene"
  if (!is.null(genes)) dt <- dt[dt$gene %in% genes, , drop = FALSE]
  samp <- setdiff(names(dt), "gene")
  # barcode 第 4 段：01–09 = 肿瘤，11–19 = 正常
  code <- substr(samp, 14, 15)
  numeric_code <- suppressWarnings(as.integer(code))
  type <- ifelse(numeric_code %in% 1:9, "Tumor",
                 ifelse(numeric_code %in% 11:19, "Normal", "Unknown"))
  valid <- type != "Unknown"
  if (any(!valid)) warning("Excluding invalid/unsupported TCGA sample-type codes: ", sum(!valid))
  dt <- dt[, c("gene", samp[valid]), drop = FALSE]
  samp <- samp[valid]; type <- type[valid]
  attr(dt, "sample_type") <- setNames(type, samp)
  dt
}

# 读取 TCGA+GTEx 合并矩阵（normal 补充来源）
read_bind_tpm <- function(cancer, genes = NULL, path = file.path(PANCAN, "bind_TPM")) {
  f <- file.path(path, paste0(cancer, "_bind_TPM.txt"))
  if (!file.exists(f)) stop("missing file: ", f)
  legacy_require("data.table")
  dt <- data.table::fread(f, header = TRUE, data.table = FALSE)
  names(dt)[1] <- "gene"
  if (!is.null(genes)) dt <- dt[dt$gene %in% genes, , drop = FALSE]
  samp <- setdiff(names(dt), "gene")
  code <- suppressWarnings(as.integer(substr(samp, 14, 15)))
  type <- ifelse(grepl("^GTEX", samp), "Normal",
                 ifelse(code %in% 1:9, "Tumor", ifelse(code %in% 11:19, "Normal", "Unknown")))
  valid <- type != "Unknown"
  if (any(!valid)) warning("Excluding unsupported sample IDs: ", sum(!valid))
  dt <- dt[, c("gene", samp[valid]), drop = FALSE]
  samp <- samp[valid]; type <- type[valid]
  attr(dt, "sample_type") <- setNames(type, samp)
  dt
}

# 生存表读取（OS/DSS/PFI/DFI），ID 为 12 位患者 barcode
read_surv <- function(kind = c("OS","DSS","PFI","DFI"), path = PANCAN) {
  kind <- match.arg(kind)
  f <- file.path(path, paste0(kind, ".txt"))
  legacy_require("data.table")
  dt <- data.table::fread(f, data.table = FALSE)
  names(dt) <- c("ID", "status", "time")
  # Xena 的 OS.time 单位为「天」，统一换算为「月」（30.4375 天/月），
  # 与原文 KM 横轴（Time in months）一致；Cox/C-index 不受线性缩放影响。
  dt$time <- dt$time / 30.4375
  dt
}

cat("[00_common] project:", PROJ, "\n")
