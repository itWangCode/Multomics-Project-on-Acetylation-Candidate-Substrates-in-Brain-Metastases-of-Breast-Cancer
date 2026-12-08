# =============================================================================
# cellchat_fast_prob.R —— CellChat::computeCommunProb() 的等价快速实现
#
# 来源：知识库 009 项目 D:/AAA生信课程/论文复现/009/scripts/06_cellchat.R（第 151–300 行）
#       该实现在知识库已通过「与 R aggregate() 抽样对拍（最大差 4.4e-16）」验收
#
# 唯一改动：单次 aggregate 的分组截尾均值改由 C++ 函数 group_trimmed_means 计算
#           （需先 Rcpp::sourceCpp("06_cellchat_trimmean.cpp")）。
#           除该步之外，置换矩阵、P1–P4 组合、p 值定义均与 CellChat 原实现逐行对应。
#
# 调用前提：cc 已完成 subsetData() 与 identifyOverExpressedGenes/Interactions()
# 返回：填好 @net$prob / @net$pval / @options$parameter 的 CellChat 对象
# 边界：只支持 datatype = "RNA"、type = "truncatedMean"、0 <= trim < 0.5
# =============================================================================

computeCommunProb_fast <- function(object, type = "truncatedMean", trim = 0.1,
                                   nboot = 100, seed.use = 1L, Kh = 0.5, n = 1,
                                   nthreads = 8) {
  stopifnot(type == "truncatedMean", nboot >= 100, nthreads >= 1,
            is.finite(trim), trim >= 0, trim < 0.5)
  warning("Custom accelerator has not been version-matched against the current official CellChat; use official engine for primary analyses")
  if (object@options$datatype != "RNA")
    stop("本实现只处理 sc/snRNA-seq 数据（datatype = 'RNA'）")
  FunMean <- function(x) mean(x, trim = trim, na.rm = TRUE)

  pairLRsig      <- object@LR$LRsig
  complex_input  <- object@DB$complex
  cofactor_input <- object@DB$cofactor
  group          <- object@idents
  geneL <- as.character(pairLRsig$ligand)
  geneR <- as.character(pairLRsig$receptor)
  nLR   <- nrow(pairLRsig)
  numCluster <- nlevels(group)
  if (numCluster != length(unique(group)))
    stop("请先用 droplevels() 去掉 idents 中未出现的水平")

  data <- as.matrix(object@data.signaling)
  if (any(!is.finite(data)) || any(data < 0) || max(data) <= 0)
    stop("CellChat expression matrix must be finite, nonnegative and nonzero")
  data.use <- data / max(data)
  rm(data); invisible(gc(verbose = FALSE))
  nC <- ncol(data.use)
  G  <- as.integer(group) - 1L

  ptm <- Sys.time()

  # ---- 非置换的分组均值 ----
  data.use.avg <- group_trimmed_means(data.use, G, numCluster, trim, nthreads)
  rownames(data.use.avg) <- rownames(data.use)
  colnames(data.use.avg) <- levels(group)

  # 与 R 的 aggregate 写法抽样对拍（只取前 20 个基因，控制开销）
  chk <- seq_len(min(20, nrow(data.use.avg)))
  ref <- t(aggregate(t(data.use[chk, , drop = FALSE]), list(group), FUN = FunMean)[, -1])
  dif <- max(abs(ref - data.use.avg[chk, , drop = FALSE]), na.rm = TRUE)
  message("  分组截尾均值与 aggregate() 的最大差：", signif(dif, 3))
  if (!isTRUE(dif < 1e-10)) stop("分组截尾均值与 R 写法不一致，停止")

  dataLavg <- computeExpr_LR(geneL, data.use.avg, complex_input)
  dataRavg <- computeExpr_LR(geneR, data.use.avg, complex_input)
  dataRavg.co.A.receptor <- computeExpr_coreceptor(cofactor_input, data.use.avg,
                                                   pairLRsig, type = "A")
  dataRavg.co.I.receptor <- computeExpr_coreceptor(cofactor_input, data.use.avg,
                                                   pairLRsig, type = "I")
  dataRavg <- dataRavg * dataRavg.co.A.receptor / dataRavg.co.I.receptor

  index.agonist   <- which(!is.na(pairLRsig$agonist) & pairLRsig$agonist != "")
  index.antagonist <- which(!is.na(pairLRsig$antagonist) & pairLRsig$antagonist != "")
  P.spatial <- matrix(1, nrow = numCluster, ncol = numCluster)

  # ---- 置换生成的分组均值（置换矩阵的生成方式与 CellChat 一致）----
  set.seed(seed.use)
  permutation <- replicate(nboot, sample.int(nC, size = nC))
  data.use.avg.boot <- vector("list", nboot)
  t_boot <- Sys.time()
  for (nE in seq_len(nboot)) {
    m <- group_trimmed_means(data.use, as.integer(group[permutation[, nE]]) - 1L,
                             numCluster, trim, nthreads)
    rownames(m) <- rownames(data.use)
    data.use.avg.boot[[nE]] <- m
    if (nE %% 20 == 0)
      message("  置换分组均值 ", nE, "/", nboot, "（已用 ",
              round(as.numeric(difftime(Sys.time(), t_boot, units = "min")), 1), " 分钟）")
  }
  message("  置换分组均值完成，用时 ",
          round(as.numeric(difftime(Sys.time(), t_boot, units = "min")), 1), " 分钟")
  rm(permutation); invisible(gc(verbose = FALSE))

  # ---- 逐 L-R 对计算概率与置换 p 值 ----
  Prob <- array(0, dim = c(numCluster, numCluster, nLR))
  Pval <- array(0, dim = c(numCluster, numCluster, nLR))
  t_lr <- Sys.time()
  for (i in seq_len(nLR)) {
    dataLR <- Matrix::crossprod(matrix(dataLavg[i, ], nrow = 1),
                                matrix(dataRavg[i, ], nrow = 1))
    P1 <- dataLR^n / (Kh^n + dataLR^n)
    P1_Pspatial <- P1 * P.spatial
    if (sum(P1_Pspatial) == 0) {
      Prob[, , i] <- P1_Pspatial
      Pval[, , i] <- matrix(1, nrow = numCluster, ncol = numCluster)
    } else {
      if (i %in% index.agonist) {
        data.agonist <- computeExpr_agonist(data.use = data.use.avg, pairLRsig,
                                            cofactor_input, index.agonist = i,
                                            Kh = Kh, n = n)
        P2 <- Matrix::crossprod(matrix(data.agonist, nrow = 1))
      } else P2 <- matrix(1, nrow = numCluster, ncol = numCluster)

      if (i %in% index.antagonist) {
        data.antagonist <- computeExpr_antagonist(data.use = data.use.avg, pairLRsig,
                                                  cofactor_input, index.antagonist = i,
                                                  Kh = Kh, n = n)
        P3 <- Matrix::crossprod(matrix(data.antagonist, nrow = 1))
      } else P3 <- matrix(1, nrow = numCluster, ncol = numCluster)

      P4 <- matrix(1, nrow = numCluster, ncol = numCluster)   # population.size = FALSE
      Pnull <- P1 * P2 * P3 * P4 * P.spatial
      Prob[, , i] <- Pnull
      Pnull <- as.vector(Pnull)

      Pboot <- vapply(seq_len(nboot), function(nE) {
        data.use.avgB <- data.use.avg.boot[[nE]]
        dataLavgB <- computeExpr_LR(geneL[i], data.use.avgB, complex_input)
        dataRavgB <- computeExpr_LR(geneR[i], data.use.avgB, complex_input)
        coA <- computeExpr_coreceptor(cofactor_input, data.use.avgB,
                                      pairLRsig[i, , drop = FALSE], type = "A")
        coI <- computeExpr_coreceptor(cofactor_input, data.use.avgB,
                                      pairLRsig[i, , drop = FALSE], type = "I")
        dataRavgB <- dataRavgB * coA / coI
        dataLRB <- Matrix::crossprod(dataLavgB, dataRavgB)
        P1.boot <- dataLRB^n / (Kh^n + dataLRB^n)
        P2.boot <- matrix(1, nrow = numCluster, ncol = numCluster)
        P3.boot <- matrix(1, nrow = numCluster, ncol = numCluster)
        if (i %in% index.agonist) {
          ago <- computeExpr_agonist(data.use = data.use.avgB, pairLRsig,
                                     cofactor_input, index.agonist = i, Kh = Kh, n = n)
          P2.boot <- Matrix::crossprod(matrix(ago, nrow = 1))
        }
        if (i %in% index.antagonist) {
          ant <- computeExpr_antagonist(data.use = data.use.avgB, pairLRsig,
                                        cofactor_input, index.antagonist = i, Kh = Kh, n = n)
          P3.boot <- Matrix::crossprod(matrix(ant, nrow = 1))
        }
        as.vector(P1.boot * P2.boot * P3.boot * P.spatial)
      }, numeric(length(Pnull)))

      nReject <- rowSums(Pboot - Pnull > 0)
      Pval[, , i] <- matrix(nReject / nboot, nrow = numCluster, ncol = numCluster)
    }
    if (i %% 500 == 0)
      message("  L-R 对 ", i, "/", nLR, "（已用 ",
              round(as.numeric(difftime(Sys.time(), t_lr, units = "min")), 1), " 分钟）")
  }
  message("  L-R 对循环完成，用时 ",
          round(as.numeric(difftime(Sys.time(), t_lr, units = "min")), 1), " 分钟")

  Pval[Prob == 0] <- 1
  dimnames(Prob) <- list(levels(group), levels(group), rownames(pairLRsig))
  dimnames(Pval) <- dimnames(Prob)
  object@net <- list(prob = Prob, pval = Pval)
  object@options$run.time <- as.numeric(difftime(Sys.time(), ptm, units = "secs"))
  object@options$parameter <- list(
    type.mean = type, trim = trim, raw.use = TRUE, population.size = FALSE,
    nboot = nboot, seed.use = seed.use, Kh = Kh, n = n,
    distance.use = NULL, interaction.range = NULL, scale.distance = NULL,
    contact.dependent = FALSE, contact.range = NULL, contact.knn.k = NULL,
    contact.dependent.forced = FALSE)
  object
}
