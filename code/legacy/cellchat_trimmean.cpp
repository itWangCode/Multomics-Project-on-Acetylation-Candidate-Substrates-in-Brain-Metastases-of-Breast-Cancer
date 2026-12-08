// =============================================================================
// 06_cellchat_trimmean.cpp —— CellChat 分组截尾均值的等价快速实现
//
// 用途：CellChat::computeCommunProb() 内部用
//         aggregate(t(data.use), list(group), FUN = function(x) mean(x, trim, na.rm = TRUE))
//       计算每个基因在每个细胞组内的截尾均值。该写法在 44.7 万细胞上会先
//       as.data.frame() 生成 1229 列的 data.frame（约 4 GB 拷贝），再逐列 split，
//       单次调用即需数十秒；nboot = 100 次置换要重复 100 遍，耗时以小时计。
//       本函数用 C++ 单遍实现同一算法，结果与 R 写法逐位一致，并可按基因分块
//       多线程并行。
//
//       等价性依据：R 的 mean(x, trim) 实现为
//         lo <- floor(n * trim) + 1; hi <- n + 1 - floor(n * trim)
//         x <- sort.int(x, partial = c(lo, hi))[lo:hi]; mean(x)
//       即按**秩**截去两端各 floor(n*trim) 个值后求均值。std::nth_element 两次
//       可保证区间 [lo, hi) 内正好是第 lo..hi-1 号次序统计量的多重集合，
//       故求和结果与 R 完全相同（并列值的先后顺序不影响求和）。
//
// 输入：X        —— 数值矩阵，行 = 基因、列 = 细胞（即 CellChat 的 data.use）
//       group    —— 整数向量，长度 = ncol(X)，取值 0..K-1，为组编号
//       K        —— 组数
//       trim     —— 截尾比例，CellChat 用 0.1
//       nthreads —— OpenMP 线程数（1 表示串行；无 OpenMP 支持时自动退化为串行）
//       blk      —— 每次并行处理的基因数，控制单线程工作缓冲的大小
// 输出：数值矩阵，行 = 基因、列 = 组（列序对应组编号 0..K-1）
// 依赖：Rcpp；并行需 Rtools 的 OpenMP 支持
// 关键参数：blk 取 64 时单线程缓冲约 0.2 GB，8 线程合计约 1.8 GB
// 已知坑：
//   - 只支持 0 <= trim < 0.5；trim >= 0.5 时 R 会改取中位数，语义不同，直接报错
//   - 返回矩阵没有 dimnames，调用方需自行设置行名（基因名）与列名（组水平）
//   - R 矩阵是列主序，按细胞（列）遍历、块内沿基因方向读取才连续，不要按行遍历
// =============================================================================
// [[Rcpp::plugins(openmp)]]
#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace {

// 作用：对一条数值向量求 R 语义的截尾均值（na.rm = TRUE）
// 参数：v    —— 待计算向量，会被就地重排（调用方随后应 clear 后复用）
//       trim —— 截尾比例，取值 [0, 0.5)
// 返回：截尾均值；向量为空或全为 NA 时返回 NA
double trimmed_mean_inplace(std::vector<double>& v, double trim) {
  const bool has_na = std::any_of(v.begin(), v.end(),
                                  [](double z) { return ISNAN(z); });
  if (has_na) {
    v.erase(std::remove_if(v.begin(), v.end(),
                           [](double z) { return ISNAN(z); }),
            v.end());
  }
  const int n = static_cast<int>(v.size());
  if (n == 0) return NA_REAL;

  const int k  = static_cast<int>(std::floor(static_cast<double>(n) * trim));
  const int lo = k;          // 0 基起点（含）
  const int hi = n - k;      // 0 基终点（不含）
  if (hi <= lo) {            // 极端情况：截尾后无剩余元素，退化为全体均值
    double s = 0.0;
    for (int i = 0; i < n; ++i) s += v[i];
    return s / static_cast<double>(n);
  }

  std::nth_element(v.begin(), v.begin() + lo, v.end());
  std::nth_element(v.begin() + lo, v.begin() + hi - 1, v.end());

  double s = 0.0;
  for (int i = lo; i < hi; ++i) s += v[i];
  return s / static_cast<double>(hi - lo);
}

// 作用：处理一个基因块，把块内每个基因在各组内的截尾均值写入 out
// 参数：xp     —— 矩阵首元素指针（列主序，行数 = nG）
//       nG/nC  —— 矩阵行列数
//       group  —— 组编号向量（长度 nC）
//       K      —— 组数
//       trim   —— 截尾比例
//       j0/j1  —— 本块覆盖的基因下标区间 [j0, j1)
//       out    —— 输出矩阵（行 = 基因、列 = 组）
// 返回：无返回值，直接写入 out
void process_block(const double* xp, int nG, int nC, const int* group,
                   int K, double trim, int j0, int j1,
                   Rcpp::NumericMatrix& out) {
  const int ng = j1 - j0;

  // 每组包含的细胞列号：标签置换不改变组大小，故容量可跨多次调用复用
  std::vector<std::vector<int> > cells(K);
  for (int c = 0; c < nC; ++c) cells[group[c]].push_back(c);

  // 每个 (组, 基因) 一条工作向量
  std::vector<std::vector<double> > buf(static_cast<size_t>(K) * ng);
  for (int kk = 0; kk < K; ++kk) {
    if (cells[kk].empty()) continue;
    for (int t = 0; t < ng; ++t)
      buf[static_cast<size_t>(kk) * ng + t].reserve(cells[kk].size());
  }

  // 按细胞（列）遍历：块内沿基因方向连续，缓存友好
  for (int c = 0; c < nC; ++c) {
    const int kk = group[c];
    const double* col = xp + static_cast<size_t>(c) * nG + j0;
    std::vector<double>* base = &buf[static_cast<size_t>(kk) * ng];
    for (int t = 0; t < ng; ++t) base[t].push_back(col[t]);
  }

  for (int kk = 0; kk < K; ++kk) {
    if (cells[kk].empty()) {          // 空组：R 的 aggregate 也不会给出该行，这里填 NA
      for (int t = 0; t < ng; ++t) out(j0 + t, kk) = NA_REAL;
      continue;
    }
    for (int t = 0; t < ng; ++t) {
      std::vector<double>& v = buf[static_cast<size_t>(kk) * ng + t];
      out(j0 + t, kk) = trimmed_mean_inplace(v, trim);
      v.clear();                      // 保留容量，供下一次置换复用
    }
  }
}

}  // namespace

// [[Rcpp::export]]
Rcpp::NumericMatrix group_trimmed_means(Rcpp::NumericMatrix X,
                                        Rcpp::IntegerVector group,
                                        int K, double trim,
                                        int nthreads = 1, int blk = 64) {
  const int nG = X.nrow();
  const int nC = X.ncol();
  if (K < 1) Rcpp::stop("K must be positive");
  if (nthreads < 1) Rcpp::stop("nthreads must be positive");
  for (int c = 0; c < group.size(); ++c)
    if (group[c] == NA_INTEGER || group[c] < 0 || group[c] >= K)
      Rcpp::stop("group values must be integers in 0..K-1 without NA");
  if (group.size() != nC) Rcpp::stop("group 长度与矩阵列数不一致");
  if (trim < 0.0 || trim >= 0.5)
    Rcpp::stop("仅支持 0 <= trim < 0.5（trim >= 0.5 时 R 改取中位数）");
  if (blk < 1) blk = 1;

  Rcpp::NumericMatrix out(nG, K);
  double* xp = REAL(X);
  const int* gp = INTEGER(group);
  const int nblk = (nG + blk - 1) / blk;

  // 按基因分块并行：每块工作量与细胞数成正比，块间天然均衡
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nthreads)
#endif
  for (int b = 0; b < nblk; ++b) {
    const int j0 = b * blk;
    const int j1 = std::min(j0 + blk, nG);
    process_block(xp, nG, nC, gp, K, trim, j0, j1, out);
  }
  return out;
}

// [[Rcpp::export]]
bool cellchat_trimmean_has_openmp() {
#ifdef _OPENMP
  return true;
#else
  return false;
#endif
}
