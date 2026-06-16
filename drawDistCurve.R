# =====================================================================
# Hi-C 距離減衰曲線（distance decay curve, P(s)）の描画
# =====================================================================
# 前提: visualize_hic.R の build_db() で作成した SQLite を利用します。
#   テーブル contacts(bin1, bin2, score)  bin size = 200 bp, 距離 <= 1 Mbp
#
# 定義:
#   各距離 d（bin 数）について、
#     P(s) = (距離 d のスコア合計) / (距離 d で取りうるペア数)
#   取りうるペア数 = N - d   （N = 領域内の bin 数）
#   score = 0 が未記録のため、観測ペア数ではなく「取りうるペア数」で
#   割ることで、距離に依存したバイアスを避けています。
# =====================================================================

# install.packages(c("data.table", "DBI", "RSQLite"))
suppressPackageStartupMessages({
  library(data.table)
  library(DBI)
  library(RSQLite)
})

# ---- パラメータ ----------------------------------------------------
params <- list(
  db_file     = "mix3.sqlite",  # visualize_hic.R で作成した DB
  bin_size    = 200L,                  # bp
  max_dist_bp = 1e6,                   # 距離軸の上限 (bp)
  n_logbins   = 50L                    # log ビンの本数（平滑化用）
)

# ---- 1. 距離ごとに集約して P(s) を計算 ----------------------------
# from_bin / to_bin を省略すると全体を対象にします（bin 番号で指定）。
fetch_distance_curve <- function(p, from_bin = NULL, to_bin = NULL) {
  con <- dbConnect(SQLite(), p$db_file)
  on.exit(dbDisconnect(con))
  
  if (is.null(from_bin) || is.null(to_bin)) {
    rng <- dbGetQuery(con, "SELECT MIN(bin1) lo, MAX(bin2) hi FROM contacts")
    from_bin <- rng$lo
    to_bin   <- rng$hi
  }
  
  sql <- sprintf("
    SELECT (bin2 - bin1) AS dbin,
           SUM(score)    AS s,
           COUNT(*)      AS n_obs
    FROM contacts
    WHERE bin1 >= %d AND bin2 <= %d
    GROUP BY dbin
    ORDER BY dbin",
                 from_bin, to_bin)
  
  cv <- as.data.table(dbGetQuery(con, sql))
  N <- to_bin - from_bin + 1L            # 領域内の bin 数
  cv[, n_possible := N - dbin]           # 距離 dbin で取りうるペア数
  cv[, dist_bp    := dbin * p$bin_size]  # 距離 (bp)
  cv[, Ps         := s / n_possible]     # 1 ペアあたり平均接触数
  cv[n_possible > 0]
}

# ---- 2. log ビン平滑化（任意・既定で使用）-------------------------
logbin_curve <- function(cv, p, n_bins = p$n_logbins) {
  x <- cv[dbin > 0 & s > 0]
  br <- unique(round(exp(seq(log(min(x$dbin)), log(max(x$dbin)),
                             length.out = n_bins + 1L))))
  x[, grp := findInterval(dbin, br, rightmost.closed = TRUE)]
  # 各 log ビンでは合計スコア / 合計ペア数で代表値を求めます
  x[, .(dist_bp = exp(mean(log(dist_bp))),   # 代表距離は幾何平均
        Ps      = sum(s) / sum(n_possible)),
    by = grp][order(dist_bp)]
}

# ---- 3. 描画（log-log）--------------------------------------------
plot_distance_curve <- function(cv, p,
                                title = "Hi-C distance decay  P(s)",
                                log_bin = TRUE,
                                show_slope = FALSE) {
  raw <- cv[dbin > 0 & Ps > 0]
  
  plot(raw$dist_bp, raw$Ps, log = "xy", type = "l",
       col = "grey75", lwd = 1,
       xlab = "Genomic distance (bp)",
       ylab = "Contact probability  P(s)  [contacts / pair]",
       main = title)
  
  if (log_bin) {
    lb <- logbin_curve(cv, p)
    lines(lb$dist_bp, lb$Ps, col = "#DE2D26", lwd = 2.5)
  }
  
  # 参考: べき則 P(s) ~ s^-1 の傾き（曲線の中央付近に合わせて表示）
  if (show_slope) {
    mid <- raw[which.min(abs(log(dist_bp) - mean(log(range(dist_bp)))))]
    x0 <- range(raw$dist_bp)
    y0 <- mid$Ps * (mid$dist_bp / x0)      # 傾き -1 の直線
    lines(x0, y0, lty = 2, col = "grey40")
  }
  
  legend("topright", bty = "n",
         legend = c("raw (per 200 bp)",
                    if (log_bin) "log-binned" else NULL,
                    if (show_slope) "slope = -1" else NULL),
         col = c("grey75",
                 if (log_bin) "#DE2D26" else NULL,
                 if (show_slope) "grey40" else NULL),
         lwd = c(1,
                 if (log_bin) 2.5 else NULL,
                 if (show_slope) 1 else NULL),
         lty = c(1,
                 if (log_bin) 1 else NULL,
                 if (show_slope) 2 else NULL))
}

# ---- 実行 ----------------------------------------------------------
if (!file.exists(params$db_file)) {
  stop("DB が見つかりません。先に visualize_hic.R の build_db() を実行してください。")
}

# 全体の距離減衰曲線
curve <- fetch_distance_curve(params)
plot_distance_curve(curve, params, show_slope = TRUE)

# 特定領域に限定する場合（bin 番号で指定）
# curve2 <- fetch_distance_curve(params, from_bin = 50000L, to_bin = 60000L)
# plot_distance_curve(curve2, params, title = "P(s) (region)")

# 数値を確認・保存したい場合
# print(curve[order(dbin)][seq(1, .N, length.out = 20)])
# fwrite(curve, "distance_curve.tsv", sep = "\t")

# 画像として保存
png("distance_curve.png", width = 1200, height = 1000, res = 200)
plot_distance_curve(curve, params, show_slope = TRUE)
dev.off()