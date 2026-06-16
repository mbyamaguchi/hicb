# =====================================================================
# Hi-C コンタクトマップ可視化（大規模疎行列・2,000 万行以上対応）
# 既定の出力 = 45 度回転（ピラミッド）表示
# =====================================================================
# 入力: タブ区切り .txt（ヘッダーあり）  bin1 <TAB> bin2 <TAB> score
#   - 値は bin 番号（bin size = 200 bp）、距離 <= 1 Mbp、上三角のみ
# 方針:
#   (1) SQLite に一度だけ取り込み、bin1 にインデックスを張る
#   (2) 表示時は SQL 側で「表示解像度ぶんのグリッド」へ集約してから描画
#   回転表示では 横軸 = 2 点の中点（ゲノム位置）, 縦軸 = 2 点間の距離。
# =====================================================================

# install.packages(c("data.table", "DBI", "RSQLite"))
suppressPackageStartupMessages({
  library(data.table)
  library(DBI)
  library(RSQLite)
})

# ---- パラメータ ----------------------------------------------------
params <- list(
  txt_file    = "output_mix3.txt",     # 入力テキスト
  db_file     = "mix3.sqlite",  # 作成する SQLite ファイル
  bin_size    = 200L,                  # bp（軸ラベルの換算に使用）
  max_dist_bp = 1e6,                   # 距離軸の上限 (bp)
  n_pixels    = 1500L,                 # 出力グリッドの解像度（画素数）
  log_scale   = TRUE                   # スコアを log10 変換して表示するか
)

# 共通カラーパレット（白 → 赤）
hic_pal <- colorRampPalette(
  c("#FFFFFF", "#FCAE91", "#FB6A4A", "#DE2D26", "#A50F15"))(64)

# ---- 1. データベース構築（最初に一度だけ実行）---------------------
build_db <- function(p) {
  con <- dbConnect(SQLite(), p$db_file)
  on.exit(dbDisconnect(con))
  # 行数が極端に多くメモリに載らない場合は、sqlite3 コマンドの
  #   .mode tabs / .import contact_map.txt contacts
  # を使うとメモリを使わずに取り込めます。
  dt <- fread(p$txt_file, header = TRUE, sep = "\t",
              col.names = c("bin1", "bin2", "score"))
  dbWriteTable(con, "contacts", dt, overwrite = TRUE)
  dbExecute(con, "CREATE INDEX IF NOT EXISTS idx_bin1 ON contacts(bin1)")
  message(sprintf("取り込み完了: %s 行", format(nrow(dt), big.mark = ",")))
  invisible(NULL)
}

# ---- 2-A. 回転表示用グリッド（既定）-------------------------------
# 横軸 = 中点 (bin1+bin2)/2, 縦軸 = 距離 (bin2-bin1)。
# from_bin / to_bin を省略すると全体を対象にします（bin 番号で指定）。
fetch_rotated <- function(p, from_bin = NULL, to_bin = NULL) {
  con <- dbConnect(SQLite(), p$db_file)
  on.exit(dbDisconnect(con))
  
  if (is.null(from_bin) || is.null(to_bin)) {
    rng <- dbGetQuery(con, "SELECT MIN(bin1) lo, MAX(bin2) hi FROM contacts")
    from_bin <- rng$lo
    to_bin   <- rng$hi
  }
  span  <- to_bin - from_bin + 1L
  res_x <- as.integer(min(p$n_pixels, span))             # 横（ゲノム位置）
  dmax  <- as.integer(p$max_dist_bp / p$bin_size)        # 距離の最大 bin 数
  res_y <- as.integer(min(p$n_pixels, dmax + 1L))        # 縦（距離）
  
  sql <- sprintf("
    SELECT CAST(((bin1 + bin2) - 2*%d) * %d / (2*%d) AS INTEGER) AS i,
           CAST((bin2 - bin1) * %d / %d AS INTEGER) AS j,
           SUM(score) AS v
    FROM contacts
    WHERE bin1 >= %d AND bin2 <= %d AND bin2 - bin1 <= %d
    GROUP BY i, j",
                 from_bin, res_x, span,
                 res_y, dmax + 1L,
                 from_bin, to_bin, dmax)
  
  d <- as.data.table(dbGetQuery(con, sql))
  attr(d, "from_bin") <- from_bin
  attr(d, "to_bin")   <- to_bin
  attr(d, "res_x")    <- res_x
  attr(d, "res_y")    <- res_y
  d
}

plot_rotated <- function(d, p, title = "Hi-C contact map (rotated)") {
  res_x <- attr(d, "res_x")
  res_y <- attr(d, "res_y")
  from  <- attr(d, "from_bin")
  to    <- attr(d, "to_bin")
  
  m <- matrix(0, res_x, res_y)
  m[cbind(d$i + 1L, d$j + 1L)] <- d$v
  if (p$log_scale) m <- log10(m + 1)
  
  x_mb <- seq(from, to, length.out = res_x) * p$bin_size / 1e6  # ゲノム位置
  y_kb <- seq(0, p$max_dist_bp, length.out = res_y) / 1e3       # 距離 (kbp)
  
  image(x = x_mb, y = y_kb, z = m, col = hic_pal, useRaster = TRUE,
        xlab = "Genomic position (Mbp)",
        ylab = "Distance (kbp)",
        main = title)
}

# ---- 2-B. 正方表示用グリッド（任意）-------------------------------
fetch_square <- function(p, from_bin = NULL, to_bin = NULL) {
  con <- dbConnect(SQLite(), p$db_file)
  on.exit(dbDisconnect(con))
  
  if (is.null(from_bin) || is.null(to_bin)) {
    rng <- dbGetQuery(con, "SELECT MIN(bin1) lo, MAX(bin2) hi FROM contacts")
    from_bin <- rng$lo
    to_bin   <- rng$hi
  }
  span <- to_bin - from_bin + 1L
  res  <- as.integer(min(p$n_pixels, span))
  
  sql <- sprintf("
    SELECT CAST((bin1 - %d) * %d / %d AS INTEGER) AS i,
           CAST((bin2 - %d) * %d / %d AS INTEGER) AS j,
           SUM(score) AS v
    FROM contacts
    WHERE bin1 >= %d AND bin2 <= %d
    GROUP BY i, j",
                 from_bin, res, span, from_bin, res, span, from_bin, to_bin)
  
  d <- as.data.table(dbGetQuery(con, sql))
  attr(d, "from_bin") <- from_bin
  attr(d, "to_bin")   <- to_bin
  attr(d, "res")      <- res
  d
}

plot_square <- function(d, p, title = "Hi-C contact map") {
  res  <- attr(d, "res")
  from <- attr(d, "from_bin")
  to   <- attr(d, "to_bin")
  
  m <- matrix(0, res, res)
  m[cbind(d$i + 1L, d$j + 1L)] <- d$v
  m[cbind(d$j + 1L, d$i + 1L)] <- d$v   # 下三角へ複製して対称化
  if (p$log_scale) m <- log10(m + 1)
  
  axis_mb <- seq(from, to, length.out = res) * p$bin_size / 1e6
  image(x = axis_mb, y = axis_mb, z = m, col = hic_pal,
        useRaster = TRUE, asp = 1,
        xlab = "Genomic position (Mbp)",
        ylab = "Genomic position (Mbp)",
        main = title)
}

# ---- 実行 ----------------------------------------------------------
# DB が無ければ初回のみ自動で構築します
if (!file.exists(params$db_file)) build_db(params)

# 既定: 45 度回転（ピラミッド）表示
g <- fetch_rotated(params)
plot_rotated(g, params)

# 特定領域へズーム（bin 番号で範囲指定。例: 50,000 〜 60,000 番）
# g2 <- fetch_rotated(params, from_bin = 50000L, to_bin = 60000L)
# plot_rotated(g2, params, title = "Hi-C (rotated, zoom)")

# 正方表示が必要な場合
# sq <- fetch_square(params, from_bin = 50000L, to_bin = 60000L)
# plot_square(sq, params)

# 画像として保存（回転表示は横長の比率が見やすいです）
out_png <- sub("\\.sqlite$", "_hic_rotated.png", params$db_file)
png(out_png, width = 2000, height = 700, res = 200)
plot_rotated(g, params)
dev.off()