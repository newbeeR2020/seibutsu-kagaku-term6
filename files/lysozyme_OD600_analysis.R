###############################################################################
# リゾチーム濁度アッセイ：長時間 OD600 減衰の解析
#  - 単一指数 / 二相指数 / 伸長指数(KWW) の非線形回帰と AIC 比較
#  - 実効速度定数 k_eff(t) の算出
#  - 初速度から単一細胞溶菌時間の上限を推定
#  - 診断用プロット(線形・対数時間・片対数・k_eff)の出力
#
# 必要パッケージ: readxl, minpack.lm
#   install.packages(c("readxl", "minpack.lm"))
###############################################################################

library(readxl)
library(minpack.lm)   # nlsLM: Levenberg-Marquardt（nls より頑健）

## ---- 1. データ読み込み ----------------------------------------------------
# xlsx は 1 行目がヘッダ、列が [秒, 0.4mg/mL, 空, 秒, 0.8mg/mL]。
# 列名が重複するので位置で読む。
path <- "標準試料_長時間.xlsx"          # 必要に応じてパスを変更
raw  <- read_excel(path, col_names = FALSE, skip = 1)

d2 <- data.frame(t = as.numeric(raw[[1]]), od = as.numeric(raw[[2]]),
                 conc = "0.4 mg/mL (Day2)")
d4 <- data.frame(t = as.numeric(raw[[4]]), od = as.numeric(raw[[5]]),
                 conc = "0.8 mg/mL (Day4)")
d2 <- d2[complete.cases(d2), ]
d4 <- d4[complete.cases(d4), ]

## ---- 2. モデル定義と回帰 --------------------------------------------------
fit_models <- function(t, od) {
  A0 <- od[1]; Cmin <- min(od)
  ctrl <- nls.lm.control(maxiter = 1000)

  # 単一指数 + offset
  m1 <- nlsLM(od ~ A * exp(-k * t) + C,
              start  = list(A = A0, k = 0.01, C = Cmin),
              lower  = c(0, 0, 0), control = ctrl)

  # 二相指数 + offset
  m2 <- nlsLM(od ~ A * exp(-k1 * t) + B * exp(-k2 * t) + C,
              start  = list(A = 0.6 * A0, k1 = 0.05,
                            B = 0.4 * A0, k2 = 0.003, C = Cmin),
              lower  = c(0, 0, 0, 0, 0), control = ctrl)

  # 伸長指数 KWW + offset
  m3 <- nlsLM(od ~ A * exp(-(t / tau)^beta) + C,
              start  = list(A = A0, tau = 50, beta = 0.5, C = Cmin),
              lower  = c(0, 1, 0.1, 0), upper = c(5, 5000, 1, 0.5),
              control = ctrl)

  list(single = m1, double = m2, kww = m3)
}

summarize_fit <- function(fits, label) {
  cat("====", label, "====\n")
  for (nm in names(fits)) {
    m   <- fits[[nm]]
    rss <- sum(residuals(m)^2)
    cat(sprintf("  %-7s  AIC=%8.1f  RSS=%.3e\n", nm, AIC(m), rss))
  }
  cat("  -- 二相指数の時定数 --\n")
  p <- coef(fits$double)
  cat(sprintf("     1/k1 = %.1f s,  1/k2 = %.0f s,  C = %.4f\n",
              1 / p["k1"], 1 / p["k2"], p["C"]))
  cat("  -- KWW --\n")
  q <- coef(fits$kww)
  cat(sprintf("     tau = %.1f s,  beta = %.3f,  C = %.4f\n",
              q["tau"], q["beta"], q["C"]))
  invisible(NULL)
}

f2 <- fit_models(d2$t, d2$od)
f4 <- fit_models(d4$t, d4$od)
summarize_fit(f2, "0.4 mg/mL (Day2)")
summarize_fit(f4, "0.8 mg/mL (Day4)")

## ---- 3. 実効速度定数 k_eff(t) ---------------------------------------------
keff <- function(d) {
  data.frame(tmid = (head(d$t, -1) + tail(d$t, -1)) / 2,
             k    = -diff(log(d$od)) / diff(d$t))
}
k2 <- keff(d2); k4 <- keff(d4)

## ---- 4. 単一細胞溶菌時間の上限(同期一様仮定) ------------------------------
single_cell_bound <- function(d, label) {
  slope0 <- (d$od[1] - d$od[2]) / (d$t[2] - d$t[1])   # 初期傾き [1/s]
  cat(sprintf("%s: 初期傾き = %.4f /s,  OD0/傾き(上限) = %.1f s\n",
              label, slope0, d$od[1] / slope0))
}
single_cell_bound(d2, "0.4 mg/mL")
single_cell_bound(d4, "0.8 mg/mL")

## ---- 5. プロット ----------------------------------------------------------
pred <- function(m, tt) predict(m, newdata = data.frame(t = tt))

png("lysozyme_longtime_analysis_R.png", width = 1200, height = 900, res = 130)
op <- par(mfrow = c(2, 2), mar = c(4.2, 4.5, 2.5, 1))
tt <- seq(0, max(d2$t, d4$t), length.out = 2000)

# (a) 線形：点 + 二相指数フィット
plot(d2$t, d2$od, pch = 16, col = "blue", xlab = "time (s)", ylab = "OD600",
     main = "(a) OD vs time + biexp fit")
points(d4$t, d4$od, pch = 16, col = "red")
lines(tt, pred(f2$double, tt), col = "blue", lwd = 2)
lines(tt, pred(f4$double, tt), col = "red",  lwd = 2)
legend("topright", c("0.4 mg/mL", "0.8 mg/mL"),
       col = c("blue", "red"), pch = 16, bty = "n")

# (b) 対数時間：単一指数(破線, 不適合) vs 二相指数(実線)
plot(d2$t, d2$od, pch = 16, col = "blue", log = "x",
     xlab = "time (s, log)", ylab = "OD600",
     main = "(b) -- single (poor)  - biexp")
points(d4$t, d4$od, pch = 16, col = "red")
lines(tt, pred(f2$single, tt), col = "blue", lty = 2)
lines(tt, pred(f4$single, tt), col = "red",  lty = 2)
lines(tt, pred(f2$double, tt), col = "blue", lwd = 2)
lines(tt, pred(f4$double, tt), col = "red",  lwd = 2)

# (c) 片対数：(OD-C)/OD0。直線なら単一指数、上に凸なら多時定数
C2 <- coef(f2$double)["C"]; C4 <- coef(f4$double)["C"]
y2 <- (d2$od - C2) / d2$od[1]; y4 <- (d4$od - C4) / d4$od[1]
plot(d2$t[y2 > 0], y2[y2 > 0], type = "b", pch = 16, col = "blue", log = "y",
     xlab = "time (s)", ylab = "(OD - floor)/OD0  (log)",
     main = "(c) straight=single exp / concave=multi")
lines(d4$t[y4 > 0], y4[y4 > 0], type = "b", pch = 16, col = "red")

# (d) 実効速度定数：単一指数なら水平
plot(k2$tmid, k2$k, type = "b", pch = 16, col = "blue", log = "xy",
     xlab = "time (s, log)", ylab = "k_eff = -dln(OD)/dt (1/s, log)",
     main = "(d) k_eff falls 1-2 orders")
lines(k4$tmid, k4$k, type = "b", pch = 16, col = "red")

par(op); dev.off()
cat("\n図を lysozyme_longtime_analysis_R.png に出力しました。\n")
