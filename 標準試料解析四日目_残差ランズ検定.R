rm(list = ls())
library(readxl)
library(tidyverse)
library(broom)
d0 <- read_excel("/Users/rickabiko/授業/生物化学基礎実験/ターム6/標準リゾチーム活性3.xlsx")

# ============================================================
# ★ カットオフ自動決定の設定(全濃度に同一ルールを適用)★
#   残差ランズ検定 (residual runs test; Wald–Wolfowitz) で
#   指数フィットの lack-of-fit 開始点を検出し、その直前を t_max_fit とする
# ============================================================
ALPHA   <- 0.05   # ランズ検定の有意水準(これを割ったら系統的湾曲=lack-of-fit)
MIN_PTS <- 6      # フィット最小点数(SSasymp は 3 パラメータ。安定性のため >=6)

# ---- 残差ランズ検定(正規近似, 片側:run が期待より少なすぎ=系統的)----
runs_p_value <- function(resid, min_n = 6) {
  s <- sign(resid); s <- s[s != 0]; n <- length(s)
  if (n < min_n) return(NA_real_)              # 点数不足で検出力なし
  n1 <- sum(s > 0); n2 <- sum(s < 0)
  if (n1 == 0 || n2 == 0) return(0)            # 全部同符号 = 完全に系統的
  R  <- 1 + sum(s[-1] != s[-n])                # run の個数
  N  <- n1 + n2
  mu <- 2 * n1 * n2 / N + 1
  v  <- 2 * n1 * n2 * (2 * n1 * n2 - N) / (N^2 * (N - 1))
  if (is.na(v) || v <= 0) return(NA_real_)
  pnorm((R - mu) / sqrt(v))                     # 片側下側 p
}

safe_nls    <- safely(nls)
fit_ssasymp <- function(df) {
  safe_nls(A ~ SSasymp(time, Asym, R0, lrc), data = df,
           control = nls.control(maxiter = 100, warnOnly = TRUE))$result
}

# 窓を広げていき、ランズ p が初めて ALPHA を割る「一つ手前」を採用
#  = モデルが壊れる直前まで伸ばす
choose_cutoff <- function(df) {
  cand <- df %>% distinct(time) %>% arrange(time) %>% pull(time)
  if (length(cand) < MIN_PTS)
    return(tibble(t_max_fit = max(cand), runs_p = NA_real_, rule = "too-few-points"))
  cand <- cand[cand >= cand[MIN_PTS]]          # 最低 MIN_PTS 点を確保
  scan <- map_dfr(cand, function(tm) {
    fit <- fit_ssasymp(df %>% filter(time <= tm))
    if (is.null(fit)) return(tibble(t_max = tm, runs_p = NA_real_))
    tibble(t_max = tm, runs_p = runs_p_value(residuals(fit)))
  })
  ok <- scan %>% filter(!is.na(runs_p))
  if (nrow(ok) == 0)
    return(tibble(t_max_fit = max(cand), runs_p = NA_real_, rule = "no-fit:fallback-max"))
  bad <- ok %>% filter(runs_p < ALPHA)
  if (nrow(bad) == 0) {
    chosen <- max(ok$t_max); rule <- "all-pass:full-range"
  } else {
    first_bad <- min(bad$t_max)
    prev <- ok %>% filter(t_max < first_bad)
    chosen <- if (nrow(prev) > 0) max(prev$t_max) else min(ok$t_max)
    rule   <- "runs-test onset"
  }
  tibble(t_max_fit = chosen, runs_p = ok %>% filter(t_max == chosen) %>% pull(runs_p) %>% .[1],
         rule = rule)
}

# ---- 全濃度に同一ルールを適用して cutoff_tbl を自動生成 ----
d_det <- d0 %>% rename(time = 1) %>%
  pivot_longer(-time, names_to = "conc", values_to = "A") %>% filter(!is.na(A))

cutoff_log <- d_det %>% group_by(conc) %>%
  group_modify(~ choose_cutoff(.x)) %>% ungroup() %>%
  mutate(num = parse_number(conc)) %>% arrange(num)

# ---- ★ カットオフをログ出力 ★ ----
cat("\n========== 自動決定カットオフ (residual runs test) ==========\n")
cat(sprintf("  ALPHA = %.3f,  MIN_PTS = %d\n", ALPHA, MIN_PTS))
cat("  rule の意味: 'runs-test onset'=湾曲検出の直前 / 'all-pass:full-range'=最後まで残差ランダム\n\n")
cutoff_log %>%
  transmute(conc, t_max_fit, runs_p = round(runs_p, 4), rule) %>%
  as.data.frame() %>% print()
cat("=============================================================\n\n")

# 下流コードが期待する形(conc, t_max_fit)に整形
cutoff_tbl <- cutoff_log %>% select(conc, t_max_fit)

# ============================================================
# 1列目を time にリネーム → long 形式に
d <- d0 %>% rename(time = 1)
d_long <- d %>%
  pivot_longer(-time, names_to = "conc", values_to = "A") %>%
  left_join(cutoff_tbl, by = "conc") %>%
  mutate(conc = factor(conc, levels = cutoff_tbl$conc))
# cutoff_tbl に書き忘れた濃度がないかチェック
missing_conc <- d_long %>% filter(is.na(t_max_fit)) %>% distinct(conc)
if (nrow(missing_conc) > 0) {
  warning("cutoff_tbl に未指定の濃度があります: ",
          paste(missing_conc$conc, collapse = ", "))
}
# 指数減衰モデル: A(t) = (A0 - Ainf) * exp(-k*t) + Ainf
# SSasymp: A(t) = Asym + (R0 - Asym) * exp(-exp(lrc) * t)
#   → 速度定数 k = exp(lrc)
fits <- d_long %>%
  group_by(conc, t_max_fit) %>%
  nest() %>%
  mutate(
    data_fit = map2(data, t_max_fit, ~ filter(.x, time <= .y)),
    res = map(data_fit, ~ safe_nls(
      A ~ SSasymp(time, Asym, R0, lrc),
      data    = .x,
      control = nls.control(maxiter = 50, warnOnly = TRUE)
    )),
    fit = map(res, "result"),
    err = map(res, "error")
  )
# 収束したかチェック
fits %>% mutate(ok = !map_lgl(fit, is.null)) %>% select(conc, t_max_fit, ok, err)
# パラメータ取り出し(k = exp(lrc))
params <- fits %>%
  filter(!map_lgl(fit, is.null)) %>%
  mutate(tidied = map(fit, broom::tidy)) %>%
  select(conc, tidied) %>% unnest(tidied)
k_tbl <- params %>%
  filter(term == "lrc") %>%
  mutate(k    = exp(estimate),
         se_k = k * std.error) %>%   # デルタ法
  select(conc, k, se_k)
print(k_tbl)
# フィット曲線(描画もフィット範囲に合わせる)
pred_smooth <- fits %>%
  filter(!map_lgl(fit, is.null)) %>%
  mutate(newd = map2(fit, t_max_fit, ~ {
    t_seq <- seq(0, .y, length.out = 200)
    data.frame(time = t_seq,
               pred = predict(.x, newdata = data.frame(time = t_seq)))
  })) %>%
  select(conc, newd) %>% unnest(newd)
ggplot() +
  geom_point(data = d_long, aes(time, A, color = conc)) +
  geom_line(data = pred_smooth, aes(time, pred, color = conc)) +
  labs(x = "Time (s)", y = "Absorbance (OD)",
       color = "Lysozyme conc.",
       title = "標準リゾチーム活性 — 指数減衰フィット(残差ランズ検定でカットオフ自動決定)") +
  theme_bw()
par_wide <- params %>%
  select(conc, term, estimate) %>%
  pivot_wider(names_from = term, values_from = estimate)
# k と初速度 v0
v0_tbl <- par_wide %>%
  mutate(
    k          = exp(lrc),                # 1/s
    v0         = k * (R0 - Asym),         # OD/s   ← 初速度
    v0_per_min = v0 * 60                  # OD/min(慣習的な単位)
  ) %>%
  select(conc, R0, Asym, k, v0, v0_per_min)
print(v0_tbl)
# 残差プロット(フィットに使った範囲のみ)
fits %>%
  filter(!map_lgl(fit, is.null)) %>%
  mutate(aug = map2(fit, data_fit, ~ broom::augment(.x, newdata = .y))) %>%
  select(conc, aug) %>% unnest(aug) %>%
  ggplot(aes(time, A - .fitted, color = conc)) +
  geom_point() + geom_hline(yintercept = 0, linetype = 2) +
  labs(y = "Residual (A − fit)") + theme_bw()

library(officer)
library(flextable)
ft <- flextable(v0_tbl) %>% autofit()
doc <- read_docx("/Users/rickabiko/授業/生物化学基礎実験/ターム6/生物化学実験六週目レポート11班安孫子リク2026年5月.docx") %>%
  body_add_flextable(ft)
print(doc, target = "/Users/rickabiko/授業/生物化学基礎実験/ターム6/生物化学実験六週目レポート11班安孫子リク2026年5月.docx")

