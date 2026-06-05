rm(list = ls())
library(readxl)
library(tidyverse)
library(broom)

d0 <- read_excel("/Users/rickabiko/授業/生物化学基礎実験/ターム6/試料リゾチーム活性2.xlsx")

# ============================================================
# ★ カットオフ自動決定の設定(全濃度に同一ルールを適用)★
#   高濃度帯では全範囲フィットすると t が大きい領域で
#   「実測値 < 予測値(curve の下)」になる傾向を利用する。
#
#   棄却ルール:窓の末尾2点 t1(後ろから2番目) < t2(最後)について
#     (1) t1 で 予測 > 実測   … 残差 r1 = (実測 − 予測) < 0
#     (2) t2 で 予測 > 実測   … 残差 r2 < 0
#     (3) |r2| > |r1|         … アンダーシュートが悪化している
#   この3条件が全て成り立つ窓を「棄却」し、棄却が初めて出る
#   一つ手前の窓を t_max_fit として採用する。
# ============================================================
MIN_PTS <- 5      # フィット最小点数(SSasymp は 3 パラメータ。安定性のため >=5)

safe_nls    <- safely(nls)
fit_ssasymp <- function(df) {
  safe_nls(A ~ SSasymp(time, Asym, R0, lrc), data = df,
           control = nls.control(maxiter = 100, warnOnly = TRUE))$result
}

# 窓を広げ、末尾2点アンダーシュート悪化が初めて出る「一つ手前」を採用
choose_cutoff <- function(df) {
  cand <- df %>% distinct(time) %>% arrange(time) %>% pull(time)
  if (length(cand) < MIN_PTS)
    return(tibble(t_max_fit = max(cand), rule = "too-few-points",
                  r1 = NA_real_, r2 = NA_real_))
  cand    <- cand[cand >= cand[MIN_PTS]]      # 最低 MIN_PTS 点を確保
  prev_ok <- NA_real_
  for (tm in cand) {
    sub <- df %>% filter(time <= tm) %>% arrange(time)
    fit <- fit_ssasymp(sub)
    if (is.null(fit)) next                    # フィット失敗の窓は飛ばす
    res <- sub$A - predict(fit)               # 残差 = 実測 − 予測
    n   <- nrow(sub)
    r1  <- res[n - 1]                         # t1(後ろから2番目)の残差
    r2  <- res[n]                             # t2(最後)の残差
    reject <- (r1 < 0) && (r2 < 0) && (abs(r2) > abs(r1))
    if (reject) {
      if (is.na(prev_ok))                     # 最初の窓でいきなり棄却 → 下限を採用
        return(tibble(t_max_fit = tm, rule = "rejected-at-first:fallback-min",
                      r1 = r1, r2 = r2))
      return(tibble(t_max_fit = prev_ok, rule = "tail-undershoot onset",
                    r1 = r1, r2 = r2))        # r1,r2 は棄却を起こした窓での値
    }
    prev_ok <- tm
  }
  tibble(t_max_fit = max(cand), rule = "all-pass:full-range",
         r1 = NA_real_, r2 = NA_real_)
}

# ---- 全濃度に同一ルールを適用して cutoff_tbl を自動生成 ----
d_det <- d0 %>% rename(time = 1) %>%
  pivot_longer(-time, names_to = "conc", values_to = "A") %>% filter(!is.na(A))

cutoff_log <- d_det %>% group_by(conc) %>%
  group_modify(~ choose_cutoff(.x)) %>% ungroup() %>%
  mutate(num = parse_number(conc)) %>% arrange(num)

# ---- ★ カットオフをログ出力 ★ ----
cat("\n========== 自動決定カットオフ (tail-undershoot rule) ==========\n")
cat(sprintf("  MIN_PTS = %d\n", MIN_PTS))
cat("  rule: 'tail-undershoot onset'=末尾2点が崩れ始める直前 / 'all-pass:full-range'=最後まで崩れず\n")
cat("  r1,r2: 棄却を起こした窓での末尾2点の残差(実測−予測)。両負かつ|r2|>|r1|で棄却\n\n")
cutoff_log %>%
  transmute(conc, t_max_fit, rule,
            r1 = round(r1, 4), r2 = round(r2, 4)) %>%
  as.data.frame() %>% print()
cat("===============================================================\n\n")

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

#
ggplot() +
  geom_point(data = d_long, aes(time, A, color = conc)) +
  geom_line(data = pred_smooth, aes(time, pred, color = conc)) +
  labs(x = "Time (s)", y = "Absorbance (OD)",
       color = "Lysozyme conc.",
       title = "標準リゾチーム活性 — 指数減衰フィット(末尾アンダーシュート規準でカットオフ自動決定)") +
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

