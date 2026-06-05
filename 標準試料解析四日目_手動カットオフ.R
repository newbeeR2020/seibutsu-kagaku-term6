rm(list = ls())
library(readxl)
library(tidyverse)
library(broom)

d0 <- read_excel("/Users/rickabiko/授業/生物化学基礎実験/ターム6/標準リゾチーム活性3.xlsx")

# ============================================================
# ★ ここを手で編集してフィット範囲(秒)を濃度ごとに指定 ★
#   左:列名(Excel の見出しと完全一致させる)
#   右:フィットの t_max(秒)
# ============================================================
cutoff_tbl <- tribble(
  ~conc,           ~t_max_fit,
  "0.025 mg/mL",   120,
  "0.05 mg/mL",    120,
  "0.1 mg/mL",     120,
  "0.2 mg/mL",      80,
  "0.4 mg/mL",      60,
  "0.6 mg/mL",      40,
  "0.8 mg/mL",      40
)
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
safe_nls <- safely(nls)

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
       title = "標準リゾチーム活性 — 指数減衰フィット(濃度ごとにカットオフ可変)") +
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

