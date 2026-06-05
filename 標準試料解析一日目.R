rm(list = ls())

library(readxl)
library(tidyverse)
d0 <- read_excel("/Users/rickabiko/授業/生物化学基礎実験/ターム6/標準リゾチーム活性.xlsx"
)
library(broom)

# 1列目を time にリネーム → long形式に
d <- d0 %>% rename(time = 1)

d_long <- d %>%
  pivot_longer(-time, names_to = "conc", values_to = "A") %>%
  mutate(conc = factor(conc, levels = unique(conc)))

# 指数減衰モデル: A(t) = (A0 - Ainf) * exp(-k*t) + Ainf
# 濃度ごとに nls フィット
# SSasymp: A(t) = Asym + (R0 - Asym) * exp(-exp(lrc) * t)
#   → 速度定数 k = exp(lrc)
safe_nls <- safely(nls)

fits <- d_long %>%
  group_by(conc) %>%
  nest() %>%
  mutate(
    res = map(data, ~ safe_nls(
      A ~ SSasymp(time, Asym, R0, lrc),
      data    = .x,
      control = nls.control(maxiter = 10, warnOnly = TRUE)
    )),
    fit = map(res, "result"),
    err = map(res, "error")
  )

# 収束したかチェック
fits %>% mutate(ok = !map_lgl(fit, is.null)) %>% select(conc, ok, err)

# パラメータ取り出し(k = exp(lrc))
params <- fits %>%
  filter(!map_lgl(fit, is.null)) %>%
  mutate(tidied = map(fit, broom::tidy)) %>%
  select(conc, tidied) %>% unnest(tidied)

#表2
k_tbl <- params %>%
  filter(term == "lrc") %>%
  mutate(k = exp(estimate),
         se_k = k * std.error) %>%   # デルタ法
  select(conc, k, se_k)
print(k_tbl)

# フィット曲線
pred_smooth <- fits %>%
  filter(!map_lgl(fit, is.null)) %>%
  mutate(newd = map(fit, ~ {
    t_seq <- seq(0, 120, length.out = 200)
    data.frame(time = t_seq,
               pred = predict(.x, newdata = data.frame(time = t_seq)))
  })) %>%
  select(conc, newd) %>% unnest(newd)

#図1
ggplot() +
  geom_point(data = d_long, aes(time, A, color = conc)) +
  geom_line(data = pred_smooth, aes(time, pred, color = conc)) +
  labs(x = "Time (s)", y = "Absorbance (OD)",
       color = "Lysozyme conc.",
       title = "標準リゾチーム活性 — 指数減衰フィット") +
  theme_bw()

# k と初速度 v0 を計算
# k と初速度 v0 を計算
# 横並びにして v0 を計算
par_wide <- params %>%
    select(conc, term, estimate) %>%
    pivot_wider(names_from = term, values_from = estimate)
  
  v0_tbl <- par_wide %>%
    mutate(
      k          = exp(lrc),                # 1/s
      v0         = k * (R0 - Asym),         # OD/s   ← 初速度
      v0_per_min = v0 * 60                  # OD/min(慣習的な単位)
    ) %>%
    select(conc, R0, Asym, k, v0, v0_per_min)
  
  print(v0_tbl)

fits %>%
  filter(!map_lgl(fit, is.null)) %>%
  mutate(aug = map2(fit, data, ~ broom::augment(.x, newdata = .y))) %>%
  select(conc, aug) %>% unnest(aug) %>%
  ggplot(aes(time, A - .fitted, color = conc)) +
  geom_point() + geom_hline(yintercept = 0, linetype = 2) +
  labs(y = "Residual (A − fit)") + theme_bw()

install.packages("officer")
install.packages("flextable")

library(officer)
library(flextable)
ft <- flextable(v0_tbl) %>% autofit()
doc <- read_docx("/Users/rickabiko/授業/生物化学基礎実験/ターム6/生物化学実験六週目レポート11班安孫子リク2026年5月.docx") %>%
  body_add_flextable(ft)
print(doc, target = "/Users/rickabiko/授業/生物化学基礎実験/ターム6/生物化学実験六週目レポート11班安孫子リク2026年5月.docx")



