rm(list = ls())

library(readxl)
library(tidyverse)
d0 <- read_excel("/Users/rickabiko/授業/生物化学基礎実験/ターム5/標準リゾチーム活性.xlsx"
)
library(broom)

# 1列目を time にリネーム → long形式に
d <- d0 %>% rename(time = 1)

d_long <- d %>%
  pivot_longer(-time, names_to = "conc", values_to = "A") %>%
  mutate(conc = factor(conc, levels = unique(conc)))

# 指数減衰モデル(Asym 固定): A(t) = Asym_fix + (R0 - Asym_fix) * exp(-k*t)
# 濃度ごとに nls フィット
# SSasymp: A(t) = Asym + (R0 - Asym) * exp(-exp(lrc) * t)
#   → 速度定数 k = exp(lrc)
safe_nls <- safely(nls)
Asym_fix <- 0.019
fits <- d_long %>%
  group_by(conc) %>%
  nest() %>%
  mutate(
    res = map(data, ~ safe_nls(
      A ~ Asym_fix + (R0 - Asym_fix) * exp(-k * time),   # Asym は変数として渡さない
      data    = .x,
      start   = list(R0 = max(.x$A), k = 0.01),          # 動かすのは R0 と k だけ
      control = nls.control(maxiter = 200, warnOnly = TRUE)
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

# k だけ抜き出す
k_tbl <- params %>%
  filter(term == "k") %>%
  select(conc, k = estimate, se_k = std.error)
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

ggplot() +
  geom_point(data = d_long, aes(time, A, color = conc)) +
  geom_line(data = pred_smooth, aes(time, pred, color = conc)) +
  labs(x = "Time (s)", y = "Absorbance (OD)",
       color = "Lysozyme conc.",
       title = "標準リゾチーム活性 — 指数減衰フィット") +
  theme_bw()

# k と初速度 v0 を計算
# 横並びにして v0 を計算
par_wide <- params %>%
  select(conc, term, estimate) %>%
  pivot_wider(names_from = term, values_from = estimate)

v0_tbl <- par_wide %>%
  mutate(
    Asym       = Asym_fix,
    v0         = k * (R0 - Asym_fix),   # OD/s
    v0_per_min = v0 * 60                # OD/min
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