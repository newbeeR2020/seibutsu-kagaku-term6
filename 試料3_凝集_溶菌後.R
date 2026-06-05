# ============================================================
# 試料3 の非単調 OD 曲線と「溶菌後」確認実験の作図(考察4用)
#   入力: 試料3.xlsx   出力: PNG 2枚(レポートには docx を一切書き込まない)
# ============================================================
library(readxl)
library(tidyverse)

path <- "/Users/rickabiko/授業/生物化学基礎実験/ターム6/試料3.xlsx"
raw  <- read_excel(path)
names(raw)[1] <- "time"

# ---- 図A:試料3の非単調OD曲線(三反復)と希釈・塩酸対照 ----
dA <- raw %>%
  select(time,
         `Sample3 #1`, `Sample3 #2`, `Sample3 #3`,
         `Sample3+HCl`, `Sample3 1/2`) %>%
  pivot_longer(-time, names_to = "series", values_to = "OD") %>%
  filter(!is.na(OD)) %>%
  mutate(series = factor(series,
           levels = c("Sample3 #1","Sample3 #2","Sample3 #3",
                      "Sample3+HCl","Sample3 1/2")))

pA <- ggplot(dA, aes(time, OD, color = series, shape = series)) +
  annotate("rect", xmin = 20, xmax = 40, ymin = -Inf, ymax = Inf,
           alpha = 0.10, fill = "orange") +
  geom_line(linewidth = 0.6) + geom_point(size = 2) +
  annotate("text", x = 30, y = 0.92, label = "transient rise", size = 3.2) +
  labs(x = "Time (s)", y = "Normalised OD600 (OD')",
       color = "Series", shape = "Series",
       title = "Sample 3: non-monotonic turbidity (triplicate) vs. diluted / acid controls") +
  theme_bw(base_size = 12)

ggsave("/Users/rickabiko/授業/生物化学基礎実験/ターム6/図_試料3_非単調.png",
       pA, width = 8, height = 5, dpi = 150)

# ---- 図B:溶菌後の試料3添加によるOD一時上昇(確認実験) ----
dB <- raw %>% select(time, `Sample3 溶菌後`) %>%
  rename(OD = `Sample3 溶菌後`) %>% filter(!is.na(OD))

pB <- ggplot(dB, aes(time, OD)) +
  geom_line(color = "firebrick", linewidth = 0.7) +
  geom_point(color = "firebrick", size = 2.4) +
  geom_vline(xintercept = 0, linetype = 3) +
  annotate("text", x = 60, y = 0.33,
           label = "Sample 3 added to a fully lysed suspension\n(standard lysozyme, OD<0.10): OD rises transiently",
           hjust = 0.5, size = 3.2) +
  labs(x = "Time after adding Sample 3 (s)", y = "OD600 (raw)",
       title = "Confirmation: Sample 3 raises turbidity of post-lysis debris") +
  theme_bw(base_size = 12)

ggsave("/Users/rickabiko/授業/生物化学基礎実験/ターム6/図_試料3_溶菌後.png",
       pB, width = 8, height = 4.5, dpi = 150)

cat("done: 図_試料3_非単調.png, 図_試料3_溶菌後.png\n")
