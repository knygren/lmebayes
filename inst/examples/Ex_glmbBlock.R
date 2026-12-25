## Row-block glmb (warpbreaks): separate Poisson regressions BY wool type,
## each with its own prior from Prior_SetupGroup()

set.seed(42)
data("warpbreaks", package = "datasets")

ps_block <- Prior_SetupGroup(
  breaks ~ tension,
  group = "wool",
  data = warpbreaks,
  family = poisson()
)

out_bglmb <- glmbBlock(
  breaks ~ tension,
  block = "wool",
  family = poisson(),
  pfamily_list = pfamily_list(ps_block),
  data = warpbreaks,
  n = 200L,
  use_parallel = FALSE
)

print(out_bglmb)
summary(out_bglmb)
