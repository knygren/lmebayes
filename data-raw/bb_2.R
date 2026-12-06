# book_banning top-up, step 2 of 3: glmerb_topup() run of n2 draws (n2 from
# bb_1.R), reusing the setup of fit1.
# Run with source("data-raw/bb_2.R", echo = TRUE); answer y if it prompts.

if (n2 > 0L) {
  fit2 <- glmerb_topup(fit1, n = n2)
  message(sprintf("run 2: ESS %.1f of %d", fit2$ridge_weights$ess, n2))
} else {
  message("run 1 already reached ESS 1000; no top-up needed.")
}
