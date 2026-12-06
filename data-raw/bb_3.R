# book_banning top-up, step 3 of 3: combine the two fits and summarize.
# Run with source("data-raw/bb_3.R", echo = TRUE).

fit <- if (n2 > 0L) glmerb_combine(fit1, fit2) else fit1
rw  <- fit$ridge_weights
message(sprintf("combined: ESS %.1f of %d  TV %.3g  Pareto k %.2f  (target %g %s)",
                rw$ess, rw$n, rw$tv, rw$k_hat, target_ess,
                if (rw$ess >= target_ess) "reached" else "missed"))
message(sprintf("DIC: combined %.2f  (run 1 %.2f%s)", fit$DIC, fit1$DIC,
                if (n2 > 0L) sprintf(", run 2 %.2f", fit2$DIC) else ""))
print(summary(fit, groups = levels(dat$state)))
