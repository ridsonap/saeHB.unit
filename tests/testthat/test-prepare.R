test_that("units are matched to domains by identifier, not by position", {
  # Version 0.1.0 used the raw domain code as an index (u[d[j]]) and, with
  # missing responses, assumed unit rows sorted by domain in the order of the
  # area data. Shuffled rows and character codes must give the same mapping.
  base <- saeHB.unit:::.prepare_unit(
    CornHec ~ CornPix + SoyBeansPix, cornsoybean, corn_xpop(), "County", "N"
  )
  sh <- corn_shuffled()
  shuf <- saeHB.unit:::.prepare_unit(
    CornHec ~ CornPix + SoyBeansPix, sh$units, sh$xpop, "County", "N"
  )
  dom_base <- base$domains[base$dom_idx]
  dom_shuf <- sub("^c", "", shuf$domains[shuf$dom_idx])
  key_base <- paste(dom_base, base$ys)
  key_shuf <- paste(dom_shuf, shuf$ys)
  expect_setequal(key_shuf, key_base)
  # population means stay with their domain
  expect_equal(
    shuf$Xbar[match(paste0("c", 1:12), shuf$domains), "CornPix"],
    base$Xbar[match(as.character(1:12), base$domains), "CornPix"]
  )
  expect_equal(shuf$nd[match(paste0("c", 1:12), shuf$domains)], base$nd)
})

test_that("only units with a missing response are dropped", {
  # Version 0.1.0 used na.omit() on the whole unit data set, which also
  # dropped units with NA in unrelated columns.
  units <- cornsoybean
  units$unrelated <- NA
  units$unrelated[1] <- 1
  units$CornHec[2] <- NA
  d <- saeHB.unit:::.prepare_unit(CornHec ~ CornPix + SoyBeansPix, units, corn_xpop(), "County")
  expect_equal(length(d$ys), nrow(cornsoybean) - 1)
  expect_equal(d$n_drop, 1)
})

test_that("factor covariates and intercept-only models get the right design", {
  units <- cornsoybean
  units$grp <- factor(ifelse(units$SoyBeansPix > 150, "high", "low"))
  xpop <- corn_xpop()
  pm <- cbind(xpop$CornPix, 0.5)
  d <- saeHB.unit:::.prepare_unit(CornHec ~ CornPix + grp, units, xpop, "County", popnmean_xpop = pm)
  expect_equal(colnames(d$Xs), c("(Intercept)", "CornPix", "grplow"))
  expect_equal(colnames(d$Xbar), colnames(d$Xs))
  d0 <- saeHB.unit:::.prepare_unit(CornHec ~ 1, cornsoybean, xpop, "County")
  expect_equal(ncol(d0$Xs), 1)
  expect_equal(ncol(d0$Xbar), 1)
})

test_that("invalid inputs give clear errors", {
  xpop <- corn_xpop()
  expect_error(
    saeHB.unit:::.prepare_unit(CornHec ~ CornPix, cornsoybean, xpop[-1, ], "County"),
    "Every sampled domain"
  )
  expect_error(
    saeHB.unit:::.prepare_unit(CornHec ~ CornPix, cornsoybean, rbind(xpop, xpop[1, ]), "County"),
    "one row per domain"
  )
  units <- cornsoybean
  units$CornPix[3] <- NA
  expect_error(
    saeHB.unit:::.prepare_unit(CornHec ~ CornPix, units, xpop, "County"),
    "contain NA"
  )
  xpop_small <- xpop
  xpop_small$N[5] <- 1
  expect_error(
    saeHB.unit:::.prepare_unit(CornHec ~ CornPix, cornsoybean, xpop_small, "County", "N"),
    "exceeds the population size"
  )
  expect_error(
    saeHB.unit:::.prepare_unit(CornHec ~ CornPix, cornsoybean, xpop, "Kab"),
    "not found"
  )
  units <- cornsoybean
  units$const <- 1
  xpop$const <- 1
  expect_error(
    saeHB.unit:::.prepare_unit(CornHec ~ CornPix + const, units, xpop, "County"),
    "linearly dependent"
  )
})
