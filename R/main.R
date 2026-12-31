# =====================================================================
# Projet QRM : dépendance entre les rendements du CAC 40 et du DAX
# Données : cac40_dax.csv (clôtures communes, 01/03/1990 - 09/05/2022)
# Source  : Yahoo Finance (^FCHI et ^GDAXI), extraction du 10/05/2022
#           archivée sur https://github.com/antoinecarme/TimeSeriesData
#           (dossier YahooFinance_2022-05-10/eurindex)
# Packages : install.packages(c("fGarch", "copula", "VineCopula"))
# Les renvois « diapo n » visent le chapitre « Copule et dépendance ».
# Durée : 15 à 20 minutes sur 4 coeurs (surtout le test d'ajustement, partie 7) ;
#           plus sous Windows, où le calcul n'est pas parallèle : réduire B_gof.
# =====================================================================
suppressPackageStartupMessages({
  library(fGarch)      # GARCH et loi de Student asymétrique
  library(copula)      # copule empirique
  library(VineCopula)  # estimation, simulation, copules de survie
  library(parallel) })
RNGkind("L'Ecuyer-CMRG"); set.seed(2026)
coeurs <- if (.Platform$OS.type == "windows") 1 else max(1, detectCores())
B_gof <- 200; B_boot <- 300; N_sim <- 1e6
titre <- function(x) cat("\n#####", x, "\n")

## ---- 1. Données ----------------------------------------------------
titre("1. Données")
m <- read.csv("cac40_dax.csv"); m$date <- as.Date(m$date)
# rendements logarithmiques en %, entre deux jours de cotation communs
r <- data.frame(date = m$date[-1], cac = 100 * diff(log(m$cac40)), dax = 100 * diff(log(m$dax)))
n <- nrow(r); an <- as.integer(format(r$date, "%Y"))
cat("clôtures communes :", nrow(m), "| rendements : n =", n, "| du", format(r$date[1]), "au", format(r$date[n]), "\n")
kurt <- function(x) mean((x - mean(x))^4) / mean((x - mean(x))^2)^2
print(round(sapply(r[2:3], function(x) c(moyenne = mean(x), ecart_type = sd(x), min = min(x), q01 = quantile(x, .01)[[1]],
      q99 = quantile(x, .99)[[1]], max = max(x), kurtosis = kurt(x))), 3))
cat("p-valeurs Ljung-Box (20 retards) des rendements au carré :",
    sapply(r[2:3], function(x) Box.test(x^2, 20, "Ljung")$p.value), "\n")

# contrôle : clôtures retrouvées dans EuStockMarkets (R, 1991-1998), à 0,15 point près
e <- as.data.frame(EuStockMarkets); k <- m$date >= as.Date("1991-07-01") & m$date <= as.Date("1998-08-24")
cat("clôtures EuStockMarkets retrouvées : CAC", mean(sapply(e$CAC, function(x) min(abs(m$cac40[k] - x)) < .15)),
    "| DAX", mean(sapply(e$DAX, function(x) min(abs(m$dax[k] - x)) < .15)), "\n")

## ---- 2. Marges : filtrer la volatilité (GARCH) ---------------------
titre("2. Marges")
# aparch avec delta = 2 : modèle GJR, la volatilité réagit plus aux baisses
ajuste <- function(x, loi = "sstd", gjr = TRUE) suppressWarnings(
  if (gjr) garchFit(~aparch(1, 1), data = x, cond.dist = loi, delta = 2, include.delta = FALSE, trace = FALSE)
  else     garchFit(~garch(1, 1), data = x, cond.dist = loi, trace = FALSE))
grille <- expand.grid(gjr = c(FALSE, TRUE), loi = c("norm", "std", "sstd"), stringsAsFactors = FALSE)
grille[c("AIC_cac", "AIC_dax")] <- t(sapply(1:nrow(grille), function(i) sapply(r[2:3], function(x)
  ajuste(x, grille$loi[i], grille$gjr[i])@fit$ics[["AIC"]] * n)))
print(grille)
G <- lapply(r[2:3], ajuste)
for (j in names(G)) { cat("\n", j, "\n"); print(round(G[[j]]@fit$matcoef[, 1:2], 4)) }
Z <- sapply(G, function(g) as.numeric(residuals(g, standardize = TRUE)))
par_m <- lapply(G, coef)
V <- sapply(names(G), function(j) psstd(Z[, j], nu = par_m[[j]][["shape"]], xi = par_m[[j]][["skew"]]))
cat("\nContrôle des résidus (p-valeurs)\n")
print(round(sapply(names(G), function(j) c(LjungBox_z = Box.test(Z[, j], 20, "Ljung")$p.value,
      LjungBox_z2 = Box.test(Z[, j]^2, 20, "Ljung")$p.value, KS_loi = ks.test(V[, j], "punif")$p.value)), 3))

## ---- 3. Pseudo-observations et mesures de dépendance (diapos 23-47) -
titre("3. Dépendance")
rangs <- function(X) apply(X, 2, rank) / (nrow(X) + 1)
U <- rangs(Z)
tau <- cor(U, method = "kendall")[1, 2]
cat("rendements bruts : corr. linéaire", cor(r$cac, r$dax), "| tau", cor(r$cac, r$dax, method = "kendall"),
    "| rho de Spearman", cor(r$cac, r$dax, method = "spearman"), "\n")
cat("résidus filtrés  : corr. linéaire", cor(Z)[1, 2], "| tau", tau, "| rho de Spearman", cor(U)[1, 2], "\n")
cat("test d'indépendance (tau) : z =", tau / sqrt(2 * (2 * n + 5) / (9 * n * (n - 1))), "\n")
lamL <- function(U, q) mean(U[, 1] <= q & U[, 2] <= q) / q          # C(q,q)/q
lamU <- function(U, q) mean(U[, 1] >= 1 - q & U[, 2] >= 1 - q) / q  # C*(q,q)/q
bs <- mclapply(1:B_boot, function(b) { W <- rangs(Z[sample(n, replace = TRUE), ])
  sapply(c(.1, .05, .02, .01), function(q) c(lamL(W, q), lamU(W, q), lamL(W, q) - lamU(W, q))) }, mc.cores = coeurs)
bs <- simplify2array(bs)
for (k in 1:4) { q <- c(.1, .05, .02, .01)[k]
  cat(sprintf("q = %4.2f  gauche %.3f  droite %.3f  différence %.3f  IC95 [%.3f ; %.3f]\n", q, lamL(U, q), lamU(U, q),
      lamL(U, q) - lamU(U, q), quantile(bs[3, k, ], .025), quantile(bs[3, k, ], .975))) }

## ---- 4. Choix de la famille : pseudo-maximum de vraisemblance ------
titre("4. Familles, échantillon complet")
fam <- c(Gaussienne = 1, Student = 2, Clayton = 3, Gumbel = 4, Frank = 5, "Gumbel de survie" = 14,
         "Gumbel-Clayton" = 7, "Gumbel-Clayton de survie" = 17)
estime <- function(U, f) { e <- BiCopEst(U[, 1], U[, 2], f)
  data.frame(par = e$par, par2 = e$par2, ll = e$logLik, AIC = e$AIC, BIC = e$BIC, tau = e$tau,
             lamL = e$taildep$lower, lamU = e$taildep$upper) }
tab <- do.call(rbind, lapply(fam, function(f) estime(U, f))); print(round(tab[order(tab$AIC), ], 3))

## ---- 5. Estimation de la copule de Student -------------------------
titre("5. Student : trois méthodes, échantillon complet")
eIFM <- BiCopEst(V[, 1], V[, 2], 2); s <- tab["Student", ]
cat("moments : rho = sin(pi tau / 2) =", sin(pi * tau / 2), "\n")
cat("pseudo-MV : rho =", s$par, " nu =", s$par2, " lambda =", s$lamL, "\n")
cat("IFM : rho =", eIFM$par, " nu =", eIFM$par2, "\n")

## ---- 6. La dépendance est-elle stable ? ----------------------------
titre("6. Stabilité par période de cinq ans")
bornes <- c(1990, 1995, 2000, 2005, 2010, 2015, 2023)
per <- cut(an, bornes, right = FALSE, labels = c("1990-1994", "1995-1999", "2000-2004", "2005-2009", "2010-2014", "2015-2022"))
Up <- lapply(split(as.data.frame(Z), per), function(z) rangs(as.matrix(z)))   # rangs dans chaque période
tp <- lapply(fam, function(f) do.call(rbind, lapply(Up, estime, f = f)))
print(data.frame(n = sapply(Up, nrow), tau_emp = round(sapply(Up, function(u) cor(u, method = "kendall")[1, 2]), 3), round(tp$Student, 3)))
print(data.frame(q05_gauche = sapply(Up, lamL, .05), q05_droite = sapply(Up, lamU, .05)))
cat("\nGumbel-Clayton de survie, par période\n"); print(round(tp[["Gumbel-Clayton de survie"]], 3))
npar <- c(1, 2, 1, 1, 1, 1, 2, 2) * 6
AICp <- sapply(tp, function(t) sum(t$ll)); AICp <- data.frame(ll = AICp, k = npar, AIC = 2 * npar - 2 * AICp)
# Student avec un rho par période et un seul nu
ll_nu <- function(nu, Up, detail = FALSE) {
  cte <- lgamma(nu / 2 + 1) + lgamma(nu / 2) - 2 * lgamma((nu + 1) / 2)
  o <- sapply(Up, function(u) { x <- qt(u[, 1], nu); y <- qt(u[, 2], nu); a <- x^2 + y^2; b <- x * y   # log-densité de la copule
    c0 <- length(x) * cte + (nu + 1) / 2 * sum(log1p(x^2 / nu) + log1p(y^2 / nu))
    p <- optimize(function(rho) c0 - length(x) / 2 * log(1 - rho^2) - (nu / 2 + 1) * sum(log1p((a - 2 * rho * b) / (nu * (1 - rho^2)))),
                  c(.1, .99), maximum = TRUE, tol = 1e-7); c(p$maximum, p$objective) })
  if (detail) o else sum(o[2, ]) }
nu_c <- optimize(ll_nu, c(2.1, 30), Up = Up, maximum = TRUE)$maximum; oc <- ll_nu(nu_c, Up, TRUE)
AICp <- rbind(AICp, "Student, nu commun" = c(sum(oc[2, ]), 7, 14 - 2 * sum(oc[2, ])))
# référence : paramètres constants, mêmes pseudo-observations par période
Uc <- do.call(rbind, Up); ec <- BiCopEst(Uc[, 1], Uc[, 2], 2)
AICp <- rbind(AICp, "Student, constante" = c(ec$logLik, 2, ec$AIC))
AICp$BIC <- AICp$k * log(n) - 2 * AICp$ll; print(round(AICp[order(AICp$AIC), ], 1))
lamt <- function(rho, nu) 2 * pt(-sqrt((nu + 1) * (1 - rho) / (1 + rho)), nu + 1)
cat("nu commun =", nu_c, "\n"); print(round(rbind(rho = oc[1, ], lambda = lamt(oc[1, ], nu_c)), 3))
rv <- 2 * (sum(oc[2, ]) - ec$logLik); cat("rapport de vraisemblance, rho constant :", rv, " p =", pchisq(rv, 5, lower.tail = FALSE), "\n")
rv <- 2 * (sum(tp$Student$ll) - sum(oc[2, ])); cat("rapport de vraisemblance, nu commun :", rv, " p =", pchisq(rv, 5, lower.tail = FALSE), "\n")
# erreurs-types par bootstrap (on retire des jours dans chaque période)
Zp <- split(as.data.frame(Z), per)
bo <- do.call(rbind, mclapply(1:B_boot, function(b) { Ub <- lapply(Zp, function(z) rangs(as.matrix(z[sample(nrow(z), replace = TRUE), ])))
  nu <- optimize(ll_nu, c(2.1, 30), Up = Ub, maximum = TRUE, tol = .01)$maximum; rho <- ll_nu(nu, Ub, TRUE)[1, ]; c(nu, rho, lamt(rho, nu)) }, mc.cores = coeurs))
cat("bootstrap : nu, six rho, six lambda\n")
print(round(apply(bo, 2, function(x) c(err_type = sd(x), quantile(x, c(.025, .975)))), 3))

# BiCopCDF arrondit nu à l'entier supérieur : on interpole en 1/nu
Cth <- function(u, v, f, a = 0, b = 0) { if (f != 2 || b == round(b)) return(BiCopCDF(u, v, f, a, b))
  b0 <- floor(b); w <- (1 / b - 1 / (b0 + 1)) / (1 / b0 - 1 / (b0 + 1))
  w * BiCopCDF(u, v, 2, a, b0) + (1 - w) * BiCopCDF(u, v, 2, a, b0 + 1) }

## ---- 7. Test d'ajustement de Cramér-von Mises (diapo 66) -----------
titre("7. Test d'ajustement")
Sn <- function(U, f, a, b) sum((C.n(U, U) - Cth(U[, 1], U[, 2], f, a, b))^2)
gof <- function(U, f) { e <- BiCopEst(U[, 1], U[, 2], f); s0 <- Sn(U, f, e$par, e$par2)
  sb <- unlist(mclapply(1:B_gof, function(b) { W <- rangs(BiCopSim(nrow(U), f, e$par, e$par2))
    eb <- BiCopEst(W[, 1], W[, 2], f); Sn(W, f, eb$par, eb$par2) }, mc.cores = coeurs))
  c(Sn = s0, p = (sum(sb >= s0) + .5) / (B_gof + 1)) }
tg <- do.call(rbind, lapply(c("Gaussienne", "Student", "Gumbel-Clayton de survie"), function(f) {
  x <- do.call(rbind, lapply(c(list("1990-2022" = U), Up), gof, f = fam[[f]]))
  data.frame(copule = f, periode = rownames(x), x, row.names = NULL) }))
print(tg, digits = 3)

## ---- 8. VaR et ES d'un portefeuille 50 % CAC 40, 50 % DAX ----------
titre("8. VaR et ES pour le jour suivant")
filtre <- function(x, p) { s2 <- numeric(length(x) + 1); e <- x - p[["mu"]]; s2[1] <- mean(e^2)   # variance GJR
  for (t in seq_along(x)) s2[t + 1] <- p[["omega"]] + p[["alpha1"]] * (abs(e[t]) - p[["gamma1"]] * e[t])^2 + p[["beta1"]] * s2[t]
  sqrt(s2) }
sig <- sapply(names(G), function(j) filtre(r[[j]], par_m[[j]]))
cat("écart maximal avec les volatilités de fGarch :", max(abs(sig[1:n, ] - sapply(G, volatility))[-(1:50), ]), "\n")
cat("volatilités prévues (%) :", sig[n + 1, ], "\n")
der <- "2015-2022"; k <- length(Up)
cop <- list("Indépendance" = c(0, 0, 0), Gaussienne = c(1, tp$Gaussienne[k, "par"], 0), Student = c(2, oc[1, k], nu_c),
            "Gumbel-Clayton de survie" = c(17, unlist(tp[["Gumbel-Clayton de survie"]][k, c("par", "par2")])), Comonotonie = c(NA, 0, 0))
qz <- lapply(par_m, function(p) function(u) qsstd(u, nu = p[["shape"]], xi = p[["skew"]]))
mesures <- function(L, a = .01) { v <- quantile(L, 1 - a, names = FALSE); c(v, mean(L[L >= v])) }
res <- t(sapply(cop, function(c0) { set.seed(1); W <- if (is.na(c0[1])) { u <- runif(N_sim); cbind(u, u) } else BiCopSim(N_sim, c0[1], c0[2], c0[3])
  X <- sapply(1:2, function(j) par_m[[j]][["mu"]] + sig[n + 1, j] * qz[[j]](W[, j]))
  L <- -100 * ((exp(X[, 1] / 100) + exp(X[, 2] / 100)) / 2 - 1)
  pj <- if (is.na(c0[1])) .01 else Cth(.01, .01, c0[1], c0[2], c0[3])
  c(mesures(L), mesures(L, .001), pj) }))
colnames(res) <- c("VaR99", "ES99", "VaR99.9", "ES99.9", "P(deux krachs 1%)"); print(round(res, 4))

## ---- 9. Backtest hors échantillon de la VaR à 99 % -----------------
titre("9. Backtest")
fen <- 2000; pas <- 250; dep <- seq(fen + 1, n, by = pas)
fb <- c("Indépendance" = 0, Gaussienne = 1, Student = 2, "Gumbel-Clayton de survie" = 17)
bt <- do.call(rbind, mclapply(dep, function(t0) { app <- (t0 - fen):(t0 - 1); jours <- t0:min(t0 + pas - 1, n)
  g <- lapply(r[2:3], function(x) coef(ajuste(x[app])))
  s <- sapply(1:2, function(j) filtre(r[c(app, jours), j + 1], g[[j]])[fen + seq_along(jours)])
  z <- sapply(1:2, function(j) (r[app, j + 1] - g[[j]][["mu"]]) / filtre(r[app, j + 1], g[[j]])[1:fen]); u <- rangs(z)
  o <- data.frame(date = r$date[jours], L = -100 * ((exp(r$cac[jours] / 100) + exp(r$dax[jours] / 100)) / 2 - 1))
  for (f in names(fb)) { set.seed(t0); W <- if (fb[f] == 0) matrix(runif(2e5), ncol = 2) else { e <- BiCopEst(u[, 1], u[, 2], fb[[f]]); BiCopSim(1e5, fb[[f]], e$par, e$par2) }
    q <- sapply(1:2, function(j) qsstd(W[, j], nu = g[[j]][["shape"]], xi = g[[j]][["skew"]]))
    o[paste0(c("VaR_", "ES_"), f)] <- t(sapply(seq_along(jours), function(i)
      mesures(-100 * ((exp((g[[1]][["mu"]] + s[i, 1] * q[, 1]) / 100) + exp((g[[2]][["mu"]] + s[i, 2] * q[, 2]) / 100)) / 2 - 1)))) }
  o }, mc.cores = coeurs, mc.preschedule = FALSE))
N <- nrow(bt); cat("jours testés :", N, "du", format(bt$date[1]), "au", format(bt$date[N]), "| dépassements attendus :", N / 100, "\n")
print(t(sapply(names(fb), function(f) { d <- bt$L > bt[[paste0("VaR_", f)]]; x <- sum(d); p <- x / N   # test de Kupiec
  lr <- -2 * (x * log(.01) + (N - x) * log(.99) - x * log(p) - (N - x) * log(1 - p))
  c(depassements = x, taux_pct = round(100 * p, 2), p_Kupiec = signif(pchisq(lr, 1, lower.tail = FALSE), 3),
    perte_moy_au_dela = round(mean(bt$L[d]), 2), ES_prevu = round(mean(bt[[paste0("ES_", f)]][d]), 2)) })))

## ---- 10. Figures ---------------------------------------------------
set.seed(10)
bleu <- "#0072B2"; rouge <- "#C44500"; gris <- "#6B6B6B"; vert <- "#00795C"
ouvre <- function(f, h = 3.6, mf = c(1, 2)) { png(f, 7.2, h, units = "in", res = 250, pointsize = 9)
  par(mfrow = mf, mar = c(3.6, 3.8, 2.2, .8), mgp = c(2.3, .7, 0), las = 1, bty = "l", cex = 1, cex.main = 1, font.main = 1, cex.axis = .85) }
pt <- adjustcolor(bleu, .22)

ouvre("fig1_donnees.png")
plot(m$date, 100 * m$dax / m$dax[1], type = "l", log = "y", col = rouge, lwd = 1.2, lty = 1, xlab = "", ylab = "Base 100 le 01/03/1990 (éch. log)", main = "a) Indices", ylim = c(70, 1000))
lines(m$date, 100 * m$cac40 / m$cac40[1], col = bleu, lwd = 1.2)
text(as.Date("2012-01-01"), 660, "DAX", col = rouge); text(as.Date("2012-01-01"), 130, "CAC 40", col = bleu)
plot(r$date, sig[1:n, 1], type = "l", col = bleu, lwd = .9, xlab = "", ylab = "Volatilité journalière (%)", main = "b) Volatilité estimée par GARCH, CAC 40", ylim = c(0, 7))
text(as.Date(c("2008-11-01", "2020-03-15")), c(6.1, 6.7), c("2008", "2020"), col = gris)
dev.off()

ouvre("fig3_pseudo_obs.png", 3.8)
plot(r$cac, r$dax, pch = 16, cex = .4, col = pt, asp = 1, xlab = "Rendement CAC 40 (%)", ylab = "Rendement DAX (%)", main = "a) Rendements journaliers bruts")
plot(U, pch = 16, cex = .35, col = pt, asp = 1, xlab = expression(hat(U)[1] ~ "(CAC 40)"), ylab = expression(hat(U)[2] ~ "(DAX)"), main = "b) Pseudo-observations des résidus")
dev.off()

H <- (C.n(U, U) * n - 1) / (n - 1); Fi <- (rank(Z[, 1]) - 1) / (n - 1); Gi <- (rank(Z[, 2]) - 1) / (n - 1)
chi <- (H - Fi * Gi) / sqrt(Fi * (1 - Fi) * Gi * (1 - Gi)); lam <- 4 * sign((Fi - .5) * (Gi - .5)) * pmax((Fi - .5)^2, (Gi - .5)^2)
ok <- abs(lam) < 4 * (1 / (n - 1) - .5)^2 & is.finite(chi); titre("chi-plot")
cat("part au-dessus de la bande :", mean(chi[ok] > 1.78 / sqrt(n)), "| chi moyen, lambda > 0,8 : bas-gauche", mean(chi[ok & lam > .8 & Fi < .5]), " haut-droit", mean(chi[ok & lam > .8 & Fi > .5]), "\n")
iw <- unique(round(seq(1, n, length.out = 400))); gw <- c(0, exp(seq(log(1e-9), 0, length.out = 8000))); Kg <- c(0, gw[-1] - gw[-1] * log(gw[-1]))
W <- sapply(iw, function(i) sum((gw[-1] + gw[-length(gw)]) / 2 * diff(pbeta(Kg, i, n + 1 - i))))
ouvre("fig4_chi_kplot.png")
bg <- Fi < .5
plot(lam[ok], chi[ok], pch = 16, cex = .35, col = ifelse(lam[ok] > 0 & !bg[ok], adjustcolor(rouge, .22), pt), xlab = expression(lambda[i]), ylab = expression(chi[i]), main = expression("a) " * chi * "-plot"), ylim = c(-.25, 1))
abline(h = c(-1, 1) * 1.78 / sqrt(n), lty = 2, col = gris)
legend("bottomleft", c("hausses communes", "autres jours"), pch = 16, col = c(rouge, bleu), bty = "n", cex = .85, horiz = TRUE)
plot(W, sort(H)[iw], pch = 16, cex = .5, col = bleu, xlab = expression(W[i:n] ~ "(attendu sous indépendance)"), ylab = expression(H[(i)] ~ "(observé)"), main = "b) K-plot", xlim = 0:1, ylim = 0:1)
abline(0, 1, lty = 2, col = gris); curve(ifelse(x > 0, x - x * log(x), 0), 1e-6, 1, add = TRUE, col = gris)
text(.62, .47, "indépendance", col = gris, cex = .85, pos = 4); text(.13, .8, "dépendance\nparfaite", col = gris, cex = .85)
dev.off()

qs <- seq(.005, .2, .005)
bq <- simplify2array(mclapply(1:B_boot, function(b) { W <- rangs(Z[sample(n, replace = TRUE), ]); sapply(qs, function(q) c(lamL(W, q), lamU(W, q))) }, mc.cores = coeurs))
sty <- list(Student = c(bleu, 1, 2.2), Gaussienne = c(gris, 2, 1.5), "Gumbel-Clayton de survie" = c(rouge, 4, 1.5))
ouvre("fig5_queues.png", 3.8)
for (k in 1:2) { emp <- sapply(qs, function(q) if (k == 1) lamL(U, q) else lamU(U, q))
  plot(qs, emp, type = "n", ylim = c(0, 1), xlim = c(0, .2), xlab = "Seuil q", ylab = if (k == 1) "C(q, q) / q" else "C*(q, q) / q", main = c("a) Baisses communes (queue gauche)", "b) Hausses communes (queue droite)")[k])
  polygon(c(qs, rev(qs)), c(apply(bq[k, , ], 1, quantile, .025), rev(apply(bq[k, , ], 1, quantile, .975))), col = "grey87", border = NA); points(qs, emp, pch = 16, cex = .6)
  qf <- c(.0005, .001, .002, qs)
  for (nm in names(sty)) { p <- tab[nm, ]; C <- function(u) Cth(u, u, fam[[nm]], p$par, p$par2)
    lines(qf, if (k == 1) C(qf) / qf else (2 * qf - 1 + C(1 - qf)) / qf, col = sty[[nm]][1], lty = as.integer(sty[[nm]][2]), lwd = as.numeric(sty[[nm]][3])) }
  if (k == 1) legend("bottomright", c("données et IC à 95 %", names(sty)), pch = c(16, NA, NA, NA), lty = c(NA, 1, 2, 4), lwd = c(NA, 2.2, 1.5, 1.5), col = c("black", bleu, gris, rouge), bty = "n", cex = .85) }
dev.off()

tr <- sapply(seq(500, n, 20), function(i) cor(Z[(i - 499):i, 1], Z[(i - 499):i, 2], method = "kendall"))
ouvre("fig6_stabilite.png", 3.2, c(1, 1))
plot(r$date[seq(500, n, 20)], tr, type = "l", col = bleu, lwd = 1.6, ylim = c(.3, .9), xlim = range(r$date), xlab = "", ylab = expression(tau ~ "de Kendall"), main = "")
abline(h = tau, lty = 2, col = gris); text(as.Date("1991-06-01"), tau + .03, "ensemble des 32 ans", col = gris, cex = .85, adj = 0)
for (k in 1:6) { d <- range(r$date[per == levels(per)[k]]); ci <- 2 / pi * asin(quantile(bo[, 1 + k], c(.025, .975)))
  rect(d[1], ci[1], d[2], ci[2], col = adjustcolor(rouge, .25), border = NA); segments(d[1], 2 / pi * asin(oc[1, k]), d[2], col = rouge, lwd = 2) }
legend("bottomright", c("données, 500 jours glissants", "copule de Student par période (bande : IC à 95 %)"), col = c(bleu, rouge), lwd = 2, bty = "n", cex = .85)
dev.off()

ouvre("fig2_marges.png", 3.8)
for (j in 1:2) { x <- sort(Z[, j]); q <- qz[[j]](ppoints(n)); plot(q, x, pch = 16, cex = .45, col = bleu, xlab = "Quantile de la loi de Student asymétrique", ylab = "Quantile observé des résidus", main = c("a) CAC 40", "b) DAX")[j], xlim = range(q, x), ylim = range(q, x)); abline(0, 1, lty = 2, col = gris) }
dev.off()

ouvre("fig7_validation.png", 3.9)
u <- Up[[k <- 6]]; g <- seq(.02, .98, .02); niv <- seq(.1, .9, .1); GG <- as.matrix(expand.grid(g, g))
contour(g, g, matrix(C.n(GG, u), length(g)), levels = niv, lwd = 1.5, labcex = .7, xlab = expression(u[1]), ylab = expression(u[2]), main = "a) Copule empirique et Student, 2015-2022")
contour(g, g, matrix(Cth(GG[, 1], GG[, 2], 2, oc[1, 6], nu_c), length(g)), levels = niv, col = rouge, lty = 2, lwd = 1.5, add = TRUE, drawlabels = FALSE)
legend("bottomleft", c("empirique", "Student estimée"), col = c("black", rouge), lty = 1:2, lwd = 1.5, bty = "n", cex = .85)
set.seed(7); plot(BiCopSim(nrow(u), 2, oc[1, 6], nu_c), pch = 16, cex = .4, col = adjustcolor(rouge, .4), asp = 1, xlab = expression(u[1]), ylab = expression(u[2]), main = paste("b)", nrow(u), "jours : données et simulation"))
points(u, pch = 16, cex = .4, col = adjustcolor(bleu, .4)); legend("topleft", c("données", "simulation"), pch = 16, col = c(bleu, rouge), bty = "n", cex = .85)
dev.off()

ouvre("fig8_backtest.png", 3.4, c(1, 1))
d <- bt$L > bt$VaR_Student
plot(bt$date, bt$L, type = "h", col = "grey75", lwd = .5, xlab = "", ylab = "Perte journalière (%)", ylim = c(-2, 17), yaxs = "i")
lines(bt$date, bt$VaR_Student, col = bleu, lwd = .9); points(bt$date[d], bt$L[d], pch = 4, cex = .6, col = rouge, lwd = 1.3)
legend("topleft", c("perte", "VaR à 99 % prévue la veille (copule de Student)", "dépassement"), col = c("grey60", bleu, rouge), lty = c(1, 1, NA), pch = c(NA, NA, 4), lwd = c(1, 1.5, 1.3), bty = "n", cex = .85)
dev.off()
cat("\n"); print(sessionInfo()$R.version$version.string); for (p in c("fGarch", "copula", "VineCopula")) cat(p, format(packageVersion(p)), "\n")

