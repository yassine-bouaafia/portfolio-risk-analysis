# =====================================================================
#  PROJET MATH FI - Analyse du risque d'un portefeuille multi-actifs
#  Beta (formule + regression), volatilite, VaR, diversification, crypto
#  Donnees : cours ajustes Yahoo Finance, 01/12/2023 -> 27/11/2026
#  Packages : aucun (R de base uniquement)
# =====================================================================

# --- 0. Parametres ----------------------------------------------------
# Le CSV est cherche dans le dossier de travail, sinon sur le Bureau
fichier  <- if (file.exists("donnees_projet_mathfi.csv")) "donnees_projet_mathfi.csv" else "~/Desktop/donnees_projet_mathfi.csv"
dossier  <- file.path(dirname(normalizePath(fichier)), "resultats_mathfi")   # sorties (tableaux + graphiques)
dir.create(dossier, showWarnings = FALSE)

V0       <- 1000000   # valeur du portefeuille : 1 000 000 EUR
r_f      <- 0.02      # taux sans risque annuel (hypothese, ordre de grandeur du taux BCE / ESTR)
T_opt    <- 0.25      # maturite des options : 3 mois
jours_an <- 252       # nombre de jours de bourse par an

# --- 1. Donnees et rendements ----------------------------------------
data  <- read.csv(fichier)
data$Date <- as.Date(data$Date)
prix  <- data[, -1]

# Rendements arithmetiques journaliers (additifs entre actifs -> rendement de portefeuille = somme ponderee)
rdt <- as.data.frame(apply(prix, 2, function(p) p[-1] / p[-length(p)] - 1))
dates <- data$Date[-1]

# --- 2. Valorisation des options (Black-Scholes) ----------------------
# Call sur LVMH et Put sur le CAC 40, a la monnaie (K = S), maturite 3 mois.
# Il n'existe pas d'historique gratuit de prix d'options : on reconstitue chaque jour
# le prix d'une option ATM 3 mois avec Black-Scholes (Hull, chap. 15).
# Rendement journalier = variation de valeur d'une option ATM achetee la veille et revendue le jour suivant.
bs_prix <- function(S, K, T, r, sigma, type = "call") {
  d1 <- (log(S / K) + (r + sigma^2 / 2) * T) / (sigma * sqrt(T))
  d2 <- d1 - sigma * sqrt(T)
  if (type == "call") S * pnorm(d1) - K * exp(-r * T) * pnorm(d2)
  else                K * exp(-r * T) * pnorm(-d2) - S * pnorm(-d1)
}
bs_delta <- function(S, K, T, r, sigma, type = "call") {
  d1 <- (log(S / K) + (r + sigma^2 / 2) * T) / (sigma * sqrt(T))
  if (type == "call") pnorm(d1) else pnorm(d1) - 1
}

rdt_option <- function(S, sigma, type) {
  n <- length(S); out <- numeric(n - 1)
  for (t in 2:n) {
    K  <- S[t - 1]                                         # strike ATM a l'achat
    C0 <- bs_prix(S[t - 1], K, T_opt,              r_f, sigma, type)
    C1 <- bs_prix(S[t],     K, T_opt - 1/jours_an, r_f, sigma, type)
    out[t - 1] <- C1 / C0 - 1
  }
  out
}

sig_LVMH <- sd(rdt$LVMH)  * sqrt(jours_an)   # volatilite historique annualisee
sig_CAC  <- sd(rdt$CAC40) * sqrt(jours_an)

rdt$Call_LVMH <- rdt_option(prix$LVMH,  sig_LVMH, "call")
rdt$Put_CAC   <- rdt_option(prix$CAC40, sig_CAC,  "put")

# --- 3. Statistiques descriptives ------------------------------------
actifs <- c("TotalEnergies", "LVMH", "BNP", "AirLiquide", "Oblig_EUR",
            "Call_LVMH", "Put_CAC", "BTC", "ETH")

jb_test <- function(x) {             # test de normalite de Jarque-Bera
  n <- length(x); m <- mean(x); s <- sqrt(mean((x - m)^2))
  sk <- mean((x - m)^3) / s^3; ku <- mean((x - m)^4) / s^4
  jb <- n / 6 * (sk^2 + (ku - 3)^2 / 4)
  c(skew = sk, kurt = ku, JB = jb, p = 1 - pchisq(jb, 2))
}

desc <- t(sapply(c("CAC40", actifs), function(a) {
  x <- rdt[[a]]; j <- jb_test(x)
  c(Rdt_annuel   = mean(x) * jours_an,
    Vol_annuelle = sd(x) * sqrt(jours_an),
    Skewness     = j["skew"], Kurtosis = unname(j["kurt"]), JB_pvalue = unname(j["p"]))
}))
colnames(desc) <- c("Rdt_annuel", "Vol_annuelle", "Skewness", "Kurtosis", "JB_pvalue")

# --- 4. Beta des actifs : formule classique vs regression ------------
Rm   <- rdt$CAC40
varm <- var(Rm)

beta_tab <- t(sapply(actifs, function(a) {
  Ri  <- rdt[[a]]
  b_f <- cov(Ri, Rm) / varm                       # formule classique
  reg <- lm(Ri ~ Rm)                              # regression lineaire (MEDAF / modele de marche)
  s   <- summary(reg)
  b_r <- unname(coef(reg)[2])
  vol_tot  <- sd(Ri) * sqrt(jours_an)
  vol_syst <- abs(b_r) * sd(Rm) * sqrt(jours_an)   # volatilite "attendue" expliquee par le marche
  vol_spec <- sd(residuals(reg)) * sqrt(jours_an)
  c(Beta_formule   = b_f,
    Beta_regression= b_r,
    Ecart          = b_f - b_r,
    Alpha_jour     = unname(coef(reg)[1]),
    t_beta         = s$coefficients[2, 3],
    R2             = s$r.squared,
    Vol_totale     = vol_tot,
    Vol_systematique = vol_syst,
    Vol_specifique   = vol_spec,
    Part_risque_syst = s$r.squared)
}))

# Verification options : beta theorique = elasticite x beta du sous-jacent
#   beta_option = Delta * S / C * beta_sous-jacent   (Hull)
S_L <- tail(prix$LVMH, 1); S_C <- tail(prix$CAC40, 1)
elast_call <- bs_delta(S_L, S_L, T_opt, r_f, sig_LVMH, "call") * S_L /
              bs_prix (S_L, S_L, T_opt, r_f, sig_LVMH, "call")
elast_put  <- bs_delta(S_C, S_C, T_opt, r_f, sig_CAC, "put")  * S_C /
              bs_prix (S_C, S_C, T_opt, r_f, sig_CAC, "put")
beta_theo_options <- c(Call_LVMH = elast_call * beta_tab["LVMH", "Beta_regression"],
                       Put_CAC   = elast_put  * 1)

# --- 5. Configurations de portefeuille -------------------------------
#  A : 100 % actions                     (pas de diversification par classe d'actifs)
#  B : actions + obligations             (diversification classique 60/40)
#  C : B + call + put  = PORTEFEUILLE DE BASE du client (sans crypto)
#  D : C + 5 % crypto ; E : C + 10 % crypto ; F : C + 20 % crypto (pris sur la poche actions)
poids <- rbind(
  A = c(TotalEnergies=.25,  LVMH=.25,  BNP=.25,  AirLiquide=.25,  Oblig_EUR=0,  Call_LVMH=0,   Put_CAC=0,   BTC=0,    ETH=0),
  B = c(.15,  .15,  .15,  .15,  .40, 0,   0,   0,    0),
  C = c(.14,  .14,  .14,  .14,  .40, .02, .02, 0,    0),
  D = c(.1275,.1275,.1275,.1275,.40, .02, .02, .03,  .02),
  E = c(.115, .115, .115, .115, .40, .02, .02, .06,  .04),
  F = c(.09,  .09,  .09,  .09,  .40, .02, .02, .12,  .08))
colnames(poids) <- actifs
stopifnot(all(abs(rowSums(poids) - 1) < 1e-9))

R_actifs <- as.matrix(rdt[, actifs])
Sigma    <- cov(R_actifs)                      # matrice de variance-covariance journaliere
betas    <- beta_tab[, "Beta_regression"]

z95 <- qnorm(0.95); z99 <- qnorm(0.99)

res_ptf <- t(sapply(rownames(poids), function(p) {
  w   <- poids[p, ]
  Rp  <- as.vector(R_actifs %*% w)             # rendement quotidien du portefeuille (rebalance chaque jour)
  b_somme <- sum(w * betas)                    # beta = somme ponderee des betas
  b_form  <- cov(Rp, Rm) / varm                # formule classique sur le portefeuille
  b_reg   <- unname(coef(lm(Rp ~ Rm))[2])              # regression sur le portefeuille
  sig_j   <- sqrt(as.numeric(t(w) %*% Sigma %*% w))   # vol = racine(w' Sigma w)
  sig_naive <- sum(w * sqrt(diag(Sigma)))      # vol si correlation = 1 (aucune diversification)
  mu_j    <- mean(Rp)
  # VaR parametrique (loi normale) - perte en EUR
  VaR95_1  <- (z95 * sig_j - mu_j) * V0
  VaR99_1  <- (z99 * sig_j - mu_j) * V0
  VaR99_10 <- (z99 * sig_j * sqrt(10) - mu_j * 10) * V0
  # VaR historique (quantile empirique, aucune hypothese de loi)
  VaRh95_1 <- -quantile(Rp, 0.05) * V0
  VaRh99_1 <- -quantile(Rp, 0.01) * V0
  # VaR Cornish-Fisher (normale corrigee de l'asymetrie et des queues epaisses)
  j  <- jb_test(Rp); S <- j["skew"]; K <- j["kurt"] - 3
  zc <- -z99
  zcf <- zc + (zc^2 - 1) * S / 6 + (zc^3 - 3 * zc) * K / 24 - (2 * zc^3 - 5 * zc) * S^2 / 36
  VaRcf99_1 <- -(mu_j + zcf * sig_j) * V0
  c(Beta_somme_ponderee = b_somme, Beta_formule = b_form, Beta_regression = b_reg,
    Vol_annuelle = sig_j * sqrt(jours_an),
    Vol_sans_diversif = sig_naive * sqrt(jours_an),
    Gain_diversification = 1 - sig_j / sig_naive,
    Rdt_annuel = mu_j * jours_an,
    VaR95_1j = VaR95_1, VaR99_1j = VaR99_1, VaR99_10j = VaR99_10,
    VaRhist95_1j = unname(VaRh95_1), VaRhist99_1j = unname(VaRh99_1), VaR_CF99_1j = unname(VaRcf99_1),
    Kurtosis = unname(j["kurt"]), JB_pvalue = unname(j["p"]))
}))

# Backtesting simple de la VaR 99 % 1 jour (nombre de depassements, attendu = 1 %)
backtest <- t(sapply(rownames(poids), function(p) {
  Rp <- as.vector(R_actifs %*% poids[p, ])
  seuil_norm <- -(res_ptf[p, "VaR99_1j"] / V0)
  c(Depassements = sum(Rp < seuil_norm), Attendus = round(0.01 * length(Rp), 1),
    Taux = mean(Rp < seuil_norm))
}))

# Correlations (utile pour expliquer la diversification et l'effet crypto)
correl <- cor(cbind(CAC40 = Rm, R_actifs))

# Beta glissant des cryptos (fenetre 1 an) : stabilite du beta
roll_beta <- function(Ri, w = 252) sapply(w:length(Ri), function(t) {
  i <- (t - w + 1):t; cov(Ri[i], Rm[i]) / var(Rm[i]) })
rb_BTC <- roll_beta(rdt$BTC); rb_ETH <- roll_beta(rdt$ETH); rb_LVMH <- roll_beta(rdt$LVMH)


# --- 5 bis. Complements : precision du beta, Expected Shortfall, test de Kupiec ----
# Precision du beta (sorties de regression detaillees, annexe 5)
reg_tab <- t(sapply(c(actifs, rownames(poids)), function(a) {
  Ri <- if (a %in% actifs) rdt[[a]] else as.vector(R_actifs %*% poids[a, ])
  s  <- summary(lm(Ri ~ Rm)); cf <- s$coefficients
  tq <- qt(0.975, df = s$df[2])
  c(alpha = cf[1, 1], se_alpha = cf[1, 2], beta = cf[2, 1], se_beta = cf[2, 2],
    IC95_bas = cf[2, 1] - tq * cf[2, 2], IC95_haut = cf[2, 1] + tq * cf[2, 2],
    t_beta = cf[2, 3], p_beta = cf[2, 4], R2 = s$r.squared, F = unname(s$fstatistic[1]))
}))

# Expected Shortfall 99 % a 10 jours
#  - normale : ES = (phi(z)/(1-alpha) * sigma * sqrt(h) - mu * h) * V0
#  - historique : moyenne des pertes au-dela du quantile 1 %, puis regle sqrt(10)
es_tab <- t(sapply(rownames(poids), function(p) {
  Rp <- as.vector(R_actifs %*% poids[p, ]); s <- sd(Rp); m <- mean(Rp)
  q  <- quantile(Rp, 0.01)
  c(ES99_10j_normale    = (dnorm(z99) / 0.01 * s * sqrt(10) - m * 10) * V0,
    ES99_10j_historique = -mean(Rp[Rp <= q]) * sqrt(10) * V0)
}))

# Test de Kupiec (proportion de depassements de la VaR normale 99 % 1 jour)
kupiec <- t(sapply(rownames(poids), function(p) {
  Rp <- as.vector(R_actifs %*% poids[p, ]); n <- length(Rp)
  x  <- sum(Rp < -(res_ptf[p, "VaR99_1j"] / V0)); pi_hat <- x / n
  LR <- -2 * (log((1 - 0.01)^(n - x) * 0.01^x) - log((1 - pi_hat)^(n - x) * pi_hat^x))
  c(Depassements = x, Attendus = 0.01 * n, LR_Kupiec = LR, p_value = 1 - pchisq(LR, 1))
}))
# Dates des depassements du portefeuille A (regroupement des pertes)
RpA <- as.vector(R_actifs %*% poids["A", ])
dates_depassement_A <- dates[RpA < -(res_ptf["A", "VaR99_1j"] / V0)]

# --- 6. Sorties -----------------------------------------------------
options(width = 200)
cat("\n===== STATISTIQUES DESCRIPTIVES =====\n");      print(round(desc, 4))
cat("\n===== BETA DES ACTIFS =====\n");                print(round(beta_tab, 4))
cat("\n===== BETA THEORIQUE DES OPTIONS (elasticite) =====\n"); print(round(beta_theo_options, 2))
cat("\n===== PORTEFEUILLES =====\n");                  print(round(res_ptf, 4))
cat("\n===== BACKTEST VaR 99% 1j =====\n");            print(round(backtest, 4))
cat("\n===== CORRELATIONS =====\n");                   print(round(correl, 2))
cat("\n===== REGRESSIONS DETAILLEES =====\n");     print(round(reg_tab, 4))
cat("\n===== EXPECTED SHORTFALL 99% 10j =====\n");  print(round(es_tab, 0))
cat("\n===== TEST DE KUPIEC =====\n");              print(round(kupiec, 3))
cat("\nDepassements du portefeuille A :\n");        print(dates_depassement_A)

write.csv(round(desc, 6),     file.path(dossier, "1_stats_descriptives.csv"))
write.csv(round(beta_tab, 6), file.path(dossier, "2_beta_actifs.csv"))
write.csv(poids,              file.path(dossier, "3_poids_portefeuilles.csv"))
write.csv(round(res_ptf, 6),  file.path(dossier, "4_resultats_portefeuilles.csv"))
write.csv(round(backtest, 4), file.path(dossier, "5_backtest_VaR.csv"))
write.csv(round(correl, 4),   file.path(dossier, "6_correlations.csv"))
write.csv(round(reg_tab, 6),  file.path(dossier, "7_regressions_detaillees.csv"))
write.csv(round(es_tab, 0),   file.path(dossier, "8_expected_shortfall.csv"))
write.csv(round(kupiec, 4),   file.path(dossier, "9_kupiec.csv"))

# Graphiques
png(file.path(dossier, "g1_regressions_beta.png"), 1400, 900, res = 130)
par(mfrow = c(2, 3), mar = c(4, 4, 3, 1))
for (a in c("TotalEnergies", "LVMH", "BNP", "Oblig_EUR", "BTC", "ETH")) {
  plot(Rm, rdt[[a]], pch = 16, cex = .4, col = rgb(.2, .3, .6, .4),
       xlab = "Rendement CAC 40", ylab = paste("Rendement", a),
       main = sprintf("%s : bêta = %.2f", a, beta_tab[a, "Beta_regression"]))
  abline(lm(rdt[[a]] ~ Rm), col = "firebrick", lwd = 2); abline(h = 0, v = 0, col = "grey70")
}
dev.off()

png(file.path(dossier, "g2_beta_vs_vol.png"), 1200, 800, res = 130)
par(mar = c(4, 4, 3, 1))
sel <- c("TotalEnergies", "LVMH", "BNP", "AirLiquide", "Oblig_EUR", "BTC", "ETH")
plot(beta_tab[sel, "Beta_regression"], beta_tab[sel, "Vol_totale"] * 100, pch = 19, col = "navy",
     xlab = "Bêta (régression)", ylab = "Volatilité annuelle (%)",
     main = "Bêta vs volatilité totale : le bêta ne capte que le risque de marché",
     xlim = c(-0.1, 1.6), ylim = c(0, max(beta_tab[sel, "Vol_totale"]) * 110))
text(beta_tab[sel, "Beta_regression"], beta_tab[sel, "Vol_totale"] * 100, sel, pos = 4, cex = .8)
dev.off()

png(file.path(dossier, "g3_effet_crypto.png"), 1400, 700, res = 130)
par(mfrow = c(1, 3), mar = c(5, 4, 3, 1))
pc <- c("C", "D", "E", "F"); lab <- c("0 %", "5 %", "10 %", "20 %")
barplot(res_ptf[pc, "Beta_regression"], names.arg = lab, col = "steelblue",
        main = "Bêta du portefeuille", xlab = "Part crypto")
barplot(res_ptf[pc, "Vol_annuelle"] * 100, names.arg = lab, col = "darkorange",
        main = "Volatilité annuelle (%)", xlab = "Part crypto")
barplot(rbind(res_ptf[pc, "VaR99_1j"], res_ptf[pc, "VaRhist99_1j"]) / 1000, beside = TRUE,
        names.arg = lab, col = c("grey40", "firebrick"), main = "VaR 99 % 1 jour (kEUR)",
        xlab = "Part crypto", legend.text = c("Normale", "Historique"),
        args.legend = list(x = "topleft", bty = "n"))
dev.off()

png(file.path(dossier, "g4_beta_glissant.png"), 1400, 700, res = 130)
par(mar = c(4, 4, 3, 1))
dd <- dates[252:length(dates)]
plot(dd, rb_BTC, type = "l", col = "darkorange", lwd = 2, ylim = c(min(c(rb_BTC, rb_ETH, 0)), max(c(rb_LVMH)) + 0.35),
     xlab = "", ylab = "Bêta sur 1 an glissant", main = "Instabilité du bêta des crypto-actifs")
lines(dd, rb_ETH, col = "purple", lwd = 2); lines(dd, rb_LVMH, col = "navy", lwd = 2)
abline(h = c(0, 1), lty = 2, col = "grey50")
legend("top", c("BTC", "ETH", "LVMH"), col = c("darkorange", "purple", "navy"), lwd = 2, bty = "n", horiz = TRUE)
dev.off()

png(file.path(dossier, "g5_distribution.png"), 1400, 700, res = 130)
par(mfrow = c(1, 2), mar = c(4, 4, 3, 1))
for (p in c("C", "F")) {
  Rp <- as.vector(R_actifs %*% poids[p, ])
  hist(Rp, breaks = 80, freq = FALSE, col = "grey85", border = "white",
       main = paste("Portefeuille", p, "- rendements vs loi normale"), xlab = "Rendement journalier")
  curve(dnorm(x, mean(Rp), sd(Rp)), add = TRUE, col = "firebrick", lwd = 2)
  abline(v = quantile(Rp, .01), col = "navy", lty = 2)
}
dev.off()

cat("\nResultats enregistres dans :", normalizePath(dossier), "\n")
