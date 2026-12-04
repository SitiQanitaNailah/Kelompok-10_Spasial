# ============================================================
# ANALISIS SPASIAL TB BAYESIAN (REVISI SESUAI SARAN DOSEN)
# Level county AS, CDC AtlasPlus TB 2023 | R-INLA
#
# Perubahan utama terhadap syntax BYM2 + Poisson sebelumnya:
# Model utama: Negative Binomial ICAR
# Model pembanding: M0, IID, ICAR, BYM klasik,
# CAR + IID, BYM2, dan CAR proper
# Pemilihan NB ICAR didasarkan pada pertimbangan
# diagnostik CPO dan evaluasi model, bukan WAIC minimum.
# Perbaikan bug: CrI sigma/phi (kuantil diambil dengan inla.qmarginal),
#      RR_mean = posterior mean RR yang benar (inla.emarginal), dekomposisi
#      u/v hanya untuk model BYM (skalanya sama), PPC sesuai family.
# Semua hasil diagnostik disimpan ke file (tidak hanya dicetak).
#
# Data suppressed -> NA (sesuai instruksi dosen), TIDAK dianggap nol.
# Jalankan dari awal sampai akhir (Source). Waktu: puluhan menit.
# ============================================================

# ------------------------------------------------------------
# 0. PAKET, PENGATURAN, FOLDER
# ------------------------------------------------------------
# install.packages("INLA", repos = c(getOption("repos"),
#   INLA = "https://inla.r-inla-download.org/R/stable"), dep = TRUE)
suppressPackageStartupMessages({
  library(tidyverse)   # dplyr, tidyr, readr, ggplot2, stringr, tibble
  library(sf)
  library(spdep)
  library(INLA)
  library(patchwork)
})

set.seed(123)

# --- GANTI path sesuai komputer Anda ---
PATH_CSV <- "C:/Users/Asus/Downloads/data spasial epidem.csv"
PATH_SHP <- "C:/Users/Asus/Downloads/tl_2023_us_county/tl_2023_us_county.shp"

# --- Pengaturan analisis ---
U_SD      <- 0.5      # PC prior simpangan baku: P(sigma > U) = a
A_SD      <- 0.01
PHI_PAR   <- c(0.5, 0.5)   # PC prior phi (hanya BYM2): P(phi < 0.5) = 0.5
RETRY_CPO <- FALSE

FINAL_MODEL <- "ICAR"
FINAL_FAMILY <- "nbinomial"

N_SIM_PPC <- 200
REF_RATE_EXTERNAL <- 2.9 / 1e5   # rate nasional CDC 2023 (2,9/100.000), HANYA untuk
# menggeser skala RR di tabel (lihat Bagian 11)

dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)
dir.create("figures",        showWarnings = FALSE)
dir.create("tables",         showWarnings = FALSE)

# ------------------------------------------------------------
# 1. LOAD DATA MENTAH  (tidak diubah dari syntax awal)
# ------------------------------------------------------------
tb_raw <- readr::read_csv(
  PATH_CSV,
  col_types = readr::cols(
    .default = readr::col_guess(),
    FIPS = readr::col_character(),
    Cases = readr::col_character(),
    `Rate per 100000` = readr::col_character(),
    Population = readr::col_character()
  ),
  show_col_types = FALSE
)

cat("\n=== AUDIT STATUS DATA ===\n")

print(
  tb_raw %>%
    count(Cases, sort = TRUE) %>%
    head(15)
)
glimpse(tb_raw)

tb <- tb_raw %>%
  mutate(
    suppressed = Cases %in% "Data suppressed",
    Cases      = suppressWarnings(parse_number(as.character(Cases))),
    Rate_100k  = suppressWarnings(parse_number(as.character(`Rate per 100000`))),
    Population = suppressWarnings(parse_number(as.character(Population))),
    FIPS       = str_pad(as.character(FIPS), width = 5, pad = "0")
  )

cat("=== CEK DATA SUPPRESSED ===\n")
cat("Total baris       :", nrow(tb), "\n")
cat("Suppressed (teks) :", sum(tb$suppressed), "\n")
cat("Cases NA (total)  :", sum(is.na(tb$Cases)), "\n")
cat("Population NA     :", sum(is.na(tb$Population)), "\n\n")

# ------------------------------------------------------------
# 2. FILTER KATEGORI + AUDIT
# ------------------------------------------------------------
tb <- tb %>%
  filter(
    Indicator == "Tuberculosis",
    `Age Group` == "All age groups",
    `Race/Ethnicity` == "All races/ethnicities",
    Sex == "Both sexes",
    `Country of Birth` == "All countries of birth",
    Year == 2023
  )

n_dup <- sum(duplicated(tb$FIPS))
cat("FIPS duplikat sebelum distinct():", n_dup, "\n")
tb <- tb %>% distinct(FIPS, .keep_all = TRUE)
cat("n county setelah filter kategori:", nrow(tb), "\n\n")

# ------------------------------------------------------------
# 3. RATE REFERENSI, E_i, SMR
# ------------------------------------------------------------
# Rate referensi dihitung HANYA dari county valid (Cases dan Population ada).
# Konsekuensi: sum(E_i) county valid = sum(Cases) county valid, dan RR bernilai
# relatif terhadap rate ini (bukan rate nasional AS). Lihat Bagian 11.
tb_valid <- tb %>% filter(!is.na(Cases), !is.na(Population))
rate_national <- sum(tb_valid$Cases) / sum(tb_valid$Population)
cat("Rate referensi (subset valid):", round(rate_national * 1e5, 2), "per 100.000\n")

tb <- tb %>%
  mutate(
    E_i        = Population * rate_national,
    SMR        = Cases / E_i,
    Cases_inla = ifelse(is.na(Population), NA, Cases),
    E_i_inla   = ifelse(is.na(Population), 1, E_i)   # E=1 formalitas bila populasi NA
  )
stopifnot(!any(is.na(tb$E_i_inla)), all(tb$E_i_inla > 0))
cat("Cases yang menjadi NA di INLA:", sum(is.na(tb$Cases_inla)), "\n\n")

# ------------------------------------------------------------
# 4. JOIN SHAPEFILE, CRS, AUDIT GEOMETRI
# ------------------------------------------------------------
shp   <- st_read(PATH_SHP, quiet = TRUE)
tb_sf <- shp %>% inner_join(tb, by = c("GEOID" = "FIPS"))

cat("Baris tb:", nrow(tb), "| setelah join peta:", nrow(tb_sf), "\n")
anti_join(tb, st_drop_geometry(shp), by = c("FIPS" = "GEOID")) %>%
  select(FIPS, Geography) %>% print()

tb_sf <- st_transform(tb_sf, 5070)            # NAD83 / Conus Albers
stopifnot(all(st_is_valid(tb_sf)), !any(duplicated(tb_sf$GEOID)))

tb_sf$idx_area <- seq_len(nrow(tb_sf))        # JANGAN diurutkan ulang setelah ini
tb_sf$idx_iid  <- tb_sf$idx_area              # salinan indeks untuk suku IID terpisah
n_area <- nrow(tb_sf)

tb_peta_filter <- function(x) x %>% filter(!STATEFP %in% c("02", "15", "60", "66", "69", "72", "78"))

audit_log <- tibble(
  item  = c("baris awal", "suppressed (teks)", "Population NA", "FIPS duplikat",
            "n county analisis", "rate referensi per 100k"),
  nilai = c(nrow(tb_raw), sum(tb$suppressed), sum(is.na(tb$Population)), n_dup,
            n_area, round(rate_national * 1e5, 3))
)
write_csv(audit_log, "tables/audit_log.csv")

# ------------------------------------------------------------
# 5. EDA SPASIAL + DETEKSI OVERDISPERSI
# ------------------------------------------------------------
valid <- !is.na(tb_sf$Cases_inla)
cat("\n=== EDA ===\n")
cat("n county valid                 :", sum(valid), "\n")
cat("Minimum Cases (valid)          :", min(tb_sf$Cases_inla[valid]), "(harus >= 5 bila suppression <5)\n")
cat("Var / Mean Cases (valid)       :", round(var(tb_sf$Cases_inla[valid]) / mean(tb_sf$Cases_inla[valid]), 2), "\n")
# Dispersi relatif terhadap E_i (lebih tepat daripada var/mean mentah):
disp_raw <- sum(((tb_sf$Cases_inla - tb_sf$E_i)^2 / tb_sf$E_i)[valid]) / (sum(valid) - 1)
cat("Sum (O-E)^2/E / (n-1) (>>1 = overdispersi): ", round(disp_raw, 2), "\n")

nb <- poly2nb(tb_sf, queen = TRUE)
cat("County tanpa tetangga:", sum(card(nb) == 0), "| sub-graph:", n.comp.nb(nb)$nc, "\n")

nb_v <- subset(nb, valid)
lw_v <- nb2listw(nb_v, style = "W", zero.policy = TRUE)
moran_smr <- moran.test(tb_sf$SMR[valid], lw_v, zero.policy = TRUE)
print(moran_smr)
write_csv(tibble(statistic = unname(moran_smr$estimate[1]),
                 expectation = unname(moran_smr$estimate[2]),
                 variance = unname(moran_smr$estimate[3]),
                 p_value = moran_smr$p.value), "tables/moran_smr.csv")

funnel_df <- tibble(E_i = exp(seq(log(min(tb_sf$E_i[valid])), log(max(tb_sf$E_i[valid])), length.out = 100))) %>%
  mutate(lo = pmax(0, 1 - 1.96 / sqrt(E_i)), hi = 1 + 1.96 / sqrt(E_i))
p_funnel <- ggplot(tb_sf %>% st_drop_geometry() %>% filter(valid), aes(E_i, SMR)) +
  geom_point(alpha = 0.5) + geom_hline(yintercept = 1, linetype = "dashed", color = "grey30") +
  geom_line(data = funnel_df, aes(E_i, lo), inherit.aes = FALSE, color = "red") +
  geom_line(data = funnel_df, aes(E_i, hi), inherit.aes = FALSE, color = "red") +
  scale_x_log10() + labs(x = "Expected count (E_i, skala log)", y = "SMR", title = "Funnel plot SMR mentah") +
  theme_minimal()
ggsave("figures/funnel_smr.png", p_funnel, width = 7, height = 5, dpi = 300)

map_theme <- theme_minimal() + theme(axis.text = element_blank(), axis.title = element_blank())
pal <- c("#FCFDBF", "#FE9F6D", "#DE4968", "#8C2981", "#000004")
tb_peta <- tb_peta_filter(tb_sf)
mk_map <- function(d, v, ttl, lab) ggplot(d) + geom_sf(aes(fill = .data[[v]]), color = "grey60", linewidth = 0.05) +
  scale_fill_gradientn(colors = pal, trans = "log1p", na.value = "grey90") + labs(title = ttl, fill = lab) + map_theme
p_eda <- mk_map(tb_peta, "Cases_inla", "Observed (O_i)", "Kasus") +
  mk_map(tb_peta, "E_i", "Expected (E_i)", "E_i") +
  mk_map(tb_peta, "SMR", "SMR mentah (abu-abu = suppressed/tanpa data)", "SMR")
ggsave("figures/eda_obs_exp_smr_.png", p_eda, width = 16, height = 5, dpi = 300)

# ------------------------------------------------------------
# 6. GRAPH UNTUK INLA (queen utama; rook dan kNN untuk sensitivitas)
# ------------------------------------------------------------
make_graph <- function(nb_obj, prefix = "adj") {
  f <- paste0(tempfile(pattern = prefix), ".graph")
  spdep::nb2INLA(file = f, nb = nb_obj)
  stopifnot(file.exists(f))
  INLA::inla.read.graph(f)
}
g       <- make_graph(nb, "queen");                       stopifnot(g$n == n_area)
nb_rook <- poly2nb(tb_sf, queen = FALSE);                 g_rook <- make_graph(nb_rook, "rook")
cent    <- st_coordinates(st_centroid(st_geometry(tb_sf)))
nb_knn  <- knn2nb(knearneigh(cent, k = 5), sym = TRUE);   g_knn  <- make_graph(nb_knn, "knn")

graph_info <- tibble(
  graph    = c("queen", "rook", "knn5"),
  isolat   = c(sum(card(nb) == 0), sum(card(nb_rook) == 0), sum(card(nb_knn) == 0)),
  komponen = c(g$cc$n, g_rook$cc$n, g_knn$cc$n),
  mean_nbr = c(mean(card(nb)), mean(card(nb_rook)), mean(card(nb_knn)))
)
print(graph_info)
write_csv(graph_info, "tables/graph_info.csv")

dat2 <- tb_sf %>% st_drop_geometry()           # urutan baris = urutan node graph
stopifnot(nrow(dat2) == g$n, all(dat2$idx_area == seq_len(g$n)))

# ------------------------------------------------------------
# 7. FUNGSI MODEL: formula, fitting, ringkasan diagnostik
# ------------------------------------------------------------
# Model (semuanya dengan intersep):
#   M0      : intersep saja
#   IID     : efek acak IID saja
#   ICAR    : CAR intrinsik (besag, terskala) saja
#   BYM     : bym = ICAR terskala + IID, DUA presisi terpisah (BYM "biasa")
#   CAR_IID : besag + iid sebagai dua suku f() terpisah (setara BYM; untuk cek)
#   BYM2    : parameterisasi BYM2 (pembanding saja)
#   CARprop : CAR proper (besagproper2), opsional
make_formula <- function(model, graph, U = U_SD, a = A_SD, phi_par = PHI_PAR) {
  hp  <- list(prec = list(prior = "pc.prec", param = c(U, a)))
  hp2 <- list(theta1 = list(prior = "pc.prec", param = c(U, a)),    # presisi IID
              theta2 = list(prior = "pc.prec", param = c(U, a)))    # presisi spasial
  hpb2 <- list(prec = list(prior = "pc.prec", param = c(U, a)),
               phi  = list(prior = "pc", param = phi_par))
  switch(model,
         M0      = Cases_inla ~ 1,
         IID     = Cases_inla ~ 1 + f(idx_area, model = "iid", hyper = hp),
         ICAR    = Cases_inla ~ 1 + f(idx_area, model = "besag", graph = graph,
                                      scale.model = TRUE, constr = TRUE, hyper = hp),
         BYM     = Cases_inla ~ 1 + f(idx_area, model = "bym", graph = graph,
                                      scale.model = TRUE, constr = TRUE, hyper = hp2),
         CAR_IID = Cases_inla ~ 1 + f(idx_area, model = "besag", graph = graph,
                                      scale.model = TRUE, constr = TRUE, hyper = hp) +
           f(idx_iid, model = "iid", hyper = hp),
         BYM2    = Cases_inla ~ 1 + f(idx_area, model = "bym2", graph = graph,
                                      scale.model = TRUE, constr = TRUE, hyper = hpb2),
         CARprop = Cases_inla ~ 1 + f(idx_area, model = "besagproper2", graph = graph),
         stop("model tidak dikenal: ", model)
  )
}

lcpo_fun <- function(res, ok = NULL) {
  cp <- res$cpo$cpo
  if (!is.null(ok)) cp[!ok] <- NA
  -mean(log(cp), na.rm = TRUE)
}

# Satu kali fitting. config/marginals hanya TRUE untuk model final.
fit_one <- function(model, family, data = dat2, graph = g, U = U_SD, a = A_SD,
                    phi_par = PHI_PAR, size_prior = NULL, final = FALSE, cinla = NULL) {
  args <- list(
    formula = make_formula(model, graph, U, a, phi_par),
    family  = family, data = data, E = data$E_i_inla,
    control.predictor = list(compute = TRUE),
    control.compute   = list(dic = TRUE, waic = TRUE, cpo = TRUE,
                             config = final, return.marginals.predictor = TRUE)
  )
  if (!is.null(size_prior) && family == "nbinomial")
    args$control.family <- list(hyper = list(theta = size_prior))
  if (!is.null(cinla)) args$control.inla <- cinla
  do.call(inla, args)
}

# Ringkasan diagnostik satu model (satu baris tabel)
diag_row <- function(res, model, family, note = "") {
  fail    <- res$cpo$failure[valid]
  ok_all <- rep(FALSE, n_area)
  idx_obs <- which(valid)
  ok_all[idx_obs] <-
    is.finite(res$cpo$cpo[idx_obs]) &
    res$cpo$cpo[idx_obs] > 0 &
    !is.na(res$cpo$failure[idx_obs]) &
    res$cpo$failure[idx_obs] == 0
  size_hat <- if (family == "nbinomial") {
    i <- grep("^size", rownames(res$summary.hyperpar)); if (length(i)) res$summary.hyperpar[i[1], "mean"] else NA_real_
  } else NA_real_
  tibble(
    model = model, family = family,
    mode_status = res$mode$mode.status,
    n_obs = sum(valid),
    n_cpo_fail = sum(fail > 0, na.rm = TRUE),          # >0 = spesifikasi/perhitungan CPO bermasalah
    DIC = res$dic$dic, WAIC = res$waic$waic,
    pD = res$dic$p.eff, pWAIC = res$waic$p.eff,
    LCPO_all = lcpo_fun(res), LCPO_ok = lcpo_fun(res, ok_all),
    size_nb = size_hat, note = note
  )
}

# Fit + (opsional) perbaikan CPO failure dengan strategi laplace + grid
fit_robust <- function(model, family, ...) {
  t0  <- Sys.time()
  res <- tryCatch(fit_one(model, family, ...), error = function(e) { message("GAGAL: ", model, "/", family, ": ", conditionMessage(e)); NULL })
  if (is.null(res)) return(NULL)
  note <- "default"
  nf   <- sum(res$cpo$failure[valid] > 0, na.rm = TRUE)
  if (RETRY_CPO && nf > 0) {
    message(sprintf("  %s/%s: %d CPO failure -> refit strategy=laplace, int.strategy=grid", model, family, nf))
    res2 <- tryCatch(fit_one(model, family, cinla = list(strategy = "laplace", int.strategy = "grid"), ...),
                     error = function(e) NULL)
    if (!is.null(res2)) {
      nf2 <- sum(res2$cpo$failure[valid] > 0, na.rm = TRUE)
      if (nf2 < nf) { res <- res2; note <- sprintf("laplace+grid (failure %d -> %d)", nf, nf2) }
      else note <- sprintf("laplace+grid tidak membantu (%d -> %d)", nf, nf2)
    }
  }
  attr(res, "diag") <- diag_row(res, model, family, note)
  attr(res, "secs") <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  res
}

# ------------------------------------------------------------
# 8. FITTING SEMUA KANDIDAT: Poisson dan Negative Binomial
# ------------------------------------------------------------
models   <- c("M0", "IID", "ICAR", "BYM", "CAR_IID", "BYM2", "CARprop")
families <- c("poisson", "nbinomial")

fits <- list()
for (fam in families) for (m in models) {
  key <- paste(m, fam, sep = "|")
  cat("\n>>> Fitting", key, "\n")
  fits[[key]] <- fit_robust(m, fam)
}
fits <- fits[!vapply(fits, is.null, logical(1))]

comp <- bind_rows(lapply(fits, attr, "diag")) %>%
  mutate(dWAIC = WAIC - min(WAIC), dDIC = DIC - min(DIC)) %>%
  arrange(WAIC)
print(as.data.frame(comp), digits = 5)
write_csv(comp, "tables/model_comparison_full.csv")
saveRDS(comp, "data/processed/model_comparison_full.rds")

# ------------------------------------------------------------
# 9. ATURAN PEMILIHAN MODEL FINAL
# ------------------------------------------------------------
# (a) mode.status == 0  (b) CPO failure == 0  (c) WAIC terkecil; DIC dan
# LCPO_ok dilihat sebagai pendukung. Intersep-saja (M0) tidak dipilih.
cand <- comp %>% filter(mode_status == 0, model != "M0")
cand0 <- cand %>% filter(n_cpo_fail == 0)
if (nrow(cand0) == 0) {
  warning("Tidak ada model dengan CPO failure = 0. Memilih WAIC terkecil dengan failure paling sedikit; ",
          "laporkan sebagai keterbatasan dan periksa PIT/PPC.")
  cand0 <- cand %>% filter(n_cpo_fail == min(n_cpo_fail))
}
best <- cand0 %>% arrange(WAIC) %>% slice(1)
if (FINAL_MODEL  == "auto") FINAL_MODEL  <- best$model
if (FINAL_FAMILY == "auto") FINAL_FAMILY <- best$family
cat("\n>>> MODEL FINAL:", FINAL_MODEL, "|", FINAL_FAMILY, "\n")
write_csv(tibble(model = FINAL_MODEL, family = FINAL_FAMILY, dipilih_oleh = ifelse(identical(best$model, FINAL_MODEL), "aturan otomatis", "manual")),
          "tables/model_final.csv")

# Fit ulang model final dengan config = TRUE (untuk sampling PPC)
res_f <- fit_one(FINAL_MODEL, FINAL_FAMILY, final = TRUE)
res_f$cpo$failure_obs <- res_f$cpo$failure
cat("Final: mode.status =", res_f$mode$mode.status, "| CPO failure =",
    sum(res_f$cpo$failure[valid] > 0, na.rm = TRUE), "\n")

# ------------------------------------------------------------
# 10. PARAMETER POSTERIOR (Tabel 2, versi benar) + PRIOR vs POSTERIOR
# ------------------------------------------------------------
marg_sum <- function(m) {   # kuantil lewat inla.qmarginal (bukan inla.zmarginal$quant2.5 -> NULL)
  q  <- inla.qmarginal(c(0.025, 0.5, 0.975), m)
  e1 <- inla.emarginal(function(x) x, m); e2 <- inla.emarginal(function(x) x^2, m)
  tibble(mean = e1, sd = sqrt(e2 - e1^2), q025 = q[1], q50 = q[2], q975 = q[3])
}

fx  <- res_f$marginals.fixed[["(Intercept)"]]
par_tab <- bind_rows(
  bind_cols(parameter = "alpha (intersep, skala log)", marg_sum(fx)),
  bind_cols(parameter = "exp(alpha)", marg_sum(inla.tmarginal(exp, fx)))
)
for (nm in names(res_f$marginals.hyperpar)) {
  m <- res_f$marginals.hyperpar[[nm]]
  if (grepl("^Precision", nm)) {
    par_tab <- bind_rows(par_tab, bind_cols(parameter = sub("^Precision", "SD", nm),
                                            marg_sum(inla.tmarginal(function(x) 1 / sqrt(x), m))))
  } else if (grepl("^size", nm)) {
    par_tab <- bind_rows(par_tab,
                         bind_cols(parameter = nm, marg_sum(m)),
                         bind_cols(parameter = "overdispersi NB = 1/size", marg_sum(inla.tmarginal(function(x) 1 / x, m))))
  } else {
    par_tab <- bind_rows(par_tab, bind_cols(parameter = nm, marg_sum(m)))
  }
}
# Proporsi variasi spasial untuk BYM / CAR_IID (pendekatan: presisi terskala)
# Proporsi variasi spasial hanya untuk BYM dan CAR_IID
if (FINAL_MODEL %in% c("BYM", "CAR_IID")) {
  
  prop_spatial <- tryCatch({
    
    hs <- inla.hyperpar.sample(
      10000,
      res_f,
      intern = FALSE
    )
    
    cn <- colnames(hs)
    
    tau_u <- hs[, grep(
      "spatial component|^Precision for idx_area$",
      cn
    )[1]]
    
    tau_v <- hs[, grep(
      "iid component|idx_iid",
      cn
    )[1]]
    
    fr <- (1 / tau_u) /
      ((1 / tau_u) + (1 / tau_v))
    
    tibble(
      parameter = "Proporsi variasi spasial",
      mean = mean(fr),
      sd = sd(fr),
      q025 = unname(quantile(fr, 0.025)),
      q50 = median(fr),
      q975 = unname(quantile(fr, 0.975))
    )
    
  }, error = function(e) NULL)
  
  if (!is.null(prop_spatial)) {
    par_tab <- bind_rows(par_tab, prop_spatial)
  }
}
print(as.data.frame(par_tab), digits = 4)
write_csv(par_tab, "tables/tabel2_parameter_final.csv")

# ------------------------------------------------------------
# PRIOR VS POSTERIOR SD ICAR
# ------------------------------------------------------------

prec_name <- grep(
  "^Precision for idx_area",
  names(res_f$marginals.hyperpar),
  value = TRUE
)

stopifnot(length(prec_name) == 1)

prec_m <- res_f$marginals.hyperpar[[prec_name]]

# Periksa domain presisi
stopifnot(
  all(is.finite(prec_m)),
  all(prec_m[, 1] > 0)
)

sigma_m <- INLA::inla.tmarginal(
  function(tau) 1 / sqrt(tau),
  prec_m
)

# PC prior sigma ~ Eksponensial
lambda <- -log(A_SD) / U_SD

sigma_grid <- seq(
  0.001,
  max(sigma_m[, 1]),
  length.out = 400
)

prior_df <- tibble(
  sigma = sigma_grid,
  density = dexp(sigma_grid, rate = lambda),
  distribusi = "Prior"
)

posterior_df <- tibble(
  sigma = sigma_m[, 1],
  density = sigma_m[, 2],
  distribusi = "Posterior"
) %>%
  filter(
    is.finite(sigma),
    is.finite(density),
    sigma > 0,
    density >= 0
  )

p_prior_post <- ggplot(
  bind_rows(prior_df, posterior_df),
  aes(x = sigma, y = density,
      linetype = distribusi)
) +
  geom_line(linewidth = 0.8) +
  labs(
    title = "Prior vs Posterior SD ICAR",
    x = "Simpangan baku spasial",
    y = "Density",
    linetype = NULL
  ) +
  theme_minimal()

print(p_prior_post)

ggsave(
  "figures/prior_posterior_icar_final.png",
  p_prior_post,
  width = 8,
  height = 5,
  dpi = 300
)

# ------------------------------------------------------------
# 11. RELATIVE RISK, KETIDAKPASTIAN, EXCEEDANCE, EFEK ACAK
# ------------------------------------------------------------
lp <- res_f$summary.linear.predictor
dat2 <- dat2 %>% mutate(
  eta_mean   = lp$mean,
  RR_exp_eta = exp(eta_mean),   # exp(E[eta]): BUKAN posterior mean RR
  RR_mean    = sapply(res_f$marginals.linear.predictor, function(m) inla.emarginal(exp, m)),  # E[exp(eta)] benar
  RR_med     = exp(lp$`0.5quant`),
  RR_lo      = exp(lp$`0.025quant`),
  RR_hi      = exp(lp$`0.975quant`),
  RR_width   = RR_hi - RR_lo,
  P_exc      = sapply(res_f$marginals.linear.predictor, function(m) 1 - inla.pmarginal(0, m)),  # P(RR>1)=P(eta>0)
  # Skala RR terhadap rate nasional CDC (hanya pergeseran konstanta: intersep bebas).
  RR_vs_ext  = RR_mean * rate_national / REF_RATE_EXTERNAL
)
dat2 <- dat2 %>% mutate(
  P_exc_ext = sapply(seq_len(n_area), function(i)
    1 - inla.pmarginal(log(REF_RATE_EXTERNAL / rate_national), res_f$marginals.linear.predictor[[i]]))
)

# Efek acak: model BYM -> 2n baris: 1..n = u+v (log-RR), (n+1)..2n = u (log-RR) => v = (u+v) - u VALID.
# BYM2 -> u* berskala unit, selisih TIDAK bermakna (dibiarkan NA).
if (FINAL_MODEL == "BYM") {
  re <- res_f$summary.random$idx_area
  dat2$uv_total  <- re$mean[1:n_area]
  dat2$u_struct  <- re$mean[(n_area + 1):(2 * n_area)]
  dat2$v_unstruc <- dat2$uv_total - dat2$u_struct
} else if (FINAL_MODEL == "CAR_IID") {
  dat2$u_struct  <- res_f$summary.random$idx_area$mean
  dat2$v_unstruc <- res_f$summary.random$idx_iid$mean
  dat2$uv_total  <- dat2$u_struct + dat2$v_unstruc
} else if (FINAL_MODEL %in% c("ICAR", "CARprop")) {
  dat2$u_struct <- res_f$summary.random$idx_area$mean; dat2$v_unstruc <- NA_real_; dat2$uv_total <- dat2$u_struct
} else if (FINAL_MODEL == "IID") {
  dat2$v_unstruc <- res_f$summary.random$idx_area$mean; dat2$u_struct <- NA_real_; dat2$uv_total <- dat2$v_unstruc
} else {
  dat2$uv_total <- res_f$summary.random$idx_area$mean[1:n_area]; dat2$u_struct <- NA_real_; dat2$v_unstruc <- NA_real_
}

tb_res <- tb_sf %>% select(idx_area, geometry) %>%
  left_join(dat2 %>% select(idx_area, RR_mean, RR_exp_eta, RR_lo, RR_hi, RR_width, P_exc, uv_total, u_struct, v_unstruc, suppressed),
            by = "idx_area")
tb_res_peta <- tb_peta_filter(tb_res %>% left_join(tb_sf %>% st_drop_geometry() %>% select(idx_area, STATEFP), by = "idx_area"))

ttl_rr <- paste0("Posterior mean RR (", FINAL_MODEL, ", ", FINAL_FAMILY, ")")

# Peta 1: Rata-rata posterior RR
p_rr <- ggplot(tb_res_peta) +
  geom_sf(aes(fill = RR_mean), color = "grey60", linewidth = 0.05) +
  scale_fill_gradientn(
    colors = pal,
    trans = "log1p",
    na.value = "grey90"
  ) +
  labs(title = ttl_rr, fill = "RR") +
  map_theme

# Peta 2: Lebar interval kredibel 95%
p_unc <- ggplot(tb_res_peta) +
  geom_sf(aes(fill = RR_width), color = "grey60", linewidth = 0.05) +
  scale_fill_gradientn(
    colors = pal,
    trans = "log1p",
    na.value = "grey90"
  ) +
  labs(title = "Lebar CrI 95% RR", fill = "Lebar") +
  map_theme

# Peta 3: Probabilitas exceedance
p_exc <- ggplot(tb_res_peta) +
  geom_sf(aes(fill = P_exc), color = "grey60", linewidth = 0.05) +
  scale_fill_gradientn(
    colors = pal,
    limits = c(0, 1),
    na.value = "grey90"
  ) +
  labs(title = "Exceedance P(RR > 1)", fill = "Prob") +
  map_theme

# Simpan ketiga peta
ggsave(
  "figures/map_rr_uncertainty_exceedance_final.png",
  p_rr + p_unc + p_exc,
  width = 16,
  height = 5,
  dpi = 300
)

ggsave("figures/map_rr_uncertainty_exceedance_final.png", p_rr + p_unc + p_exc, width = 16, height = 5, dpi = 300)

if (FINAL_MODEL %in% c("BYM", "CAR_IID")) {
  p_re <- ggplot(tb_res_peta) + geom_sf(aes(fill = u_struct), color = "grey60", linewidth = 0.05) +
    scale_fill_viridis_c(option = "E") + labs(title = "Komponen spasial terstruktur u (log-RR)", fill = "u") + map_theme +
    ggplot(tb_res_peta) + geom_sf(aes(fill = v_unstruc), color = "grey60", linewidth = 0.05) +
    scale_fill_viridis_c(option = "E") + labs(title = "Komponen tak-terstruktur v (log-RR)", fill = "v") + map_theme
  ggsave("figures/map_random_effects_final.png", p_re, width = 12, height = 5, dpi = 300)
}

# ------------------------------------------------------------
# PETA EFEK SPASIAL ICAR
# ------------------------------------------------------------

if (FINAL_MODEL == "ICAR") {
  # Menentukan batas warna berdasarkan persentil 98%
  lim_eff <- as.numeric(
    quantile(abs(tb_res_peta$u_struct), 0.98, na.rm = TRUE)
  )
  p_icar <- ggplot(tb_res_peta) +
    geom_sf(
      aes(fill = u_struct),
      color = "grey60",
      linewidth = 0.05
    ) +
    scale_fill_gradient2(
      low = "#2166AC",
      mid = "#F7F7F7",
      high = "#B2182B",
      midpoint = 0,
      limits = c(-lim_eff, lim_eff),
      oob = scales::squish,
      na.value = "grey85",
      name = "Efek log-RR"
    ) +
    labs(
      title = "Efek Spasial ICAR",
      subtitle = "Model Negative Binomial ICAR",
      fill = "Efek log-RR"
    ) +
    map_theme
  
  print(p_icar)
  
  ggsave(
    "figures/map_efek_spasial_icar.png",
    p_icar,
    width = 9,
    height = 6,
    dpi = 300
  )
}

# ------------------------------------------------------------
# PETA STATUS KETERSEDIAAN DATA
# ------------------------------------------------------------

p_status <- ggplot(
  tb_sf %>%
    mutate(
      status_kasus = case_when(
        suppressed ~ "Suppressed",
        is.na(Cases_inla) ~ "Data tidak tersedia",
        TRUE ~ "Kasus teramati"
      )
    ) %>%
    tb_peta_filter()
) +
  geom_sf(
    aes(fill = status_kasus),
    color = "grey70",
    linewidth = 0.05
  ) +
  labs(
    title = "Status Ketersediaan Data Kasus TB",
    fill = "Status data"
  ) +
  map_theme

ggsave(
  "figures/map_status_kasus.png",
  p_status,
  width = 9,
  height = 6,
  dpi = 300
)

p_shrink <- ggplot(dat2 %>% filter(valid), aes(SMR, RR_mean)) + geom_point(alpha = 0.5) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey30") +
  labs(x = "SMR mentah", y = "Posterior mean RR", title = "Shrinkage: SMR mentah vs RR model final") + theme_minimal()
ggsave("figures/shrinkage_final.png", p_shrink, width = 6, height = 5, dpi = 300)

top_exc <- dat2 %>% arrange(desc(P_exc), desc(RR_mean)) %>%
  select(Geography, Cases, E_i, SMR, RR_mean, RR_lo, RR_hi, P_exc, suppressed) %>% head(15)
print(top_exc)
write_csv(top_exc, "tables/top15_exceedance_final.csv")

# ------------------------------------------------------------
# 12. DIAGNOSTIK MODEL FINAL
# ------------------------------------------------------------
# 12a. Status, CPO failure, PIT
fail_obs <- res_f$cpo$failure[valid]
inla_status <- tibble(model = FINAL_MODEL, family = FINAL_FAMILY,
                      mode_status = res_f$mode$mode.status, n_cpo_failure = sum(fail_obs > 0, na.rm = TRUE),
                      n_cpo = sum(valid))
print(inla_status); write_csv(inla_status, "tables/inla_status.csv")

pit_df <- tibble(GEOID = dat2$GEOID[valid], pit = res_f$cpo$pit[valid], failure = fail_obs)
write_csv(pit_df, "tables/pit_final.csv")
p_pit <- ggplot(pit_df %>% filter(failure == 0), aes(pit)) + geom_histogram(bins = 20, boundary = 0) +
  geom_hline(yintercept = nrow(filter(pit_df, failure == 0)) / 20, linetype = "dashed") +
  labs(title = "Histogram PIT (observasi dengan CPO failure = 0)", subtitle = "Garis putus-putus = harapan jika seragam", x = "PIT") +
  theme_minimal()
ggsave("figures/pit_final.png", p_pit, width = 6, height = 4, dpi = 300)

# Daftar county dengan CPO failure (pencilan yang sering menjadi penyebab)
cpo_fail_tab <- dat2 %>% filter(valid) %>% mutate(cpo_failure = fail_obs, cpo = res_f$cpo$cpo[valid]) %>%
  filter(cpo_failure > 0) %>% select(Geography, Cases, E_i, SMR, RR_mean, cpo, cpo_failure)
print(cpo_fail_tab); write_csv(cpo_fail_tab, "tables/cpo_failure_counties.csv")

# 12b. Residual Pearson sesuai family: Var = mu (Poisson) atau mu + mu^2/size (NB)
size_hat <- diag_row(res_f, FINAL_MODEL, FINAL_FAMILY)$size_nb
dat2$mu_hat <- dat2$E_i_inla * dat2$RR_exp_eta     # plug-in, E[y] = E*exp(eta)
var_hat <- if (FINAL_FAMILY == "nbinomial") dat2$mu_hat + dat2$mu_hat^2 / size_hat else dat2$mu_hat
dat2$res_pear <- (dat2$Cases_inla - dat2$mu_hat) / sqrt(var_hat)
cat("Rata-rata kuadrat residual Pearson:", round(mean(dat2$res_pear[valid]^2), 3),
    "| |r|>2:", round(mean(abs(dat2$res_pear[valid]) > 2), 3), "\n")

moran_res <- moran.test(dat2$res_pear[valid], lw_v, zero.policy = TRUE)
print(moran_res)
write_csv(tibble(statistic = unname(moran_res$estimate[1]), expectation = unname(moran_res$estimate[2]),
                 variance = unname(moran_res$estimate[3]), p_value = moran_res$p.value), "tables/moran_residual.csv")
# ------------------------------------------------------------
# MORAN'S I RESIDUAL DUA ARAH
# ------------------------------------------------------------

moran_res_two <- spdep::moran.test(
  dat2$res_pear[valid],
  lw_v,
  alternative = "two.sided",
  zero.policy = TRUE
)

print(moran_res_two)

moran_res_less <- spdep::moran.test(
  dat2$res_pear[valid],
  lw_v,
  alternative = "less",
  zero.policy = TRUE
)

print(moran_res_less)

tabel_moran <- tibble(
  Jenis = c(
    "Residual satu arah positif",
    "Residual dua arah",
    "Residual satu arah negatif"
  ),
  Moran_I = c(
    unname(moran_res$estimate[1]),
    unname(moran_res_two$estimate[1]),
    unname(moran_res_less$estimate[1])
  ),
  p_value = c(
    moran_res$p.value,
    moran_res_two$p.value,
    moran_res_less$p.value
  )
)

print(tabel_moran)

write_csv(
  tabel_moran,
  "tables/moran_residual_lengkap.csv"
)

# 12c. Posterior predictive check sesuai family (county valid)
# Catatan: county valid hanya yang hitungannya >= 5 (terpotong), sehingga proporsi nol/ <5
# TIDAK informatif untuk menilai model; dipakai mean, varians, maksimum, kuantil 90%.
post_draws <- tryCatch(
  inla.posterior.sample(N_SIM_PPC, res_f, selection = list(Predictor = 1:n_area)),
  error = function(e) inla.posterior.sample(N_SIM_PPC, res_f))
eta_mat <- sapply(post_draws, function(s) {
  lat <- s$latent
  if (nrow(lat) == n_area) lat[, 1] else lat[grep("^Predictor", rownames(lat)), 1]
})
stopifnot(nrow(eta_mat) == n_area)
mu_mat <- dat2$E_i_inla * exp(eta_mat)
if (FINAL_FAMILY == "nbinomial") {
  size_draw <- sapply(post_draws, function(s) s$hyperpar[grep("^size", names(s$hyperpar))][1])
  y_rep <- sapply(seq_len(N_SIM_PPC), function(j) rnbinom(n_area, size = size_draw[j], mu = mu_mat[, j]))
} else {
  y_rep <- matrix(rpois(length(mu_mat), lambda = mu_mat), nrow = n_area)
}
y_obs <- dat2$Cases_inla[valid]
st_fun <- function(y) c(mean = mean(y), varians = var(y), maks = max(y), kuantil90 = unname(quantile(y, 0.9)))
rep_st <- t(apply(y_rep[valid, ], 2, st_fun)); obs_st <- st_fun(y_obs)
ppc_tab <- tibble(statistik = names(obs_st), observed = unname(obs_st),
                  rep_mean = colMeans(rep_st),
                  ppp = sapply(names(obs_st), function(k) mean(rep_st[, k] >= obs_st[k])))   # mendekati 0/1 = kurang cocok
print(ppc_tab); write_csv(ppc_tab, "tables/ppc_final.csv")

# 12d. Perbandingan RR antar-model kandidat (stabilitas)
rr_cmp <- sapply(fits, function(r) exp(r$summary.linear.predictor$mean))
write_csv(as_tibble(rr_cmp) %>% mutate(GEOID = dat2$GEOID, .before = 1), "tables/rr_expeta_semua_model.csv")

# ------------------------------------------------------------
# GRAFIK CPO FAILURE ANTARMODEL
# ------------------------------------------------------------

cpo_plot_data <- comp %>%
  mutate(
    persentase_failure =
      100 * n_cpo_fail / n_obs,
    
    label_model = paste(model, family)
  )

p_cpo_models <- ggplot(
  cpo_plot_data,
  aes(
    x = reorder(label_model, persentase_failure),
    y = persentase_failure
  )
) +
  geom_col(fill = "#4976A8") +
  coord_flip() +
  labs(
    title = "Perbandingan CPO Failure",
    x = "Model",
    y = "Persentase CPO failure (%)"
  ) +
  theme_minimal()

print(p_cpo_models)

ggsave(
  "figures/cpo_failure_per_model.png",
  p_cpo_models,
  width = 9,
  height = 7,
  dpi = 300
)

# ------------------------------------------------------------
# 13. SENSITIVITAS (pada spesifikasi final)
# ------------------------------------------------------------
# SENSITIVITAS MODEL NB ICAR
# ------------------------------------------------------------

other_fam <- setdiff(
  c("poisson", "nbinomial"),
  FINAL_FAMILY
)

grid <- list(
  
  list(
    spec = "main",
    args = list()
  ),
  
  list(
    spec = "prior_U1",
    args = list(U = 1)
  ),
  
  list(
    spec = "prior_U3",
    args = list(U = 3)
  ),
  
  list(
    spec = "graf_rook",
    args = list(graph = g_rook)
  ),
  
  list(
    spec = "graf_knn5",
    args = list(graph = g_knn)
  ),
  
  list(
    spec = paste0("family_", other_fam),
    args = list(family = other_fam)
  ),
  
  list(
    spec = "prior_size_loggamma",
    args = list(
      size_prior = list(
        prior = "loggamma",
        param = c(1, 0.01)
      )
    )
  )
  
)
if (FINAL_MODEL == "BYM2") grid <- c(grid, list(list(spec = "prior_phi_2/3", args = list(phi_par = c(0.5, 2/3)))))
top10   <- function(x) x >= quantile(x, 0.9)
RR_main <- dat2$RR_mean
sens_out <- lapply(grid, function(sc) {
  cat("Sensitivitas:", sc$spec, "\n")
  fam <- if (!is.null(sc$args$family)) sc$args$family else FINAL_FAMILY
  a   <- sc$args; a$family <- NULL
  f <- tryCatch(do.call(fit_one, c(list(model = FINAL_MODEL, family = fam), a)), error = function(e) NULL)
  if (is.null(f)) return(NULL)
  rr <- sapply(f$marginals.linear.predictor, function(m) inla.emarginal(exp, m))
  pe <- sapply(f$marginals.linear.predictor, function(m) 1 - inla.pmarginal(0, m))
  list(row = tibble(spec = sc$spec, family = fam, mode_status = f$mode$mode.status,
                    n_cpo_fail = sum(f$cpo$failure[valid] > 0, na.rm = TRUE),
                    waic = f$waic$waic, dic = f$dic$dic,
                    RR_cor_spearman = cor(rr, RR_main, method = "spearman"),
                    n_exc95 = sum(pe > 0.95),
                    overlap_top10 = mean(top10(rr)[top10(RR_main)])),
       rr = tibble(spec = sc$spec, GEOID = dat2$GEOID, RR_mean = rr, P_exc = pe))
})
sens_out <- sens_out[!vapply(sens_out, is.null, logical(1))]
sens <- bind_rows(lapply(sens_out, `[[`, "row"))
print(as.data.frame(sens), digits = 4)
write_csv(sens, "tables/tabel3_sensitivity_final.csv")
write_csv(bind_rows(lapply(sens_out, `[[`, "rr")), "tables/sensitivity_rr_per_county.csv")
# WAIC tidak dapat dibandingkan antara skenario suppressed (data berbeda).

# ------------------------------------------------------------
# 14. SIMPAN OUTPUT DAN SESSION INFO
# ------------------------------------------------------------
saveRDS(dat2,  "data/processed/results_final.rds")
write_csv(dat2, "data/processed/results_final.csv")
saveRDS(tb_sf, "data/processed/analytic_sf.rds")
saveRDS(list(final = res_f, FINAL_MODEL = FINAL_MODEL, FINAL_FAMILY = FINAL_FAMILY),
        "data/processed/model_final.rds")
sessionInfo()