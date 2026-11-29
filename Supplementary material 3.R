# Supplementary Material 3: Structural equation modeling analysis code
# Beyond Parental Responses: Perceived Emotion Regulation Capacity and
# Aggression in Peruvian Preschoolers
#
# Requirements: R, lavaan, and Supplementary_material_4_deidentified_data.csv.
# Select the CSV file when prompted. The file contains only the variables used
# in the models, with an arbitrary family identifier (id_nn). Item-level
# anger-aggression responses and the original identifiers are not included.
# Variables: cap1-cap3 = perceived emotion regulation indicators (1-4);
# apoyo = supportive reactions (mean, 1-4); noapoyo = non-supportive reactions
# (mean, 1-4); ext = child anger and aggression (mean of eight items, 1-6);
# tipo_cuid = caregiver type (1 = father, 2 = mother); sexo_nn = child sex
# (1 = boy, 2 = girl); edad_nn = child age in months, after reconciling
# reports from the same family; educ = recoded caregiver education; id_nn =
# family identifier used for clustering.
# This script covers the main SEM, Wald contrast, model-based R2 differences,
# and the two sensitivity models. Scale-level CFA/omega scripts and descriptive
# analyses are available from the corresponding author upon request.

suppressMessages(library(lavaan))

## ---------------------------------------------------------------------
## 0. DATA
## ---------------------------------------------------------------------
datos <- read.csv(file.choose())
cat("\nN reportes:", nrow(datos), " | familias:", length(unique(datos$id_nn)), "\n")
cat("Reportes por tipo de cuidador (1 = padre, 2 = madre):\n"); print(table(datos$tipo_cuid))

# Standardize support, non-support, and aggression to compare b1 and b2.
dz <- datos
for (v in c("apoyo", "noapoyo", "ext")) dz[[v]] <- as.numeric(scale(dz[[v]]))

## ---------------------------------------------------------------------
## 1. MAIN SIMULTANEOUS MODEL (MLR, FIML, family clustering)
##    Aggression regressed on three correlated predictors.
##    Associations are not interpreted as causal paths.
## ---------------------------------------------------------------------
cv <- "tipo_cuid + sexo_nn + edad_nn + educ"

mod_asoc <- function(b1 = "b1", b2 = "b2", cp = "cp", cov = cv) paste0('
  RE =~ cap1 + cap2 + cap3
  ext         ~ ', b1, '*apoyo + ', b2, '*noapoyo + ', cp, '*RE + ', cov, '
  apoyo       ~ ', cov, '
  noapoyo ~ ', cov, '
  RE          ~ ', cov, '
  apoyo ~~ noapoyo
  apoyo ~~ RE
  noapoyo ~~ RE
')
aj <- function(m, d = dz, ...) suppressWarnings(sem(m, data = d, estimator = "MLR", missing = "fiml",
                                                    cluster = "id_nn", ...))

f <- aj(paste0(mod_asoc(), "\n dif := b1 + b2"))
cat("\n===== MODELO SIMULTANEO =====\n")
print(round(fitMeasures(f, c("chisq.scaled", "df.scaled", "pvalue.scaled", "cfi.robust", "tli.robust",
                             "rmsea.robust", "rmsea.ci.lower.robust", "rmsea.ci.upper.robust", "srmr")), 3))
pe <- parameterEstimates(f, standardized = TRUE)
cat("\nAsociaciones con la agresion (apoyo y no apoyo en z; B, EE, p, beta):\n")
print(pe[pe$label %in% c("b1", "b2", "cp", "dif"), c("label", "est", "se", "pvalue", "ci.lower", "ci.upper", "std.all")],
      digits = 3, row.names = FALSE)
cat("(b1 = apoyo, b2 = no apoyo, cp = RE, dif = b1 + b2 (apoyo y no apoyo tienen signos opuestos; dif = 0 significa igual magnitud))\n")
cat("\nCorrelaciones residuales entre RE, apoyo y no apoyo:\n")
ss <- standardizedSolution(f)
print(ss[ss$op == "~~" & ss$lhs != ss$rhs & ss$lhs %in% c("RE", "apoyo", "noapoyo") &
         ss$rhs %in% c("RE", "apoyo", "noapoyo"), c("lhs", "rhs", "est.std", "pvalue")], digits = 3, row.names = FALSE)
cat("\nR2 de la agresion:", round(inspect(f, "r2")["ext"], 3), "\n")

## ---------------------------------------------------------------------
## 2. CONTRAST: supportive and non-supportive coefficients
##    Test equal absolute magnitude under opposite signs (b1 = -b2).
## ---------------------------------------------------------------------
cat("\n===== CONTRASTE b1 = -b2 (igual magnitud) =====\n")
cat("Wald (errores robustos, cluster):\n")
print(lavTestWald(f, constraints = "b1 + b2 == 0"))

## ---------------------------------------------------------------------
## 3. MODEL-BASED R-SQUARED DIFFERENCES
## ---------------------------------------------------------------------
r2_full <- inspect(f, "r2")["ext"]
# Fix one path to zero and free its residual covariance with aggression.
quita <- function(b1 = "b1", b2 = "b2", cp = "cp", extra = "")
  inspect(aj(paste0(mod_asoc(b1, b2, cp), "\n", extra)), "r2")["ext"]
unico <- c(RE       = r2_full - quita(cp = "0", extra = "ext ~~ RE"),
           apoyo    = r2_full - quita(b1 = "0", extra = "ext ~~ apoyo"),
           no_apoyo = r2_full - quita(b2 = "0", extra = "ext ~~ noapoyo"))
cat("\n===== VARIANZA UNICA (delta R2 de la agresion al quitar cada predictor) =====\n")
print(round(unico, 3))


## ---------------------------------------------------------------------
## 4. SENSITIVITY ANALYSIS: WLSMV (Supplementary Table S1)
## ---------------------------------------------------------------------
## The results reproduce the estimates reported in Table S1.
## Scores are not standardized for this model. Family clustering is not used.
## The three perceived regulation indicators are specified as ordinal.

modelo_wlsmv <- mod_asoc(b1 = "b1", b2 = "b2", cp = "cp")
fw <- sem(modelo_wlsmv, data = datos, estimator = "WLSMV",
          ordered = c("cap1", "cap2", "cap3"))
cat("\n===== WLSMV SENSIBILIDAD, SIN CLUSTER =====\n")
print(round(fitMeasures(fw, c("chisq.scaled", "df.scaled", "pvalue.scaled",
                              "cfi.scaled", "tli.scaled", "rmsea.scaled", "srmr")), 3))
pw <- parameterEstimates(fw, standardized = TRUE)
print(pw[pw$lhs == "ext" & pw$op == "~" &
           pw$rhs %in% c("RE", "apoyo", "noapoyo"),
         c("rhs", "est", "se", "pvalue", "std.all")],
      digits = 3, row.names = FALSE)



## 5. SENSITIVITY ANALYSIS WITHOUT COVARIATES (Supplementary Table S2)

modelo_sin_cov <- '
  RE =~ cap1 + cap2 + cap3

  ext ~ b1*apoyo + b2*noapoyo + cp*RE

  apoyo ~~ noapoyo
  apoyo ~~ RE
  noapoyo ~~ RE
'

f_sin_cov <- aj(modelo_sin_cov)

cat("\n===== SEM SIN COVARIABLES =====\n")

print(round(fitMeasures(
  f_sin_cov,
  c("chisq.scaled", "df.scaled",
    "pvalue.scaled", "cfi.robust",
    "tli.robust", "rmsea.robust", "srmr")
), 3))

ss_sin_cov <- standardizedSolution(f_sin_cov)

print(
  ss_sin_cov[
    ss_sin_cov$lhs == "ext" &
      ss_sin_cov$op == "~",
    c("rhs", "est.std", "se",
      "pvalue", "ci.lower", "ci.upper")
  ],
  digits = 3,
  row.names = FALSE
)

cat("\nR2:\n")
print(inspect(f_sin_cov, "r2"))


pe_sin_cov <- parameterEstimates(
  f_sin_cov,
  standardized = TRUE
)

print(
  pe_sin_cov[
    pe_sin_cov$lhs == "ext" &
      pe_sin_cov$op == "~",
    c("rhs", "est", "se", "std.all", "pvalue")
  ],
  digits = 4,
  row.names = FALSE
)

# Report software versions for reproducibility.
print(sessionInfo())
