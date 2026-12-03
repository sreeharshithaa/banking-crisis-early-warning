# =============================================================================
# EC5500 Dissertation: Early Warning Indicators of Banking Crises
# Evidence from a Cross-Country Panel Logit Analysis
# Brunel University London, MSc Banking and Finance, 2025-2026
# =============================================================================
# Description:
#   This script replicates all empirical results reported in the dissertation.
#   It constructs the panel dataset, estimates the baseline and extended logit
#   models, computes cluster-robust standard errors, average marginal effects,
#   ROC/AUC performance metrics, and panel unit root (IPS) tests.
#
# Data required:
#   1. "data/final dissertation variables.csv" — World Bank WDI indicators
#   2. "data/JSTdatasetR6.xlsx"             — JST Macrohistory Database (Release 6)
#
# Outputs:
#   - final_panel_baseline.csv  (310 observations, 18 countries)
#   - final_panel_extended.csv  (307 observations, 18 countries)
# =============================================================================

# ── PACKAGES ─────────────────────────────────────────────────────────────────
library(tidyverse)   # data cleaning and transformation
library(readxl)      # loading the JST Excel dataset
library(sandwich)    # cluster-robust standard errors
library(lmtest)      # coeftest() for robust inference
library(pROC)        # ROC curve and AUC computation
library(margins)     # average marginal effects
library(plm)         # panel unit root tests (IPS)


# ── 1. LOAD WORLD BANK DATA ──────────────────────────────────────────────────
wb <- read_csv("data/final dissertation variables.csv")


# ── 2. CLEAN COLUMN NAMES ────────────────────────────────────────────────────
# Strips "[YR2001]"-style suffixes so year columns become plain "2001", "2002" etc.
names(wb) <- gsub("\\s*\\[.*?\\]", "", names(wb))
names(wb) <- trimws(names(wb))


# ── 3. KEEP RELEVANT SERIES ──────────────────────────────────────────────────
wb <- wb %>%
  filter(`Series Name` %in% c(
    "GDP growth (annual %)",
    "Inflation, GDP deflator (annual %)",
    "Domestic credit to private sector (% of GDP)",
    "Current account balance (% of GDP)",
    "Lending interest rate (%)"
  ))


# ── 4. KEEP RELEVANT COUNTRIES ───────────────────────────────────────────────
real_countries <- c(
  "Argentina", "Australia", "Austria", "Belgium", "Brazil", "Bulgaria",
  "Canada", "Chile", "China", "Colombia", "Croatia", "Czechia", "Denmark",
  "Estonia", "Finland", "France", "Germany", "Greece", "Hungary", "India",
  "Indonesia", "Ireland", "Italy", "Japan", "Korea, Rep.", "Latvia",
  "Malaysia", "Mexico", "Netherlands", "New Zealand", "Norway", "Peru",
  "Philippines", "Poland", "Portugal", "Romania", "Russian Federation",
  "Singapore", "Slovak Republic", "South Africa", "Spain", "Sweden",
  "Switzerland", "Thailand", "Turkiye", "United Kingdom", "United States",
  "Uruguay", "Viet Nam"
)
wb <- wb %>% filter(`Country Name` %in% real_countries)


# ── 5. RESHAPE TO LONG FORMAT ────────────────────────────────────────────────
wb_long <- wb %>%
  pivot_longer(
    cols      = matches("^(19|20)\\d{2}$"),
    names_to  = "Year",
    values_to = "Value"
  ) %>%
  mutate(
    Year  = as.numeric(Year),
    Value = as.numeric(na_if(Value, ".."))
  )

# Sanity check — confirm all 5 series are present
cat("Series found:\n")
print(unique(wb_long$`Series Name`))


# ── 6. RESHAPE TO WIDE PANEL ─────────────────────────────────────────────────
panel <- wb_long %>%
  select(`Country Name`, `Series Name`, Year, Value) %>%
  pivot_wider(names_from = `Series Name`, values_from = Value)

cat("Panel columns:\n")
print(names(panel))


# ── 7. LOAD JST DATABASE AND MERGE ───────────────────────────────────────────
# Harmonise country names between WDI and JST datasets
jst <- read_excel("data/JSTdatasetR6.xlsx") %>%
  mutate(country = case_when(
    country == "UK"  ~ "United Kingdom",
    country == "USA" ~ "United States",
    TRUE ~ country
  ))

panel <- left_join(
  panel,
  jst %>% select(country, year, crisisJST),
  by = c("Country Name" = "country", "Year" = "year")
)


# ── 8. RESTRICT TO JST COUNTRIES ─────────────────────────────────────────────
panel <- panel %>%
  filter(`Country Name` %in% unique(jst$country))

cat("Countries after JST filter:", length(unique(panel$`Country Name`)), "\n")


# ── 9. CONSTRUCT LAGGED VARIABLES ────────────────────────────────────────────
# Credit growth = annual % change in credit-to-GDP ratio (constructed variable)
# All independent variables lagged one year for genuine early warning content
panel <- panel %>%
  group_by(`Country Name`) %>%
  arrange(Year, .by_group = TRUE) %>%
  mutate(
    CreditGrowth = (`Domestic credit to private sector (% of GDP)` -
                      lag(`Domestic credit to private sector (% of GDP)`)) /
      lag(`Domestic credit to private sector (% of GDP)`),
    lag_gdp    = lag(`GDP growth (annual %)`),
    lag_inf    = lag(`Inflation, GDP deflator (annual %)`),
    lag_credit = lag(`Domestic credit to private sector (% of GDP)`),
    lag_cg     = lag(CreditGrowth),
    lag_ca     = lag(`Current account balance (% of GDP)`),
    lag_ir     = lag(`Lending interest rate (%)`)
  ) %>%
  ungroup()

# NA summary
cat("NAs per variable:\n")
print(colSums(is.na(panel)))


# ── 10. CONSTRUCT ESTIMATION SAMPLES ─────────────────────────────────────────

# Baseline sample: 4 core variables (310 observations, 18 countries, 13 crises)
panel_main <- panel %>%
  drop_na(crisisJST, lag_gdp, lag_inf, lag_credit, lag_cg)

cat("\n── BASELINE SAMPLE ──\n")
cat("Countries:", length(unique(panel_main$`Country Name`)), "\n")
cat("Rows:     ", nrow(panel_main), "\n")
print(table(panel_main$crisisJST))

# Extended sample: adds current account balance (307 observations, 18 countries)
panel_ca <- panel %>%
  drop_na(crisisJST, lag_gdp, lag_inf, lag_credit, lag_cg, lag_ca)

cat("\n── EXTENDED SAMPLE (with current account) ──\n")
cat("Countries:", length(unique(panel_ca$`Country Name`)), "\n")
cat("Rows:     ", nrow(panel_ca), "\n")
print(table(panel_ca$crisisJST))


# ── 11. BASELINE MODEL (Model 1) ─────────────────────────────────────────────
# Panel logit: dependent variable = JST systemic banking crisis dummy
model <- glm(
  crisisJST ~ lag_gdp + lag_inf + lag_credit + lag_cg,
  data   = panel_main,
  family = binomial
)
cat("\n── BASELINE MODEL: Conventional Standard Errors ──\n")
summary(model)


# ── 12. CLUSTER-ROBUST STANDARD ERRORS (baseline) ────────────────────────────
# Clustered at the country level to account for within-country serial correlation
# Following Petersen (2009) and Liang & Zeger (1986)
cluster_se <- vcovCL(model, cluster = ~`Country Name`)

cat("\n── BASELINE MODEL: Cluster-Robust Standard Errors ──\n")
coeftest(model, vcov = cluster_se)


# ── 13. AVERAGE MARGINAL EFFECTS (baseline) ───────────────────────────────────
# AMEs computed at each observation and averaged across the sample
# Confidence intervals via the delta method
cat("\n── AVERAGE MARGINAL EFFECTS: Baseline Model ──\n")
summary(margins(model))


# ── 14. ROC CURVE AND AUC (baseline) ─────────────────────────────────────────
panel_main$prob <- predict(model, type = "response")
roc_obj <- roc(panel_main$crisisJST, panel_main$prob)

cat("\nBaseline AUC:", as.numeric(auc(roc_obj)), "\n")
plot(roc_obj,
     main = "ROC Curve — EWS Baseline Model (Model 1)",
     col  = "steelblue",
     lwd  = 2)


# ── 15. EXTENDED MODEL (Model 2) ─────────────────────────────────────────────
# Augments baseline with lagged current account balance (% of GDP)
model_ca <- glm(
  crisisJST ~ lag_gdp + lag_inf + lag_credit + lag_cg + lag_ca,
  data   = panel_ca,
  family = binomial
)
cat("\n── EXTENDED MODEL: Conventional Standard Errors ──\n")
summary(model_ca)

# Cluster-robust standard errors (extended model)
cluster_se_ca <- vcovCL(model_ca, cluster = ~`Country Name`)

cat("\n── EXTENDED MODEL: Cluster-Robust Standard Errors ──\n")
coeftest(model_ca, vcov = cluster_se_ca)


# ── 16. SAVE ESTIMATION DATASETS ─────────────────────────────────────────────
write_csv(panel_main, "final_panel_baseline.csv")
write_csv(panel_ca,   "final_panel_extended.csv")


# ── 17. PANEL UNIT ROOT TESTS (Im-Pesaran-Shin) ───────────────────────────────
# Tests stationarity of all regressors prior to estimation
# Null hypothesis: all panels contain a unit root
# Lag length = 1; exogenous: individual intercepts

panel_main2 <- panel_main %>% rename(country = `Country Name`)
panel_ca2   <- panel_ca   %>% rename(country = `Country Name`)

panel_pdata    <- pdata.frame(panel_main2, index = c("country", "Year"))
panel_pdata_ca <- pdata.frame(panel_ca2,   index = c("country", "Year"))

ips_gdp    <- purtest(panel_pdata$lag_gdp,    test = "ips", lags = 1, exo = "intercept")
ips_inf    <- purtest(panel_pdata$lag_inf,    test = "ips", lags = 1, exo = "intercept")
ips_credit <- purtest(panel_pdata$lag_credit, test = "ips", lags = 1, exo = "intercept")
ips_cg     <- purtest(panel_pdata$lag_cg,     test = "ips", lags = 1, exo = "intercept")
ips_ca     <- purtest(panel_pdata_ca$lag_ca,  test = "ips", lags = 1, exo = "intercept")

cat("\n── PANEL UNIT ROOT TEST RESULTS (IPS) ──\n")
cat("Lagged GDP Growth      — p-value:", ips_gdp$statistic$p.value,    "\n")
cat("Lagged Inflation       — p-value:", ips_inf$statistic$p.value,    "\n")
cat("Lagged Credit/GDP      — p-value:", ips_credit$statistic$p.value, "\n")
cat("Lagged Credit Growth   — p-value:", ips_cg$statistic$p.value,     "\n")
cat("Lagged Current Account — p-value:", ips_ca$statistic$p.value,     "\n")

cat("\n── FULL IPS TEST OUTPUT ──\n")
print(ips_gdp)
print(ips_inf)
print(ips_credit)
print(ips_cg)
print(ips_ca)

# =============================================================================
# END OF SCRIPT
# =============================================================================
