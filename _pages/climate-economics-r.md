---
permalink: /climate-economics-r/
title: "Replicating Classic Climate Economics Models in R"
excerpt: "Damage functions, 2100 projections, and Burke, Hsiang & Miguel (2015) panel regressions in R."
author_profile: true
---

<script>
  MathJax = {
    tex: {
      inlineMath: [['$', '$'], ['\\(', '\\)']],
      displayMath: [['$$', '$$'], ['\\[', '\\]']]
    }
  };
</script>
<script id="MathJax-script" async
  src="https://cdn.jsdelivr.net/npm/mathjax@3/es5/tex-mml-chtml.js">
</script>

Climate economics relies on **damage functions** to translate rising global temperatures into economic losses. Over the past few decades, two major frameworks have dominated the literature:

1. **Level-effect models (Aggregate IAMs):** Warming destroys a fraction of *current* GDP in a given year (e.g., Nordhaus's DICE model, Weitzman's tipping-point curves, and Howard & Sterner's meta-analysis).
2. **Growth-effect models (Empirical panel regressions):** Warming alters the *annual growth rate* of GDP per capita, causing losses to compound permanently over time (e.g., Burke, Hsiang & Miguel 2015).

This guide provides self-contained R code to pull live global macroeconomic and temperature data, plot classic damage functions, project global GDP to 2100, and replicate the empirical panel regression framework from Burke, Hsiang & Miguel (2015).

---

## Prerequisites & Packages

Before running the scripts, install the required R packages:

```r
install.packages(c("tidyverse", "WDI", "fixest"))
```

* [`tidyverse`](https://www.tidyverse.org/) — Data wrangling and `ggplot2` visualization.
* [`WDI`](https://cran.r-project.org/package=WDI) — Direct API access to the [World Bank Open Data](https://data.worldbank.org/) indicators.
* [`fixest`](https://lrberge.github.io/fixest/) — Fast estimation of high-dimensional fixed-effects panel regressions.

---

## Part 1: Aggregate Damage Functions & 2100 Projections

### Data Sources

* **Global GDP:** Pulled live from the World Bank API using indicator [`NY.GDP.MKTP.KD`](https://data.worldbank.org/indicator/NY.GDP.MKTP.KD) (GDP in constant 2015 USD, aggregate code `"1W"` for World).
* **Temperature Anomaly:** Pulled live from the [NASA GISS Surface Temperature Analysis (GISTEMP v4)](https://data.giss.nasa.gov/gistemp/), measured in °C relative to the 1951–1980 baseline.

### Classic Damage Function Specifications

In Integrated Assessment Models (IAMs), the damage function $D(T)$ maps a global mean temperature increase $T$ (°C above pre-industrial levels) to the **fraction of global GDP lost**:

* **Nordhaus (DICE-style quadratic):**
  $$D(T) = 1 - \frac{1}{1 + 0.00277 \cdot T^2}$$
  Calibrated after the [DICE model](https://williamnordhaus.com/dicerice-models) so that 2.5°C of warming reduces global GDP by roughly 1.7%.

* **Weitzman (Tipping-point / tail risk):**
  $$D(T) = 1 - \frac{1}{1 + (T / 20.46)^2 + (T / 6.081)^{6.754}}$$
  Introduced in [Weitzman (2012)](https://doi.org/10.1007/s10640-012-9577-z) to capture the possibility of catastrophic, non-linear damages at high warming levels (4–6°C+).

* **Howard & Sterner (2017 meta-analysis):**
  $$D(T) = 0.01145 \cdot T^2$$
  From [Howard & Sterner (2017)](https://doi.org/10.1007/s10640-017-0166-z), correcting for duplicate-estimate and omitted-variable biases in earlier meta-analyses. This specification yields substantially steeper damages even at moderate warming.

### Full R Script: Damage Functions & Projections

```r
library(tidyverse)
library(WDI)

# ==============================================================================
# 1. PULL LIVE HISTORICAL DATA (WORLD BANK + NASA GISS)
# ==============================================================================

# Global GDP (constant 2015 USD) from World Bank
gdp_raw <- WDI(country = "1W", indicator = "NY.GDP.MKTP.KD", start = 1960, end = 2024) %>%
  select(year, gdp_usd = NY.GDP.MKTP.KD) %>%
  arrange(year) %>%
  drop_na()

# Global Mean Temperature Anomaly (NASA GISS, baseline 1951-1980, °C)
nasa_url <- "[https://data.giss.nasa.gov/gistemp/tabledata_v4/GLB.Ts+dSST.csv](https://data.giss.nasa.gov/gistemp/tabledata_v4/GLB.Ts+dSST.csv)"
temp_raw <- read_csv(nasa_url, skip = 1, na = "***", show_col_types = FALSE) %>%
  select(year = Year, temp_anomaly = `J-D`) %>%
  mutate(temp_anomaly = as.numeric(temp_anomaly)) %>%
  drop_na()

# Merge historical data
hist_data <- inner_join(gdp_raw, temp_raw, by = "year")

# ==============================================================================
# 2. DEFINE & PLOT CLASSIC DAMAGE FUNCTIONS
# ==============================================================================

damage_dice <- function(T) {
  (1 - 1 / (1 + 0.00277 * T^2)) * 100
}

damage_weitzman <- function(T) {
  (1 - 1 / (1 + (T / 20.46)^2 + (T / 6.081)^6.754)) * 100
}

damage_howard_sterner <- function(T) {
  pmin((0.01145 * T^2) * 100, 100)
}

temp_grid <- tibble(T = seq(0, 6, by = 0.1)) %>%
  mutate(
    `Nordhaus (DICE Quadratic)` = damage_dice(T),
    `Weitzman (Tipping Point)`  = damage_weitzman(T),
    `Howard & Sterner (2017)`   = damage_howard_sterner(T)
  ) %>%
  pivot_longer(-T, names_to = "Model", values_to = "gdp_loss_pct")

p1 <- ggplot(temp_grid, aes(x = T, y = gdp_loss_pct, color = Model)) +
  geom_line(linewidth = 1.2) +
  labs(
    title = "Comparison of Classic Climate Damage Functions",
    subtitle = "Global GDP loss (%) as a function of warming (°C above pre-industrial)",
    x = "Temperature Anomaly (°C)",
    y = "Global GDP Loss (%)",
    color = "Specification"
  ) +
  theme_minimal(base_size = 13) +
  theme(legend.position = "bottom")

print(p1)

# ==============================================================================
# 3. PROJECT GLOBAL GDP TO 2100 UNDER WARMING SCENARIOS
# ==============================================================================

base_year <- max(hist_data$year)
base_gdp  <- hist_data$gdp_usd[hist_data$year == base_year]
base_temp <- tail(hist_data$temp_anomaly, 1)

g <- 0.025  # 2.5% annual baseline real GDP growth
years_proj <- seq(base_year, 2100, by = 1)

proj_data <- tibble(year = years_proj) %>%
  mutate(
    t = year - base_year,
    gdp_baseline = base_gdp * (1 + g)^t,
    # Linear warming paths to 2.0°C (Paris-style) or 4.0°C by 2100
    temp_2c = base_temp + (2.0 - base_temp) * (t / max(t)),
    temp_4c = base_temp + (4.0 - base_temp) * (t / max(t)),
    # Apply damage functions
    gdp_2c_dice = gdp_baseline * (1 - damage_dice(temp_2c) / 100),
    gdp_4c_dice = gdp_baseline * (1 - damage_dice(temp_4c) / 100),
    gdp_4c_hs   = gdp_baseline * (1 - damage_howard_sterner(temp_4c) / 100)
  )

proj_long <- proj_data %>%
  select(year, gdp_baseline, gdp_2c_dice, gdp_4c_dice, gdp_4c_hs) %>%
  pivot_longer(-year, names_to = "Scenario", values_to = "gdp_usd") %>%
  mutate(
    gdp_trillions = gdp_usd / 1e12,
    Scenario = recode(Scenario,
      gdp_baseline = "No Warming Baseline",
      gdp_2c_dice  = "2°C (DICE)",
      gdp_4c_dice  = "4°C (DICE)",
      gdp_4c_hs    = "4°C (Howard & Sterner)"
    )
  )

p2 <- ggplot(proj_long, aes(x = year, y = gdp_trillions, color = Scenario)) +
  geom_line(linewidth = 1.1) +
  labs(
    title = "Projected Global GDP Under Climate Damage Scenarios",
    subtitle = "Baseline assumes 2.5% annual real GDP growth (constant 2015 USD)",
    x = "Year",
    y = "Global GDP (Trillions, 2015 USD)",
    color = "Scenario"
  ) +
  theme_minimal(base_size = 13) +
  theme(legend.position = "bottom")

print(p2)
```

---

## Part 2: Replicating Burke, Hsiang & Miguel (2015)

While IAMs assume warming hits the *level* of output, [Burke, Hsiang & Miguel (2015)](https://www.nature.com/articles/nature15725) (*Nature*, "Global non-linear effect of temperature on economic production") estimate a panel regression using historical country-level data. Their key finding is a **concave relationship** between annual average temperature and GDP per capita growth, peaking around **13°C**:

$$\Delta \ln(\text{GDP}_{it}) = \beta_1 T_{it} + \beta_2 T_{it}^2 + \gamma_1 P_{it} + \gamma_2 P_{it}^2 + \alpha_i + \delta_t + \theta_{i1} t + \theta_{i2} t^2 + \varepsilon_{it}$$

* $\alpha_i$ = Country fixed effects (controls for time-invariant geography, institutions, etc.).
* $\delta_t$ = Year fixed effects (controls for global shocks like oil crises or financial recessions).
* $\theta_{i1} t + \theta_{i2} t^2$ = Country-specific quadratic time trends (absorbs slow-moving demographic or technological shifts).

Because temperature enters the **growth rate**, warming slows development in already-hot countries while potentially boosting cold countries toward the 13°C optimum—producing dramatic divergence by 2100.

> **Note on Weather Data:** Because historical country-level annual temperature/precipitation panels require downloading large gridded datasets (such as the [CRU TS dataset](https://crudata.uea.ac.uk/cru/data/hrg/) or the [BHM 2015 Replication Archive](https://purl.stanford.edu/wb587wt4560)), the script below pulls live country-level GDP per capita growth ([`NY.GDP.PCAP.KD.ZG`](https://data.worldbank.org/indicator/NY.GDP.PCAP.KD.ZG)) from the World Bank and pairs it with simulated annual weather shocks centered on realistic baseline temperatures so it runs out of the box. Swap in the real CSV from the replication archive for exact empirical estimates.

### Full R Script: BHM (2015) Panel Regression & Archetype Projections

```r
library(tidyverse)
library(WDI)
library(fixest)

# ==============================================================================
# 1. PULL COUNTRY-LEVEL GDP PER CAPITA GROWTH (WORLD BANK)
# ==============================================================================
# countries <- c("NOR", "CAN", "GBR", "USA", "FRA", "JPN", "CHN",
#                "ESP", "MEX", "BRA", "IND", "NGA", "IDN", "EGY")

gdp_panel <- WDI(
  country = "all",
  indicator = c("gdp_pc_growth" = "NY.GDP.PCAP.KD.ZG"),
  start = 1961,
  end = 2023,
  extra = TRUE
) %>%
    filter(region != "Aggregates") %>%
  select(iso3c, country, region, year, gdp_pc_growth) %>%
  mutate(growth = gdp_pc_growth / 100) %>%
  drop_na()

# ==============================================================================
# 2. PAIR WITH TEMPERATURE & PRECIPITATION DATA
# ==============================================================================
x <- read.csv("https://mattdburke.github.io/files/cru_country_panel_1961_2023.csv")

panel_data <- gdp_panel %>%
  inner_join(x, by = c("iso3c", "year")) %>%
  mutate(
    t = year - 1961,
    temp = temp_popw,
    prec = prec_popw
  ) %>%
  drop_na(temp, prec)

# ==============================================================================
# 3. ESTIMATE BHM (2015) QUADRATIC PANEL REGRESSION (fixest)
# ==============================================================================
bhm_mod <- feols(
  growth ~ temp + I(temp^2) + prec + I(prec^2) |
    iso3c + year + iso3c[t] + iso3c[t^2],
  cluster = ~iso3c,
  data = panel_data
)

summary(bhm_mod)

# Optimal temperature: T* = -β1 / (2 * β2)
b1 <- coef(bhm_mod)["temp"]
b2 <- coef(bhm_mod)["I(temp^2)"]
t_opt <- -b1 / (2 * b2)
cat(sprintf("\nEstimated optimal temperature (T*): %.2f °C\n", t_opt))

# ==============================================================================
# 4. PLOT THE NON-LINEAR TEMPERATURE-GROWTH RESPONSE CURVE
# ==============================================================================
# Canonical BHM (2015) curve normalized at ~13°C
bhm_b1 <- 0.0127
bhm_b2 <- -0.000487
opt_T  <- -bhm_b1 / (2 * bhm_b2)

response_fn <- function(T) {
  (bhm_b1 * T + bhm_b2 * T^2) - (bhm_b1 * opt_T + bhm_b2 * opt_T^2)
}

temp_grid <- tibble(T = seq(0, 30, by = 0.25)) %>%
  mutate(effect_pct = response_fn(T) * 100)

p1 <- ggplot(temp_grid, aes(x = T, y = effect_pct)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  geom_vline(xintercept = opt_T, linetype = "dotted", color = "firebrick") +
  geom_line(linewidth = 1.2, color = "steelblue4") +
  annotate("text", x = opt_T + 0.6, y = -1.5,
           label = sprintf("Optimum ≈ %.1f°C", opt_T),
           color = "firebrick", hjust = 0, size = 3.8) +
  labs(
    title = "Burke, Hsiang & Miguel (2015) Non-Linear Growth Response",
    subtitle = "Annual GDP per capita growth impact relative to optimal temperature (~13°C)",
    x = "Annual Average Temperature (°C)",
    y = "Change in GDP per Capita Growth (percentage points)"
  ) +
  theme_minimal(base_size = 13)

print(p1)

# ==============================================================================
# 5. PROJECT COMPOUNDING GROWTH EFFECTS TO 2100 (COLD vs. TEMPERATE vs. HOT)
# ==============================================================================
years_proj <- 2025:2100
g_base <- 0.020      # 2.0% annual baseline GDP per capita growth
warming_2100 <- 3.5  # +3.5°C warming by 2100 (linear path)

country_archetypes <- tibble(
  archetype = c("Cold (e.g., Norway, 2°C base)",
                "Temperate (e.g., USA, 12°C base)",
                "Hot (e.g., India/Nigeria, 25°C base)"),
  T0 = c(2, 12, 25)
)

proj_bhm <- crossing(country_archetypes, year = years_proj) %>%
  arrange(archetype, year) %>%
  group_by(archetype) %>%
  mutate(
    t = year - min(year),
    T_it = T0 + warming_2100 * (t / max(t)),
    delta_g = response_fn(T_it) - response_fn(T0),
    gdp_no_cc = 100 * (1 + g_base)^t,
    gdp_bhm   = 100 * cumprod(1 + g_base + delta_g),
    pct_diff  = (gdp_bhm / gdp_no_cc - 1) * 100
  ) %>%
  ungroup()

p2 <- ggplot(proj_bhm, aes(x = year, y = pct_diff, color = archetype)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  geom_line(linewidth = 1.2) +
  labs(
    title = "BHM (2015) Projected GDP per Capita Impact (+3.5°C Warming by 2100)",
    subtitle = "Compounding growth effects relative to a no-warming baseline",
    x = "Year",
    y = "GDP per Capita vs. Baseline (%)",
    color = "Country Archetype"
  ) +
  theme_minimal(base_size = 13) +
  theme(legend.position = "bottom")

print(p2)
```
Additional for replication of Kahn et al. (2021)

## The Kahn et al. (2021) Approach: Persistent Deviations from the Norm

While Burke, Hsiang & Miguel (2015) estimate how GDP growth responds to the **level** of temperature ($T_{it}$), **Kahn et al. (2021)** (*Energy Economics*) argue that economies adapt to their *average* local climate over time. What disrupts long-run growth is not being "hot" or "cold" per se, but experiencing **persistent temperature deviations from a historical norm**.

### 1. Measuring Deviations from the Historical Norm

For each country $i$ in year $t$, Kahn et al. construct a rolling $m$-year historical temperature average (using $m = 30$ years as the benchmark):

$$T^*_{i,t-1}(m) = \frac{1}{m} \sum_{j=1}^{m} T_{i,t-j}$$

The scaled temperature deviation is then defined as:

$$\tilde{T}_{it}(m) = \frac{2}{m+1}\Big[T_{it} - T^*_{i,t-1}(m)\Big]$$

> **Why the $\frac{2}{m+1}$ scaling factor?**  
> If a country warms at a constant linear rate of $b$ °C per year, the gap between today's temperature and its trailing $m$-year average ($T_{it} - T^*_{i,t-1}(m)$) converges in steady state to $b \cdot \frac{m+1}{2}$. Multiplying by $\frac{2}{m+1}$ cancels that window length out, so $\tilde{T}_{it}(m)$ is measured directly in **annual warming-rate units (°C/year)**—allowing fair comparisons across different choices of $m$ (20, 30, or 40 years).

---

### 2. Allowing for Asymmetric Effects

To capture the idea that unexpected heatwaves and cold snaps may affect economies differently, the deviation is split into **positive** (warmer-than-normal) and **negative** (cooler-than-normal) components:

$$\tilde{T}^+_{it}(m) = \max\big(\tilde{T}_{it}(m),\, 0\big), \qquad \tilde{T}^-_{it}(m) = \min\big(\tilde{T}_{it}(m),\, 0\big)$$

These enter a dynamic panel **ARDL($p, p$)** regression in first differences:

$$\Delta y_{it} = \alpha_i + \sum_{\ell=1}^{p} \phi_\ell \Delta y_{i,t-\ell} + \sum_{\ell=0}^{p} \beta^+_\ell \Delta \tilde{T}^+_{it-\ell}(m) + \sum_{\ell=0}^{p} \beta^-_\ell \Delta \tilde{T}^-_{it-\ell}(m) + \varepsilon_{it}$$

where $\Delta y_{it}$ is annual real GDP per capita growth and $\alpha_i$ captures country fixed effects.

The **long-run cumulative growth effect** of a persistent deviation is given by the ARDL multiplier:

$$\theta^+ = \frac{\sum_{\ell=0}^{p} \beta^+_\ell}{1 - \sum_{\ell=1}^{p} \phi_\ell}, \qquad \theta^- = \frac{\sum_{\ell=0}^{p} \beta^-_\ell}{1 - \sum_{\ell=1}^{p} \phi_\ell}$$

---

### 3. The Core Economic Intuition

* **Weather vs. Climate (Adaptation):** BHM (2015) imply a universal "optimal" temperature near 13°C, predicting that hot countries always suffer more from an extra degree of warming while cold countries gain. Kahn et al. (2021) instead assume that both Norway and India have adapted infrastructure, agriculture, and labor norms to their own historical baselines.
* **Persistent Shocks Hurt Growth:** Under Kahn et al.'s specification, **any** country—rich or poor, cold or hot—whose temperature drifts persistently above its historical norm experiences slower GDP per capita growth ($\theta^+ < 0$). Even a seemingly small drag (e.g., $-0.05$ percentage points per year for a $+0.01$°C/yr trend) compounds over decades into substantial GDP losses by 2100.
* **Why Cold, Temperate, and Hot Countries Diverge:** Because the pooled regression estimates a single global slope $\theta^+$, cross-country differences in the 2100 projection graph are driven by **how fast each country is warming relative to its own past** (rather than its starting temperature $T_0$). Countries experiencing faster regional warming trends drift further above their trailing norm and accumulate larger compounding losses.

```r

library(zoo)

# ==============================================================================
# 6. BUILD KAHN ET AL. (2021) SCALED TEMPERATURE DEVIATIONS (Eq. 1)
# ==============================================================================
m_window <- 30  # Benchmark historical norm window (also test 20 or 40)
scale_m  <- 2 / (m_window + 1)

kahn_panel <- gdp_panel %>%
  inner_join(x, by = c("iso3c", "year")) %>%
  arrange(iso3c, year) %>%
  group_by(iso3c) %>%
  mutate(
    # Lagged m-year moving average temperature (excludes current year t)
    temp_norm = lag(
      rollapply(temp_popw, width = m_window, FUN = mean,
                align = "right", fill = NA, na.rm = TRUE),
      n = 1
    ),
    # Scaled deviation from norm: (2 / (m + 1)) * (T_it - T*_i,t-1)
    t_tilde = scale_m * (temp_popw - temp_norm),
    # Split into positive (warmer) and negative (cooler) deviations
    d_dev_pos = pmax(t_tilde, 0) - lag(pmax(t_tilde, 0)),
    d_dev_neg = pmin(t_tilde, 0) - lag(pmin(t_tilde, 0)),
    # Lags for ARDL(2, 2) specification
    growth_l1    = lag(growth, 1),
    growth_l2    = lag(growth, 2),
    d_dev_pos_l1 = lag(d_dev_pos, 1),
    d_dev_pos_l2 = lag(d_dev_pos, 2),
    d_dev_neg_l1 = lag(d_dev_neg, 1),
    d_dev_neg_l2 = lag(d_dev_neg, 2)
  ) %>%
  ungroup() %>%
  drop_na(d_dev_pos_l2, d_dev_neg_l2, growth_l2)

cat(sprintf("Kahn et al. panel: %d countries, %d observations (%d–%d).\n",
            n_distinct(kahn_panel$iso3c), nrow(kahn_panel),
            min(kahn_panel$year), max(kahn_panel$year)))

# ==============================================================================
# 7. ESTIMATE ARDL(2, 2) PANEL REGRESSION & LONG-RUN MULTIPLIERS
# ==============================================================================
kahn_mod <- feols(
  growth ~ growth_l1 + growth_l2 +
           d_dev_pos + d_dev_pos_l1 + d_dev_pos_l2 +
           d_dev_neg + d_dev_neg_l1 + d_dev_neg_l2 | iso3c,
  cluster = ~iso3c,
  data = kahn_panel
)

summary(kahn_mod)

# Long-run cumulative effect per +1°C/yr persistent deviation:
# theta = sum(beta_l) / (1 - sum(phi_l))
b <- coef(kahn_mod)
denom <- 1 - (b["growth_l1"] + b["growth_l2"])

lr_pos <- (b["d_dev_pos"] + b["d_dev_pos_l1"] + b["d_dev_pos_l2"]) / denom
lr_neg <- (b["d_dev_neg"] + b["d_dev_neg_l1"] + b["d_dev_neg_l2"]) / denom

# Effect of a persistent +0.01°C/year warming trend (in percentage points/year)
cat(sprintf(
  "\nLong-run growth impact of a persistent +0.01°C/yr deviation (m = %d):\n  Warmer than norm (theta+ * 0.01): %.4f percentage points/yr\n  Cooler than norm (theta- * 0.01): %.4f percentage points/yr\n",
  m_window, lr_pos * 0.01 * 100, lr_neg * 0.01 * 100
))

# ==============================================================================
# 8. ROBUSTNESS: SENSITIVITY TO HISTORICAL NORM WINDOW (m = 20, 30, 40)
# ==============================================================================
run_kahn_m <- function(m) {
  sm <- 2 / (m + 1)
  df <- gdp_panel %>%
    inner_join(x, by = c("iso3c", "year")) %>%
    arrange(iso3c, year) %>%
    group_by(iso3c) %>%
    mutate(
      temp_norm = lag(
        rollapply(temp_popw, width = m, FUN = mean,
                  align = "right", fill = NA, na.rm = TRUE),
        n = 1
      ),
      t_tilde      = sm * (temp_popw - temp_norm),
      d_dev_pos    = pmax(t_tilde, 0) - lag(pmax(t_tilde, 0)),
      d_dev_neg    = pmin(t_tilde, 0) - lag(pmin(t_tilde, 0)),
      growth_l1    = lag(growth, 1),
      growth_l2    = lag(growth, 2),
      d_dev_pos_l1 = lag(d_dev_pos, 1),
      d_dev_pos_l2 = lag(d_dev_pos, 2),
      d_dev_neg_l1 = lag(d_dev_neg, 1),
      d_dev_neg_l2 = lag(d_dev_neg, 2)
    ) %>%
    ungroup() %>%
    drop_na(d_dev_pos_l2, d_dev_neg_l2, growth_l2)

  mod <- feols(
    growth ~ growth_l1 + growth_l2 +
             d_dev_pos + d_dev_pos_l1 + d_dev_pos_l2 +
             d_dev_neg + d_dev_neg_l1 + d_dev_neg_l2 | iso3c,
    cluster = ~iso3c,
    data = df
  )

  cm <- coef(mod)
  d  <- 1 - (cm["growth_l1"] + cm["growth_l2"])
  tibble(
    m_window  = paste0("m = ", m, " yrs"),
    lr_pos_pp_per_0.01C = ((cm["d_dev_pos"] + cm["d_dev_pos_l1"] + cm["d_dev_pos_l2"]) / d) * 0.01 * 100,
    lr_neg_pp_per_0.01C = ((cm["d_dev_neg"] + cm["d_dev_neg_l1"] + cm["d_dev_neg_l2"]) / d) * 0.01 * 100
  )
}

kahn_sensitivity <- map_dfr(c(20, 30, 40), run_kahn_m)
print(kahn_sensitivity)

# ==============================================================================
# 9. PROJECT GDP PER CAPITA IMPACT TO 2100: GLOBAL, INDIA, USA & CHINA
# ==============================================================================
# Estimate each country's historical annual warming rate (°C/yr) from CRU TS
country_trends <- x %>%
  filter(iso3c %in% c("IND", "USA", "CHN")) %>%
  group_by(iso3c) %>%
  summarise(
    warming_rate = coef(lm(temp_popw ~ year))[["year"]],
    .groups = "drop"
  ) %>%
  mutate(
    label = recode(iso3c,
                   "IND" = "India",
                   "USA" = "United States",
                   "CHN" = "China")
  )

# Add a benchmark Global persistent warming scenario (RCP 8.5 ≈ +0.04°C/yr)
warming_scenarios <- bind_rows(
  tibble(iso3c = "GLB", warming_rate = 0.04, label = "Global (+0.04°C/yr benchmark)"),
  country_trends
) %>%
  mutate(
    label = if_else(
      iso3c == "GLB",
      label,
      sprintf("%s (+%.3f°C/yr trend)", label, warming_rate)
    )
  )

print(warming_scenarios)

years_proj <- 2025:2100
g_base     <- 0.020  # 2.0% baseline annual GDP per capita growth

# Because t_tilde is scaled by 2/(m+1), steady-state deviation equals warming_rate
proj_kahn <- crossing(warming_scenarios, year = years_proj) %>%
  arrange(label, year) %>%
  group_by(label) %>%
  mutate(
    t = year - min(year),
    # Ramp linearly up to the steady-state scaled deviation over m_window years
    cum_t_tilde = pmin(warming_rate * t * scale_m, warming_rate),
    delta_g     = lr_pos * cum_t_tilde,
    gdp_no_cc   = 100 * (1 + g_base)^t,
    gdp_kahn    = 100 * cumprod(1 + g_base + delta_g),
    pct_diff    = (gdp_kahn / gdp_no_cc - 1) * 100
  ) %>%
  ungroup()

p3 <- ggplot(proj_kahn, aes(x = year, y = pct_diff, color = label, linetype = label)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  geom_line(linewidth = 1.2) +
  scale_color_manual(values = c(
    "Global (+0.04°C/yr benchmark)" = "black",
    setNames(c("darkorange3", "steelblue4", "firebrick"),
             warming_scenarios$label[warming_scenarios$iso3c != "GLB"])
  )) +
  scale_linetype_manual(values = c(
    "Global (+0.04°C/yr benchmark)" = "dashed",
    setNames(c("solid", "solid", "solid"),
             warming_scenarios$label[warming_scenarios$iso3c != "GLB"])
  )) +
  labs(
    title = "Kahn et al. (2021) Projected GDP per Capita Impact to 2100",
    subtitle = sprintf("Global benchmark (+0.04°C/yr) vs. historical country warming trends (m = %d yrs)", m_window),
    x = "Year",
    y = "GDP per Capita vs. Baseline (%)",
    color = "Scenario / Country",
    linetype = "Scenario / Country"
  ) +
  theme_minimal(base_size = 13) +
  theme(legend.position = "bottom") +
  guides(color = guide_legend(nrow = 2), linetype = guide_legend(nrow = 2))

print(p3)

```


---

## The mathematical intuition between level and growth effects

## Why This Matters: Level vs. Growth Effects in Climate Economics

A single question drives much of the debate in climate macroeconomics: **does warming hit the *level* of GDP, or does it slow the *growth rate* of GDP?** The calculus below illustrates why even small differences between these two mechanisms compound into dramatically different projections by 2100.

---

### 1. A One-Time Shift: Level Drop vs. Growth Drag

Consider a baseline economy where GDP per capita $Y(t)$ grows at a constant rate $g > 0$:

$$Y_0(t) = Y(0) e^{gt}$$

Now suppose a permanent warming shift hits at $t = 0$:

* **Level effect** (damage factor $D \in (0,1)$ reduces output once and for all):
  $$Y_L(t) = (1 - D) Y(0) e^{gt}$$
* **Growth effect** (damage reduces the annual growth rate by $\delta > 0$):
  $$Y_G(t) = Y(0) e^{(g - \delta)t}$$

Taking natural logs turns exponential curves into straight lines:

$$y_0(t) = \ln Y(0) + gt$$
$$y_L(t) = \ln(1 - D) + \ln Y(0) + gt$$
$$y_G(t) = \ln Y(0) + (g - \delta)t$$

Differentiating each with respect to time $t$ gives the instantaneous growth rate $\frac{dy}{dt} = \frac{1}{Y}\frac{dY}{dt}$:

$$\frac{dy_0}{dt} = g, \qquad \frac{dy_L}{dt} = g, \qquad \frac{dy_G}{dt} = g - \delta$$

Because $\ln(1 - D)$ is a constant, its derivative is zero:

* Under a **level effect**, $\frac{dy_L}{dt} - \frac{dy_0}{dt} = 0$. The economy drops to a lower parallel path, then resumes growing at the exact same rate $g$.
* Under a **growth effect**, $\frac{dy_G}{dt} - \frac{dy_0}{dt} = -\delta$. The slope of the economy flattens permanently.

---

### 2. How Tiny Growth Drags Compound Over Decades

Suppose warming rises linearly over $H$ years at a constant rate $b$ °C per year, so $T(t) - T(0) = bt$. If each additional 1°C of warming trims $\gamma > 0$ from the annual growth rate, the instantaneous drag at time $t$ is:

$$\Delta g(t) = -\gamma \big(T(t) - T(0)\big) = -\gamma b t$$

To find the **cumulative log-GDP loss** by year $H$, we integrate that drag over time:

$$\Delta y(H) = \int_0^H (-\gamma b t)\, dt = -\gamma b \left[\frac{t^2}{2}\right]_0^H = -\frac{1}{2}\gamma b H^2$$

Converting back to a percentage change in the *level* of GDP per capita gives:

$$\frac{Y(H) - Y_0(H)}{Y_0(H)} = e^{-\frac{1}{2}\gamma b H^2} - 1$$

To put real numbers on this: over $H = 75$ years (2025 to 2100) with $b = 0.04$ °C/yr ($+3.0^\circ\text{C}$ total warming) and a seemingly tiny drag of $\gamma = 0.002$ ($0.2$ percentage points per °C):

$$\Delta y(75) = -\frac{1}{2}(0.002)(0.04)(75)^2 = -0.225$$

$$e^{-0.225} - 1 \approx -0.2015 \quad (\mathbf{-20.1\%})$$

A fraction of a percentage point off annual growth compounds into **more than one-fifth of global output lost** by 2100.

---

### 3. Why Hot and Cold Countries Diverge (BHM 2015)

In Burke, Hsiang & Miguel (2015), temperature enters growth quadratically:

$$g(T) = \beta_1 T + \beta_2 T^2$$

with empirical estimates around $\beta_1 = 0.0127$ and $\beta_2 = -0.000487$. The first derivative gives the marginal effect of an extra $+1^\circ\text{C}$ of warming:

$$g'(T) = \beta_1 + 2\beta_2 T$$

Setting $g'(T^*) = 0$ locates the **optimal annual temperature**:

$$T^* = -\frac{\beta_1}{2\beta_2} = -\frac{0.0127}{2(-0.000487)} \approx \mathbf{13.04^\circ\text{C}}$$

Because the second derivative is negative everywhere—$g''(T) = 2\beta_2 = -0.000974 < 0$—the curve is strictly concave and $T^*$ is a global peak. As a result, the exact same $+1^\circ\text{C}$ of warming pushes countries in opposite directions depending on where they start:

* **Cold economy ($T = 5^\circ\text{C}$):**
  $$g'(5) = 0.0127 - 0.000974(5) = +0.00783 \quad (\mathbf{+0.78\text{ pp per }+1^\circ\text{C}})$$
* **Hot economy ($T = 25^\circ\text{C}$):**
  $$g'(25) = 0.0127 - 0.000974(25) = -0.01165 \quad (\mathbf{-1.17\text{ pp per }+1^\circ\text{C}})$$

---

### 4. The Crossover Point: Why Time Horizon Changes Everything

Over short horizons, a large level drop looks far worse than a tiny growth drag. Compare an immediate, permanent **10% level drop** ($D = 0.10$, so $\ln(1 - D) \approx -0.10536$) against a **0.3 pp/yr growth drag** ($\delta = 0.003$). They produce the exact same log-GDP loss at crossover time $t^*$:

$$\ln(1 - D) = -\delta t^* \implies t^* = -\frac{\ln(1 - D)}{\delta} = \frac{0.10536}{0.003} \approx \mathbf{35.1\text{ years}}$$

* For **$t < 35.1$ years**, the immediate level shock dominates.
* For **$t > 35.1$ years**, the growth effect overtakes it—and because it never stops compounding, *any* permanent growth drag $\delta > 0$ eventually surpasses *any* finite level loss $D < 1$.

---

### 5. What Happens If Warming Stabilizes?

In Nordhaus's DICE model, damages hit the *level* of output as a quadratic function of warming, $D(t) = \psi\big(\Delta T(t)\big)^2$. Under linear warming ($\Delta T(t) = bt$), total cumulative level damages over $[0, H]$ are:

$$\int_0^H \psi (bt)^2\, dt = \frac{1}{3}\psi b^2 H^3$$

By comparison, integrating the cumulative log loss from a growth-effect model ($\frac{1}{2}\gamma b t^2$) over $[0, H]$ yields:

$$\int_0^H \frac{1}{2}\gamma b t^2\, dt = \frac{1}{6}\gamma b H^3$$

While both scale with $H^3$ along a *rising* temperature path, they part ways dramatically the moment **warming stops** ($\Delta T(t) = \Delta T_{\max}$ constant):

* Under a **level effect (DICE)**, annual damages freeze at $\psi(\Delta T_{\max})^2$ and the economy resumes growing at its full baseline rate $g$.
* Under a **growth effect**, the annual growth drag freezes at $-\gamma \Delta T_{\max}$, meaning the gap between actual and baseline GDP continues to widen every single year forever.


## Diagnostic Visualizations: BHM (2015) vs. Kahn et al. (2021)

The four visualizations below connect the econometric regressions directly back to the data and the calculus. Each code block is designed to run using the primary objects already in your R environment (`x`, `bhm_mod`, `kahn_panel`, and `m_window`).

---

### 1. Where Real Countries Sit on the BHM Curve (with 95% CI Ribbon)

Rather than plotting only a point-estimate parabola, this visualization uses the variance–covariance matrix (`vcov(bhm_mod)`) to draw a **95% delta-method confidence band** around the estimated peak $T^*$. Overlaying real countries at their 2000–2023 population-weighted average temperatures shows both **statistical uncertainty** (wider bands in the tails) and why colder nations sit on the *upward* slope while hotter nations sit on the *downward* slope.

```r
# ==============================================================================
# 1. BHM RESPONSE CURVE WITH 95% CI RIBBON & REAL COUNTRY MARKERS
# ==============================================================================
# Extract coefficients and variance-covariance matrix from your fitted model
b_vec <- coef(bhm_mod)[c("temp", "I(temp^2)")]
V_mat <- vcov(bhm_mod)[c("temp", "I(temp^2)"), c("temp", "I(temp^2)")]
T_ref <- -b_vec[1] / (2 * b_vec[2])  # Estimated peak

# Build grid and compute delta-method standard errors relative to T_ref
curve_df <- tibble(T = seq(0, 30, by = 0.25)) %>%
  rowwise() %>%
  mutate(
    # Contrast vector: [T - T_ref, T^2 - T_ref^2]
    dT  = list(c(T - T_ref, T^2 - T_ref^2)),
    est = sum(unlist(dT) * b_vec) * 100,
    se  = sqrt(as.numeric(t(unlist(dT)) %*% V_mat %*% unlist(dT))) * 100,
    lo  = est - 1.96 * se,
    hi  = est + 1.96 * se
  ) %>%
  ungroup()

# Compute recent (2000–2023) population-weighted average temp for select countries
focus_iso <- c("NOR", "CAN", "GBR", "USA", "CHN", "BRA", "IND", "NGA")
country_pts <- x %>%
  filter(iso3c %in% focus_iso, year >= 2000) %>%
  group_by(iso3c) %>%
  summarise(T_avg = mean(temp_popw, na.rm = TRUE), .groups = "drop") %>%
  mutate(
    est = ((b_vec[1] * T_avg + b_vec[2] * T_avg^2) -
           (b_vec[1] * T_ref + b_vec[2] * T_ref^2)) * 100
  )

p_bhm_ci <- ggplot(curve_df, aes(x = T, y = est)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = "steelblue3", alpha = 0.25) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  geom_vline(xintercept = T_ref, linetype = "dotted", color = "firebrick") +
  geom_line(linewidth = 1.2, color = "steelblue4") +
  geom_point(data = country_pts, aes(x = T_avg, y = est), color = "firebrick", size = 3) +
  geom_text(data = country_pts, aes(x = T_avg, y = est, label = iso3c),
            vjust = -1.1, size = 3.2, fontface = "bold") +
  labs(
    title = "Estimated BHM Growth Response & Where Real Countries Sit",
    subtitle = sprintf("95%% delta-method CI relative to estimated optimum (%.1f°C); 2000–2023 country means", T_ref),
    x = "Annual Population-Weighted Temperature (°C)",
    y = "Growth Effect Relative to Optimum (percentage points)"
  ) +
  theme_minimal(base_size = 13)

print(p_bhm_ci)
```

---

### 2. Seeing the Kahn et al. Regressor: Temperature vs. Rolling Norm

Kahn et al. (2021)'s scaled deviation $\tilde{T}_{it}(m)$ becomes much more intuitive once you see the raw annual temperature plotted against its trailing $m$-year moving average. Red shading marks years warmer than the historical norm (driving $\theta^+$), while blue shading marks cooler-than-normal years (driving $\theta^-$).

```r
# ==============================================================================
# 2. VISUALIZING KAHN ET AL.'S TEMPERATURE NORM & DEVIATIONS
# ==============================================================================
kahn_vis <- kahn_panel %>%
  filter(iso3c %in% c("USA", "IND", "CHN")) %>%
  mutate(
    country_lbl = recode(iso3c, "USA" = "United States", "IND" = "India", "CHN" = "China")
  )

p_norms <- ggplot(kahn_vis, aes(x = year)) +
  geom_ribbon(
    aes(ymin = pmin(temp_popw, temp_norm), ymax = temp_popw),
    fill = "firebrick", alpha = 0.25
  ) +
  geom_ribbon(
    aes(ymin = temp_popw, ymax = pmax(temp_popw, temp_norm)),
    fill = "steelblue3", alpha = 0.25
  ) +
  geom_line(aes(y = temp_norm), color = "black", linetype = "dashed", linewidth = 0.9) +
  geom_line(aes(y = temp_popw), color = "grey20", linewidth = 0.6) +
  facet_wrap(~country_lbl, scales = "free_y", ncol = 1) +
  labs(
    title = sprintf("Observed Temperature vs. Trailing %d-Year Historical Norm", m_window),
    subtitle = "Red shading = warmer than norm (drives θ+); blue shading = cooler than norm (drives θ−)",
    x = "Year",
    y = "Temperature (°C)"
  ) +
  theme_minimal(base_size = 13)

print(p_norms)
```

---

### 3. Window-Length Sensitivity ($m = 10, 20, 30, 40$ Years)

In Kahn et al. (2021), the rolling norm window $m$ is a modeling choice. This plot compares how different window lengths alter what counts as "normal" for a single country: shorter windows chase recent weather and absorb warming rapidly, while longer windows anchor firmly to the cooler past.

```r
# ==============================================================================
# 3. SENSITIVITY TO ROLLING WINDOW LENGTH (m = 10, 20, 30, 40)
# ==============================================================================
target_iso <- "USA"  # Swap to "IND", "GBR", "CHN", etc.
m_grid <- c(10, 20, 30, 40)

m_sens_df <- map_dfr(m_grid, function(m) {
  x %>%
    filter(iso3c == target_iso) %>%
    arrange(year) %>%
    mutate(
      # Trailing m-year mean (lagged by 1 year)
      temp_norm = zoo::rollmean(lag(temp_popw, 1), k = m, fill = NA, align = "right"),
      m_label   = sprintf("m = %d years", m)
    )
}) %>%
  filter(!is.na(temp_norm), year >= 1995)

p_m_sens <- ggplot(m_sens_df, aes(x = year)) +
  geom_line(aes(y = temp_popw), color = "grey75", linewidth = 0.6) +
  geom_line(aes(y = temp_norm, color = m_label), linewidth = 1.1) +
  scale_color_viridis_d(option = "plasma", end = 0.85) +
  labs(
    title = sprintf("How the Rolling Norm Window (m) Changes What Counts as 'Normal' (%s)", target_iso),
    subtitle = "Grey = observed annual temp; colored lines = trailing m-year average",
    x = "Year",
    y = "Population-Weighted Temperature (°C)",
    color = "Window Length"
  ) +
  theme_minimal(base_size = 13) +
  theme(legend.position = "bottom")

print(p_m_sens)
```

---

### 4. Marginal Growth Effect Curve: $g'(T)$ (The Derivative Plot)

Plotting the **first derivative** of the BHM quadratic curve, $g'(T) = \hat{\beta}_1 + 2\hat{\beta}_2 T$, connects the calculus walkthrough straight back to the empirical estimates. The curve crosses zero at the optimal temperature $T^*$, and the 95% confidence band highlights where marginal effects are statistically indistinguishable from zero.

```r
# ==============================================================================
# 4. MARGINAL GROWTH EFFECT g'(T) WITH 95% CI & COUNTRY MARKERS
# ==============================================================================
b_vec <- coef(bhm_mod)[c("temp", "I(temp^2)")]
V_mat <- vcov(bhm_mod)[c("temp", "I(temp^2)"), c("temp", "I(temp^2)")]
T_ref <- -b_vec[1] / (2 * b_vec[2])

deriv_df <- tibble(T = seq(0, 30, by = 0.25)) %>%
  rowwise() %>%
  mutate(
    # Gradient of g'(T) = b1 + 2*b2*T with respect to [b1, b2] is [1, 2*T]
    grad = list(c(1, 2 * T)),
    est  = sum(unlist(grad) * b_vec) * 100,
    se   = sqrt(as.numeric(t(unlist(grad)) %*% V_mat %*% unlist(grad))) * 100,
    lo   = est - 1.96 * se,
    hi   = est + 1.96 * se
  ) %>%
  ungroup()

focus_iso <- c("NOR", "CAN", "GBR", "USA", "CHN", "BRA", "IND", "NGA")
country_deriv <- x %>%
  filter(iso3c %in% focus_iso, year >= 2000) %>%
  group_by(iso3c) %>%
  summarise(T_avg = mean(temp_popw, na.rm = TRUE), .groups = "drop") %>%
  mutate(est = (b_vec[1] + 2 * b_vec[2] * T_avg) * 100)

p_deriv <- ggplot(deriv_df, aes(x = T, y = est)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = "darkorange2", alpha = 0.2) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey45") +
  geom_vline(xintercept = T_ref, linetype = "dotted", color = "firebrick") +
  geom_line(linewidth = 1.2, color = "darkorange3") +
  geom_point(data = country_deriv, aes(x = T_avg, y = est), color = "steelblue4", size = 3) +
  geom_text(data = country_deriv, aes(x = T_avg, y = est, label = iso3c),
            vjust = -1.1, size = 3.2, fontface = "bold") +
  labs(
    title = "Marginal Effect of +1°C on Annual GDP Growth: g'(T)",
    subtitle = sprintf("First derivative of the BHM quadratic curve; crosses zero at T* = %.1f°C", T_ref),
    x = "Annual Population-Weighted Temperature (°C)",
    y = "Δ Growth Rate per +1°C (percentage points)"
  ) +
  theme_minimal(base_size = 13)

print(p_deriv)
```



## Further Reading & Data Links

* **World Bank API / Indicators:** [data.worldbank.org](https://data.worldbank.org/)
* **NASA GISTEMP v4 Temperature Data:** [data.giss.nasa.gov/gistemp](https://data.giss.nasa.gov/gistemp/)
* **DICE Model Documentation (Nordhaus):** [williamnordhaus.com/dicerice-models](https://williamnordhaus.com/dicerice-models)
* **Weitzman (2012) — *Environmental and Resource Economics*:** [GHG Targets as Insurance Against Catastrophic Climate Damages](https://doi.org/10.1007/s10640-012-9577-z)
* **Howard & Sterner (2017) — *Environmental and Resource Economics*:** [Few and Not So Far Between: A Meta-analysis of Climate Damage Estimates](https://doi.org/10.1007/s10640-017-0166-z)
* **Burke, Hsiang & Miguel (2015) — *Nature*:** [Global non-linear effect of temperature on economic production](https://www.nature.com/articles/nature15725) | [Replication Data (Stanford Digital Repository)](https://purl.stanford.edu/wb587wt4560)

