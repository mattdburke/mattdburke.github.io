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

# Replicating Classic Climate Economics Models in R: Damage Functions & Growth Regressions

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
countries <- c("NOR", "CAN", "GBR", "USA", "FRA", "JPN", "CHN",
               "ESP", "MEX", "BRA", "IND", "NGA", "IDN", "EGY")

gdp_panel <- WDI(
  country = countries,
  indicator = c("gdp_pc_growth" = "NY.GDP.PCAP.KD.ZG"),
  start = 1961,
  end = 2023
) %>%
  select(iso3c, country, year, gdp_pc_growth) %>%
  mutate(growth = gdp_pc_growth / 100) %>%
  drop_na()

# ==============================================================================
# 2. PAIR WITH TEMPERATURE & PRECIPITATION DATA
# ==============================================================================
# Synthetic weather placeholder centered on realistic country baselines.
# Replace with real BHM(2015) / CRU TS data for exact empirical replication.
set.seed(42)
baseline_temps <- tibble(
  iso3c = countries,
  base_temp = c(1.5, -5.0, 9.0, 12.0, 11.5, 11.0, 7.0,
                14.5, 21.0, 25.0, 24.5, 27.0, 26.0, 22.5),
  base_prec = c(1400, 500, 1200, 700, 860, 1600, 650,
                630, 750, 1700, 1080, 1150, 2700, 50)
)

panel_data <- gdp_panel %>%
  left_join(baseline_temps, by = "iso3c") %>%
  mutate(
    t = year - 1961,
    temp = base_temp + 0.02 * t + rnorm(n(), 0, 0.7),
    prec = pmax(10, base_prec + rnorm(n(), 0, 120)),
    # Inject BHM-style concave signal (~13°C optimum) for demonstration
    bhm_signal = 0.0127 * (temp - base_temp) - 0.000487 * (temp^2 - base_temp^2),
    growth_demo = growth + bhm_signal
  )

# ==============================================================================
# 3. ESTIMATE BHM (2015) QUADRATIC PANEL REGRESSION (fixest)
# ==============================================================================
bhm_mod <- feols(
  growth_demo ~ temp + I(temp^2) + prec + I(prec^2) |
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

---

## Further Reading & Data Links

* **World Bank API / Indicators:** [data.worldbank.org](https://data.worldbank.org/)
* **NASA GISTEMP v4 Temperature Data:** [data.giss.nasa.gov/gistemp](https://data.giss.nasa.gov/gistemp/)
* **DICE Model Documentation (Nordhaus):** [williamnordhaus.com/dicerice-models](https://williamnordhaus.com/dicerice-models)
* **Weitzman (2012) — *Environmental and Resource Economics*:** [GHG Targets as Insurance Against Catastrophic Climate Damages](https://doi.org/10.1007/s10640-012-9577-z)
* **Howard & Sterner (2017) — *Environmental and Resource Economics*:** [Few and Not So Far Between: A Meta-analysis of Climate Damage Estimates](https://doi.org/10.1007/s10640-017-0166-z)
* **Burke, Hsiang & Miguel (2015) — *Nature*:** [Global non-linear effect of temperature on economic production](https://www.nature.com/articles/nature15725) | [Replication Data (Stanford Digital Repository)](https://purl.stanford.edu/wb587wt4560)