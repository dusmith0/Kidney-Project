# Ordinal Modeling of Chronic Kidney Disease (CKD) Stage

A Bayesian ordinal logistic regression analysis predicting Chronic Kidney Disease (CKD) stages (Stages 1–5) using clinical and laboratory biomarkers from a patient cohort in Bangladesh. 

---

## 📋 Project Overview

Chronic Kidney Disease (CKD) is an irreversible condition that progresses across five distinct clinical stages based on estimated Glomerular Filtration Rate (eGFR). Treating CKD staging as a binary outcome loses valuable clinical granularity, whereas modeling the ordered progression provides clearer insight into risk factors driving disease severity.

This repository implements a **Bayesian Proportional-Odds Cumulative Logit Model** using `brms` (Stan) in R to:
1. Screen 21 candidate clinical and laboratory predictors using **Regularized Horseshoe Priors**.
2. Compare reduced candidate models via **Leave-One-Out Cross-Validation (LOO-CV)**.
3. Incorporate **literature-informed Gaussian priors** alongside uninformative and heavy-tailed sensitivity checks.
4. Benchmark Bayesian parameter estimates against a classical frequentist `MASS::polr` proportional-odds model.
5. Extend the baseline model with a **Hierarchical Prior structure**  to pool information across discrete serum sodium (`sod`) clinical tiers.

---

## 📂 Repository Contents

* **`CKD_Bayesian_Analysis_v4_clean_HTML.html`**: Rendered R Markdown analysis notebook containing the complete workflow—data preprocessing, exploratory data analysis (EDA), VIF multicollinearity checks, regularized horseshoe screening, candidate model comparisons, prior sensitivity analysis, posterior predictive checks, and NIMBLE hierarchical modeling.
* **`CKD.pdf`**: Final written project report detailing the statistical methodology, literature-derived prior specifications, posterior inference, model diagnostics, and clinical interpretations.
* **`CKD Presentation Update.pdf`**: Beamer presentation slides summarizing the motivation, data preprocessing pipeline, horseshoe variable selection, LOO model comparison, and hierarchical sodium modeling results.

---

## 📊 Dataset Summary

* **Source:** Bangladesh Chronic Kidney Disease (CKD) patient dataset (`n = 200` / `199` complete observations after data cleaning).
* **Response Variable:** `stage` — Ordered categorical variable representing CKD Stages 1 through 5 (`s1` < `s2` < `s3` < `s4` < `s5`).
* **Key Selected Predictors:**
  * `bu`: Blood urea (standardized continuous)
  * `htn`: Hypertension status (binary indicator)
  * `sod`: Serum sodium categorized into clinical severity tiers (`sod0`–`sod3`)
  * `pcv`: Packed cell volume (standardized continuous)
  * `age`: Patient age in years (standardized continuous)

---

## 🔬 Methodology & Key Findings

1. **Variable Selection & Model Comparison:**
   * Fitted a full 21-predictor model with regularized horseshoe priors to shrink noise covariates toward zero.
   * Evaluated four reduced candidate models (`Model A` through `Model D`) using PSIS-LOO (`loo_compare`). **Model D** (`stage ~ htn + age + pcv + sod(linear)`) achieved optimal predictive accuracy and parsimony.
2. **Primary Risk Factors:**
   * Elevated **blood urea (`bu`)**, presence of **hypertension (`htn`)**, and mild-to-moderate **hyponatremia (`sod1`)** substantially increase the cumulative log-odds of being in a more advanced CKD stage.
   * Higher **packed cell volume (`pcv`)** exhibits a strong protective effect (lower odds of advanced CKD stage).
3. **Prior Sensitivity & Diagnostics:**
   * Posterior distributions remained stable across informative literature-based priors, weakly informative priors, and Student-$t$ priors, confirming strong likelihood dominance.
   * MCMC diagnostics showed well-mixed chains and strong posterior predictive calibration across all five stages.
4. **Hierarchical Sodium Extension (`NIMBLE`):**
   * Modeled serum sodium tier effects (`sod1`, `sod2`, `sod3`) using a shared hierarchical variance component ($\sigma_{\text{sod}} \sim \text{Half-Normal}(0, 0.5)$) to allow prior distributions for the variance of sod. Interestingly, sod1 remained significant, but increased serum sodium levels do not contribute to higher CKD stages. 

---
## :bar_chart: Visuals

![Correlation Matrix Heatmap](Images/Heatmap.png)
![Ordinal Covariate Distributions](Images/Hist.png)
![Discrete Covariate Boxplots](Images/Descrete_boxplots.png)
![Effect of PCV](Images/pcv.png)
![Effect of Age](Images/age.png)
![Model D Predictions](Images/Predict.png)


## 🛠️ Tech Stack & Dependencies

* **Language:** R
* **Bayesian Modeling & MCMC:** `brms`, `rstan`, `nimble`, `posterior`, `bayesplot`, `loo`
* **Frequentist Baseline & Diagnostics:** `MASS` (`polr`), `car` (VIF), `brant`
* **Data Wrangling & Visualization:** `tidyverse`, `ggplot2`, `corrplot`, `patchwork`, `kableExtra`


