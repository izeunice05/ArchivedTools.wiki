Description: Data-driven dietary score (DDS) derivation and multi-ancestry dietary network analysis

Author: Eunice Lee

Date: 8/27/2026

Multi-ancestry TreeSHAP variable selection and Gaussian Graphical Model (GGM) analysis of dietary predictors of BMI in MEC, across five ancestry-stratified groups (Black, Japanese American, Latino, Native Hawaiian, White). Full analysis scripts live under R/ in this repo; this page documents the methodology and key decisions, with representative code for each step.

Part I. Model Selection: Random Forest vs. Gradient Boosting

[#part-i-model-selection-random-forest-vs-gradient-boosting](https://github.com/izeunice05/ArchivedTools/wiki/Diet-Score/_edit#part-i-model-selection-random-forest-vs-gradient-boosting)

The original DDS pipeline used Random Forest (ranger), fixed at 500 trees, with no validation-based tuning. To determine whether a better-performing model existed, LightGBM and XGBoost were compared against RF on identical train/validation/test splits, with early stopping (validation-based, not a fixed tree count) for both boosting models.

```r
# Identical split across all three models being compared
set.seed(2021)
val_idx <- sample(nrow(train_data), size = floor(0.15 * nrow(train_data)))
x_tr <- train_data[-val_idx, ]; x_val <- train_data[val_idx, ]

model <- lgb.train(
  params = list(objective = "regression", metric = "rmse",
                num_leaves = 31, learning_rate = 0.05,
                feature_fraction = 0.8, bagging_fraction = 0.8, bagging_freq = 5),
  data = lgb.Dataset(x_tr, label = y_tr), nrounds = 2000,
  valids = list(valid = lgb.Dataset.create.valid(dtr, x_val, y_val)),
  early_stopping_rounds = 50, verbose = -1
)

```
<html>
<body>
<!--StartFragment--><p dir="ltr"><strong>Result: LightGBM and XGBoost both outperformed RF by 23-39% relative test R^2, consistently across all 5 ancestry groups</strong> (RF was never tuned/early-stopped in the original pipeline, so a validation-tuned RF ablation was also run to confirm this wasn't purely a tuning artifact -- see <code>R/04_rf_tuning_ablation/</code>). LightGBM and XGBoost performed similarly to each other (neither consistently won); LightGBM was selected as the primary model going forward, mainly for speed given TreeSHAP's computational cost (see Part II).</p>

<div dir="ltr">
Group | RF R^2 | LightGBM R^2 | XGBoost R^2
-- | -- | -- | --
Black | 0.127 | 0.160 | 0.156
Japanese Am. | 0.116 | 0.159 | 0.158
Latino | 0.092 | 0.119 | 0.120
Native Hawaiian | 0.141 | 0.176 | 0.177
White | 0.157 | 0.217 | 0.216

</div>

<p dir="ltr">Full script: <code>R/02_model_comparison/model_comparison_pipeline.R</code></p>

<h3 dir="ltr">Part II. LightGBM + TreeSHAP Variable Importance</h3>

<p dir="ltr"><a href="#part-ii-lightgbm--treeshap-variable-importance">#part-ii-lightgbm--treeshap-variable-importance</a></p>

<p dir="ltr">Two model structures, per the original DDS design: (a) 5 ancestry-stratified models (diet variables only, ~523 predictors), and (b) 1 pooled model across all groups with ethnicity included as a dummy-encoded covariate.</p><!--EndFragment-->
</body>
</html>Result: LightGBM and XGBoost both outperformed RF by 23-39% relative test R^2, consistently across all 5 ancestry groups (RF was never tuned/early-stopped in the original pipeline, so a validation-tuned RF ablation was also run to confirm this wasn't purely a tuning artifact -- see R/04_rf_tuning_ablation/). LightGBM and XGBoost performed similarly to each other (neither consistently won); LightGBM was selected as the primary model going forward, mainly for speed given TreeSHAP's computational cost (see Part II).

Group	RF R^2	LightGBM R^2	XGBoost R^2
Black	0.127	0.160	0.156
Japanese Am.	0.116	0.159	0.158
Latino	0.092	0.119	0.120
Native Hawaiian	0.141	0.176	0.177
White	0.157	0.217	0.216

Full script: R/02_model_comparison/model_comparison_pipeline.R

Part II. LightGBM + TreeSHAP Variable Importance

[#part-ii-lightgbm--treeshap-variable-importance](https://github.com/izeunice05/ArchivedTools/wiki/Diet-Score/_edit#part-ii-lightgbm--treeshap-variable-importance)

Two model structures, per the original DDS design: (a) 5 ancestry-stratified models (diet variables only, ~523 predictors), and (b) 1 pooled model across all groups with ethnicity included as a dummy-encoded covariate.

```r
library(treeshap)

unified <- lightgbm.unify(model, shap_features)
shaps <- treeshap(unified, shap_features)

shap_importance <- data.frame(
  variable = colnames(shaps$shaps),
  mean_abs_shap = colMeans(abs(as.matrix(shaps$shaps))),  # global importance ranking
  mean_shap = colMeans(as.matrix(shaps$shaps))             # signed -> direction of effect
)

```



For the pooled model, ethnicity is one-hot dummy-encoded (eth_black, eth_latino, eth_japanese, eth_hawaiian, eth_white -- all 5 groups get their own dummy, no implicit reference category, since tree models don't need one the way linear regression does):

```
train_data <- train_data %>% mutate(
  eth_black    = ifelse(Q1_eth == "B", 1, 0),
  eth_latino   = ifelse(Q1_eth == "L", 1, 0),
  eth_japanese = ifelse(Q1_eth == "J", 1, 0),
  eth_hawaiian = ifelse(Q1_eth == "H", 1, 0),
  eth_white    = ifelse(Q1_eth == "W", 1, 0)
) %>% select(-Q1_eth)

```




Full script: R/03_lightgbm_primary/01_fit_shap.R


Part III. Redundancy Correction

[#part-iii-redundancy-correction](https://github.com/izeunice05/ArchivedTools/wiki/Diet-Score/_edit#part-iii-redundancy-correction)

Roughly half of the ~523 dietary variables are pairwise correlated (|r| > 0.7) with at least one other variable in the panel -- e.g. multiple derived meat-fat/protein variables, or several individual food items that track the same underlying consumption pattern. Left uncorrected, TreeSHAP spreads importance across correlated duplicates, inflating how many "important" variables a category appears to have without reflecting genuinely independent signal.

Variables are hierarchically clustered by correlation distance (1 - |r|), cut at height 0.3 (equivalent to |r| = 0.7), and only the highest-SHAP representative per cluster is kept:

```

cor_mat <- cor(numeric_predictors, use = "pairwise.complete.obs")
hc <- hclust(as.dist(1 - abs(cor_mat)), method = "average")
clusters <- cutree(hc, h = 0.3)

# keep only the top-SHAP variable per cluster
shap_df %>% arrange(desc(mean_abs_shap)) %>%
  group_by(cluster_id) %>% slice(1) %>% ungroup()

```

Full script: R/03_lightgbm_primary/02_nonredundant.R

Part IV. Sensitivity Analyses

[#part-iv-sensitivity-analyses](https://github.com/izeunice05/ArchivedTools/wiki/Diet-Score/_edit#part-iv-sensitivity-analyses)

Total caloric intake. Diet soda's SHAP importance is largely independent of total calories (Q1_calories) in most groups (+/- ~2-23% when calories removed from the model); two variables (low-calorie dressings in White, sugar substitute in Native Hawaiian) showed evidence of being partly calorie proxies (+55-95% importance increase when calories removed) and are flagged with a confounding caveat wherever discussed.

Recruitment site (location_hi: Hawaii vs. LA). This matters specifically because MEC's two recruitment sites are not ethnicity-neutral: Native Hawaiian participants were recruited almost entirely from Hawaii, Black and Latino participants almost entirely from LA. This means ethnicity and recruitment site are confounded by cohort design for those three groups -- there is not enough within-group site variation to statistically separate "ethnicity effect" from "local food environment effect." Japanese American and White participants were recruited at both sites in meaningful numbers, so the sensitivity check is well-powered and interpretable for those two groups specifically.


```
# Same model, with vs. without location_hi as a predictor -- compare SHAP shift
with_location    <- fit_and_shap(train_data, tracked_vars)
without_location <- fit_and_shap(train_data %>% select(-location_hi), tracked_vars)
pct_change <- 100 * (without_location$mean_abs_shap - with_location$mean_abs_shap) /
                     with_location$mean_abs_shap

```
Findings:

Diet soda: robust to site removal in all 5 groups (<=1.3% change) -- independent confirmation of a real, standalone signal (also independent of total calories -- see above).
Meat fat: substantially site-entangled in Japanese American (+101.5%) and White (+79.1%) -- the two well-powered groups. Native Hawaiian's own large shift (+151.2%) is likely underpowered given minimal within-group site variance and should not be over-interpreted.
Pooled model: eth_japanese (the single largest predictor in the pooled model, ranked #1 by SHAP, well ahead of diet soda) is essentially unaffected by removing location_hi (-1.6%) -- a well-powered, trustworthy null result given Japanese American participants' meaningful presence at both sites. eth_black (+27.7%) and eth_latino (+76.0%) both shift substantially, but these estimates are underpowered by the same single-site-recruitment structure noted above.

Practical implication: dietary findings distinctive to Native Hawaiian, Black, or Latino participants (e.g. taro/poi in Native Hawaiian) cannot be fully attributed to ethnicity vs. shared local food environment with the current cohort design. This is stated as a limitation, not something correctable within this dataset.

Full script: R/confounding_checks/location_sensitivity_check.R

Part V. Gaussian Graphical Models (GGM): Energy-Adjusted Food Co-consumption Networks

[#part-v-gaussian-graphical-models-ggm-energy-adjusted-food-co-consumption-networks](https://github.com/izeunice05/ArchivedTools/wiki/Diet-Score/_edit#part-v-gaussian-graphical-models-ggm-energy-adjusted-food-co-consumption-networks)

A GGM characterizes direct (partial-correlation) relationships between foods, independent of shared correlation with every other food in the model -- distinct from, and complementary to, the SHAP importance ranking above, which answers "which foods predict BMI" rather than "how do these foods relate to each other."

Node selection: the top-50/100 SHAP-ranked, deduplicated dietary variables per group (Part II-III output) become network node candidates. BMI itself is never a node -- it was the model outcome, never a predictor, so it cannot appear in a SHAP importance list or a GGM node list by construction. The network describes structure among BMI-relevant foods, not a BMI-predictive relationship itself.

Energy adjustment: total caloric intake is a common driver of nearly every food variable simultaneously (eating more overall inflates correlation across the whole panel, independent of any real dietary pattern). Each node variable is residualized on Q1_calories (Willett residual method) before the correlation matrix is computed -- this is the standard nutritional-epidemiology approach, applied here to the network's inputs, distinct from the location/calorie sensitivity checks in Part IV which concern the SHAP importance ranking.

```
residual_data <- as.data.frame(lapply(node_data, function(col) {
  residuals(lm(col ~ calories))
}))

cor_mat_adj <- cor(residual_data)
net_adj <- qgraph::EBICglasso(cor_mat_adj, n = nrow(residual_data), gamma = 0.5)

```

Both the raw and energy-adjusted networks are estimated, so the edge-density reduction from adjustment can be reported directly as evidence the calorie-confounding concern was addressed, not just asserted.

Network estimation: graphical lasso (L1-penalized precision matrix), with the regularization strength selected by Extended BIC (EBIC, gamma = 0.5) -- balances sparsity against fit better than standard BIC in this high-dimensional setting.

Centrality: degree (hub foods, strongly connected overall) and betweenness (bridge foods, connecting otherwise-separate parts of the diet pattern) are computed on the signed network.

Community detection: Louvain modularity, run on |edge weight| since modularity is only defined for non-negative weights (standard practice, e.g. the EGA package) -- the network and centrality measures stay fully signed; only module assignment loses the sign distinction between foods that are co-consumed vs. substituted for each other.

Cross-group comparison: the Network Comparison Test (NetworkComparisonTest package), pairwise across all 5 groups, tests both global strength invariance (overall connectivity) and network structure invariance (the pattern of edges), with Benjamini-Hochberg correction across the 10 pairwise comparisons.

Full scripts: R/04_ggm/01_node_prep.R through R/04_ggm/04_plots.R
