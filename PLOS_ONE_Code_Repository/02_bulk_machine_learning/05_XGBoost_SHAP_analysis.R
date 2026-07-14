library(xgboost)
library(SHAPforxgboost)

# 特征矩阵（16基因）
X <- as.matrix(expr_t[, colnames(expr_t) != "group"])

# 标签变量（分类：0=正常，1=OA）
y <- as.numeric(as.character(expr_t$group))


set.seed(123)
xgb_model <- xgboost(
  data = X,
  label = y,
  objective = "binary:logistic",
  nrounds = 100,
  verbose = 0
)

shap_values <- shap.values(xgb_model = xgb_model, X_train = X)
shap_long <- shap.prep(shap_contrib = shap_values$shap_score, X_train = X)

shap.plot.dependence(
  shap_long,
  x = "CYBA",          # 基因名
  color_feature = "CYBA"  # 按其自身表达着色
)