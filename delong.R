# 加载所需包
library(dplyr)
library(pROC)
library(ggplot2)
library(broom)
train_data <- read.table("train_data.txt", 
                        header = TRUE,     # 第一行为列名
                        sep = "\t",        # 以制表符分隔
                        stringsAsFactors = FALSE)
# ===============================
# 1. 建立多元逻辑回归模型
# ===============================
model <- glm(status ~ wbc + neut + ph, 
             data = train_data, 
             family = binomial,
             na.action = na.exclude)

# 查看模型摘要
summary(model)

# 计算 OR 和 95% CI
exp(cbind(OR = coef(model), confint(model)))

# ===============================
# 2. 模型预测与 ROC 曲线（训练集）
# ===============================
pred_prob <- predict(model, type = "response")
train_data <- cbind(train_data, 
                    pred_prob)

roc_train <- roc(train_data$status, train_data$pred_prob)
auc_train <- auc(roc_train)
cat("训练集 AUC:", auc_train, "\n")

# 绘制 ROC 曲线
plot(roc_train, col = "#1f77b4", lwd = 2, main = paste("ROC (Train), AUC =", round(auc_train,3)))

# ===============================
# 3. 外部验证（验证队列）
# ===============================
test_data$pred_prob <- predict(model, newdata = test_data, type = "response")

roc_test <- roc(test_data$status, test_data$pred_prob)
auc_test <- auc(roc_test)
cat("验证集 AUC:", auc_test, "\n")

plot(roc_test, col = "#ff7f0e", lwd = 2, main = paste("ROC (Test), AUC =", round(auc_test,3)))

# ===============================
# 4. 输出回归结果表格
# ===============================
result_table <- tidy(model, conf.int = TRUE, exponentiate = TRUE)
result_table <- result_table %>%
  rename(OR = estimate,
         `2.5% CI` = conf.low,
         `97.5% CI` = conf.high,
         P_value = p.value)

print(result_table)