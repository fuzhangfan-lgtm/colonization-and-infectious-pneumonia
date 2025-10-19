library(pROC)

# 1. 读取数据
data <- read.table("combined_data.txt", header = TRUE, sep = "\t")

# 2. 构建ROC对象
roc_rf <- roc(data$status, data$fr_pred, ci = TRUE)
roc_lr <- roc(data$status, data$lr_pred, ci = TRUE)

# 3. 输出AUC和95%置信区间
cat("随机森林 AUC:", auc(roc_rf), "95%CI:", ci(roc_rf), "\n")
cat("逻辑回归 AUC:", auc(roc_lr), "95%CI:", ci(roc_lr), "\n")

# 4. 绘图对比
plot(roc_rf, col = "#1f77b4", lwd = 2, main = "随机森林 vs 逻辑回归")
plot(roc_lr, col = "#ff7f0e", lwd = 2, add = TRUE)
legend("bottomright",
       legend = c(paste0("随机森林 (AUC=", round(auc(roc_rf), 3), ")"),
                  paste0("逻辑回归 (AUC=", round(auc(roc_lr), 3), ")")),
       col = c("#1f77b4", "#ff7f0e"), lwd = 2)

# 5. DeLong检验
roc_compare <- roc.test(roc_rf, roc_lr, method = "delong")
print(roc_compare)
