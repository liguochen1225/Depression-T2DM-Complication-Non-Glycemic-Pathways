options(max.print=1000000) 
data<-read.csv("F:\\桌面\\manuscript\\UKB\\ukb_untianbu_table1.csv",header = TRUE)
missing_per_column <- sapply(data, function(x) sum(is.na(x)))
print(missing_per_column)

aa1 <- data[,c(20,25,27:30,40)]    #需要填补的变量
colnames(aa1)

aa1$ethic <- as.factor(aa1$ethic)   ##分类变量####
aa1$drink <- as.factor(aa1$drink)
aa1$smoking <- as.factor(aa1$smoking)   ##分类变量####
aa1$hypertension <- as.factor(aa1$hypertension)   ##分类变量####
aa1$activity <- as.factor(aa1$activity)   ##分类变量####
library(mice)
md.pattern(aa1)
a2 <- mice(aa1, method = 'rf',maxit=20,seed = 1234)
tianbu1 <- a2
tianbu2 <- complete(a2,action=1L)   #无缺失值第一组
tianbu3 <- apply(tianbu2,2,as.numeric)
tianbu4 <- cbind(data[,-c(20,25,27:30,40)],tianbu3)
colnames(tianbu4)
data<-tianbu4
any(is.na(data))

write.csv(data,file = "F:\\桌面\\tianbu—depre-gb.csv")




options(max.print=1000000) 
data<-read.csv("F:\\桌面\\manuscript\\UKB\\ukb_untianbu_cox.csv",header = TRUE)
missing_per_column <- sapply(data, function(x) sum(is.na(x)))
print(missing_per_column)

aa1 <- data[,c(29:31,35,37:40)]    #需要填补的变量
colnames(aa1)

aa1$ethic <- as.factor(aa1$ethic)   ##分类变量####
aa1$drink <- as.factor(aa1$drink)
aa1$smoking <- as.factor(aa1$smoking)   ##分类变量####
aa1$hypertension <- as.factor(aa1$hypertension)   ##分类变量####
aa1$activity <- as.factor(aa1$activity)   ##分类变量####
library(mice)
md.pattern(aa1)
a2 <- mice(aa1, method = 'rf',maxit=20,seed = 1234)
tianbu1 <- a2
tianbu2 <- complete(a2,action=1L)   #无缺失值第一组
tianbu3 <- apply(tianbu2,2,as.numeric)
tianbu4 <- cbind(data[,-c(29:31,35,37:40)],tianbu3)
colnames(tianbu4)
data<-tianbu4
any(is.na(data))
write.csv(data,file = "F:\\桌面\\manuscript\\UKB\\ukb_tianbu_cox.csv")

data<-read.csv("F:\\桌面\\manuscript\\UKB\\ukb_tianbu_cox.csv",header = TRUE)
library(survival)
model_HF <- coxph(Surv(HFtime,HF)~expo+age+sex+cvdfam+jiangzhi+duration+bmi+social+
                  as.factor(ethic)+as.factor(hypertension)+as.factor(drink)+as.factor(smoking)+as.factor(activity),data=data)
summary(model_HF)#
model_macro <- coxph(Surv(macrotime,macro)~expo+age+sex+cvdfam+jiangzhi+duration+bmi+social+
                    as.factor(ethic)+as.factor(hypertension)+as.factor(drink)+as.factor(smoking)+as.factor(activity),data=data)
summary(model_macro)#
model_micro <- coxph(Surv(microtime,micro)~expo+age+sex+cvdfam+jiangzhi+duration+bmi+social+
                    as.factor(ethic)+as.factor(hypertension)+as.factor(drink)+as.factor(smoking)+as.factor(activity),data=data)
summary(model_micro)#
model_cad <- coxph(Surv(cadtime,cad)~expo+age+sex+cvdfam+jiangzhi+duration+bmi+social+
                    as.factor(ethic)+as.factor(hypertension)+as.factor(drink)+as.factor(smoking)+as.factor(activity),data=data)
summary(model_cad)#
model_pad <- coxph(Surv(padtime,pad)~expo+age+sex+cvdfam+jiangzhi+duration+bmi+social+
                    as.factor(ethic)+as.factor(hypertension)+as.factor(drink)+as.factor(smoking)+as.factor(activity),data=data)
summary(model_pad)#
model_is <- coxph(Surv(istime,is)~expo+age+sex+cvdfam+jiangzhi+duration+bmi+social+
                     as.factor(ethic)+as.factor(hypertension)+as.factor(drink)+as.factor(smoking)+as.factor(activity),data=data)
summary(model_is)
model_DKD <- coxph(Surv(DKDtime,DKD)~expo+age+sex+cvdfam+jiangzhi+duration+bmi+social+
                    as.factor(ethic)+as.factor(hypertension)+as.factor(drink)+as.factor(smoking)+as.factor(activity),data=data)
summary(model_DKD)
model_eye <- coxph(Surv(eyetime,eye)~expo+age+sex+cvdfam+jiangzhi+duration+bmi+social+
                    as.factor(ethic)+as.factor(hypertension)+as.factor(drink)+as.factor(smoking)+as.factor(activity),data=data)
summary(model_eye)
model_shenjing <- coxph(Surv(shenjingtime,shenjing)~expo+age+sex+cvdfam+jiangzhi+duration+bmi+social+
                    as.factor(ethic)+as.factor(hypertension)+as.factor(drink)+as.factor(smoking)+as.factor(activity),data=data)
summary(model_shenjing)#



event_vars <- c("HF", "macro", "micro", "cad", "pad", "is", "DKD", "eye", "shenjing")
time_vars  <- paste0(event_vars, "time")
incidence_density <- sapply(seq_along(event_vars), function(i) {
  events <- sum(data[[event_vars[i]]] == 1, na.rm = TRUE)
  person_years <- sum(data[[time_vars[i]]], na.rm = TRUE) / 365.24
  (events / person_years) * 1000
})

result <- data.frame(
  Variable = event_vars,
  IncidenceDensity_per1000PY = incidence_density
)
result



#中介分析
str(data)
cat_vars <- c("sex","cvdfam","jiangzhi","ethic",
              "hypertension","drink","smoking","activity")
data[cat_vars] <- lapply(data[cat_vars], function(x) factor(x))
mval_glucose <- median(data$Glucose, na.rm = TRUE)
mval_HbA1c <- median(data$HbA1c, na.rm = TRUE)
library(CMAverse)
set.seed(1234)
model.med <- cmest(data = data,
                   model = "rb",
                   multimp = FALSE, 
                   exposure = 'expo', mediator = 'Glucose',
                   outcome = 'HFtime', event = 'HF',
                   EMint = FALSE, # 是否有暴露-中介交互作用
                   basec = c('age','sex','cvdfam','jiangzhi','duration','bmi','social','ethic','hypertension','drink','smoking','activity','fasting'), 
                   mreg = list("linear"), # 中介模型类型
                   mval = list(mval_glucose), # 中介变量参考值
                   yreg = "coxph", # 结局模型类型
                   estimation = "imputation", # 反事实插补结果
                   inference = "bootstrap", nboot = 100, boot.ci.type = "per")
summary(model.med)
results_med_signature <- summary(model.med)[["summarydf"]]
results_med_signature
model.med <- cmest(data = data,
                   model = "rb",
                   multimp = FALSE, 
                   exposure = 'expo', mediator = 'HbA1c',
                   outcome = 'HFtime', event = 'HF',
                   EMint = FALSE, # 是否有暴露-中介交互作用
                   basec = c('age','sex','cvdfam','jiangzhi','duration','bmi','social','ethic','hypertension','drink','smoking','activity','fasting'), 
                   mreg = list("linear"), # 中介模型类型
                   mval = list(mval_glucose), # 中介变量参考值
                   yreg = "coxph", # 结局模型类型
                   estimation = "imputation", # 反事实插补结果
                   inference = "bootstrap", nboot = 100, boot.ci.type = "per")
summary(model.med)
results_med_signature <- summary(model.med)[["summarydf"]]
results_med_signature
model.med <- cmest(data = data,
                   model = "rb",
                   multimp = FALSE, 
                   exposure = 'expo', mediator = 'kongzhi',
                   outcome = 'HFtime', event = 'HF',
                   EMint = FALSE, # 是否有暴露-中介交互作用
                   basec = c('age','sex','cvdfam','jiangzhi','duration','bmi','social','ethic','hypertension','drink','smoking','activity','fasting'), 
                   mreg = list("logistic"), # 中介模型类型
                   mval = list(1), # 中介变量参考值
                   yreg = "coxph", # 结局模型类型
                   estimation = "imputation", # 反事实插补结果
                   inference = "bootstrap", nboot = 100, boot.ci.type = "per")
summary(model.med)
results_med_signature <- summary(model.med)[["summarydf"]]
results_med_signature

library(haven)
data_meta <- read_sas("E:\\ukb\\metab.sas7bdat")
library(dplyr)
data_meta <- data_meta %>%
  select(n_eid,
         n_23400_0_0, n_23401_0_0, n_23402_0_0, n_23403_0_0, n_23404_0_0, n_23405_0_0, n_23406_0_0, n_23407_0_0,
         n_23408_0_0, n_23409_0_0, n_23410_0_0, n_23411_0_0, n_23412_0_0, n_23413_0_0, n_23414_0_0, n_23415_0_0,
         n_23416_0_0, n_23417_0_0, n_23418_0_0, n_23419_0_0, n_23420_0_0, n_23421_0_0, n_23422_0_0, n_23423_0_0,
         n_23424_0_0, n_23425_0_0, n_23426_0_0, n_23427_0_0, n_23428_0_0, n_23429_0_0, n_23430_0_0, n_23431_0_0,
         n_23432_0_0, n_23433_0_0, n_23434_0_0, n_23436_0_0, n_23437_0_0, n_23438_0_0, n_23439_0_0, n_23440_0_0,
         n_23442_0_0, n_23443_0_0, n_23444_0_0, n_23445_0_0, n_23446_0_0, n_23447_0_0, n_23448_0_0, n_23449_0_0,
         n_23450_0_0, n_23460_0_0, n_23461_0_0, n_23462_0_0, n_23463_0_0, n_23464_0_0, n_23465_0_0, n_23466_0_0,
         n_23467_0_0, n_23468_0_0, n_23469_0_0, n_23470_0_0, n_23471_0_0, n_23472_0_0, n_23473_0_0, n_23474_0_0,
         n_23475_0_0, n_23476_0_0, n_23477_0_0, n_23478_0_0, n_23479_0_0, n_23480_0_0, n_23481_0_0, n_23482_0_0,
         n_23483_0_0, n_23484_0_0, n_23485_0_0, n_23486_0_0, n_23487_0_0, n_23488_0_0, n_23489_0_0, n_23490_0_0,
         n_23491_0_0, n_23492_0_0, n_23493_0_0, n_23494_0_0, n_23495_0_0, n_23496_0_0, n_23497_0_0, n_23498_0_0,
         n_23499_0_0, n_23500_0_0, n_23501_0_0, n_23502_0_0, n_23503_0_0, n_23504_0_0, n_23505_0_0, n_23506_0_0,
         n_23507_0_0, n_23508_0_0, n_23509_0_0, n_23510_0_0, n_23511_0_0, n_23512_0_0, n_23513_0_0, n_23514_0_0,
         n_23515_0_0, n_23516_0_0, n_23517_0_0, n_23518_0_0, n_23519_0_0, n_23520_0_0, n_23521_0_0, n_23522_0_0,
         n_23523_0_0, n_23524_0_0, n_23525_0_0, n_23526_0_0, n_23527_0_0, n_23528_0_0, n_23529_0_0, n_23530_0_0,
         n_23531_0_0, n_23532_0_0, n_23533_0_0, n_23534_0_0, n_23535_0_0, n_23536_0_0, n_23537_0_0, n_23538_0_0,
         n_23539_0_0, n_23540_0_0, n_23541_0_0, n_23542_0_0, n_23543_0_0, n_23544_0_0, n_23545_0_0, n_23546_0_0,
         n_23547_0_0, n_23548_0_0, n_23549_0_0, n_23550_0_0, n_23551_0_0, n_23552_0_0, n_23553_0_0, n_23554_0_0,
         n_23555_0_0, n_23556_0_0, n_23557_0_0, n_23558_0_0, n_23559_0_0, n_23560_0_0, n_23561_0_0, n_23562_0_0,
         n_23563_0_0, n_23564_0_0, n_23565_0_0, n_23566_0_0, n_23567_0_0, n_23568_0_0, n_23569_0_0, n_23570_0_0,
         n_23571_0_0, n_23572_0_0, n_23573_0_0, n_23574_0_0, n_23575_0_0, n_23576_0_0, n_23577_0_0, n_23578_0_0)


colnames(data_meta)
data_daixie<-merge(data,data_meta,by="n_eid")
colnames(data_daixie)


# 如果代谢物数据里有0或负值
data_daixie[, 43:210] <- scale(log(data_daixie[, 43:210] + 1e-6))
#HF
coxmodel <- list()
for (i in 1:168) {
  coxmodel[[i]]<-  coxph(Surv(HFtime,HF)~data_daixie[,42+i]+age+sex+cvdfam+jiangzhi+duration+bmi+social+fasting+
                        as.factor(ethic)+as.factor(hypertension)+as.factor(drink)+as.factor(smoking)+as.factor(activity),data=data_daixie)
}
HR <- list()
for (i in 1:168) {
  HR[i]<-summary(coxmodel[[i]])[[8]][1]
}
low <- list()
for (i in 1:168) {
  low[i]<-summary(coxmodel[[i]])[[8]][35]
}
up <- list()
for (i in 1:168) {
  up[i]<-summary(coxmodel[[i]])[[8]][52]
}
p <- list()
for (i in 1:168) {
  p[i]<-summary(coxmodel[[i]])[[7]][69]
}
fdr<-p.adjust(p,method="BH")
my <- cbind(HR,low,up,p,fdr)
my
write.csv(my,file = "F:\\桌面\\idea\\HF_meta.csv")
#cad
coxmodel <- list()
for (i in 1:168) {
  coxmodel[[i]]<-  coxph(Surv(cadtime,cad)~data_daixie[,42+i]+age+sex+cvdfam+jiangzhi+duration+bmi+social+fasting+
                           as.factor(ethic)+as.factor(hypertension)+as.factor(drink)+as.factor(smoking)+as.factor(activity),data=data_daixie)
}
HR <- list()
for (i in 1:168) {
  HR[i]<-summary(coxmodel[[i]])[[8]][1]
}
low <- list()
for (i in 1:168) {
  low[i]<-summary(coxmodel[[i]])[[8]][35]
}
up <- list()
for (i in 1:168) {
  up[i]<-summary(coxmodel[[i]])[[8]][52]
}
p <- list()
for (i in 1:168) {
  p[i]<-summary(coxmodel[[i]])[[7]][69]
}
fdr<-p.adjust(p,method="BH")
my <- cbind(HR,low,up,p,fdr)
my
write.csv(my,file = "F:\\桌面\\idea\\cad_meta.csv")
#pad
coxmodel <- list()
for (i in 1:168) {
  coxmodel[[i]]<-  coxph(Surv(padtime,pad)~data_daixie[,42+i]+age+sex+cvdfam+jiangzhi+duration+bmi+social+fasting+
                           as.factor(ethic)+as.factor(hypertension)+as.factor(drink)+as.factor(smoking)+as.factor(activity),data=data_daixie)
}

HR <- list()
for (i in 1:168) {
  HR[i]<-summary(coxmodel[[i]])[[8]][1]
}
low <- list()
for (i in 1:168) {
  low[i]<-summary(coxmodel[[i]])[[8]][35]
}
up <- list()
for (i in 1:168) {
  up[i]<-summary(coxmodel[[i]])[[8]][52]
}
p <- list()
for (i in 1:168) {
  p[i]<-summary(coxmodel[[i]])[[7]][69]
}
fdr<-p.adjust(p,method="BH")
my <- cbind(HR,low,up,p,fdr)
my
write.csv(my,file = "F:\\桌面\\idea\\pad_meta.csv")
#shenjing
coxmodel <- list()
for (i in 1:168) {
  coxmodel[[i]]<-  coxph(Surv(shenjingtime,shenjing)~data_daixie[,42+i]+age+sex+cvdfam+jiangzhi+duration+bmi+social+fasting+
                           as.factor(ethic)+as.factor(hypertension)+as.factor(drink)+as.factor(smoking)+as.factor(activity),data=data_daixie)
}
HR <- list()
for (i in 1:168) {
  HR[i]<-summary(coxmodel[[i]])[[8]][1]
}
low <- list()
for (i in 1:168) {
  low[i]<-summary(coxmodel[[i]])[[8]][35]
}
up <- list()
for (i in 1:168) {
  up[i]<-summary(coxmodel[[i]])[[8]][52]
}
p <- list()
for (i in 1:168) {
  p[i]<-summary(coxmodel[[i]])[[7]][69]
}
fdr<-p.adjust(p,method="BH")
my <- cbind(HR,low,up,p,fdr)
my
write.csv(my,file = "F:\\桌面\\idea\\DN_meta.csv")

#depre-meta
xmmodel <- list()
for (i in 1:168) {
  xmmodel[[i]]<-  glm(data_daixie[,42+i]~expo+age+sex+cvdfam+jiangzhi+duration+bmi+social+fasting+
                         as.factor(ethic)+as.factor(hypertension)+as.factor(drink)+as.factor(smoking)+as.factor(activity),data=data_daixie)
}

xmbeta <- list()
for (i in 1:168) {
  xmbeta[i]<-summary(xmmodel[[i]])[[12]][2]
}
xmse <- list()
for (i in 1:168) {
  xmse[i]<-summary(xmmodel[[i]])[[12]][20]
}
xmp <- list()
for (i in 1:168) {
  xmp[i]<-summary(xmmodel[[i]])[[12]][56]
}
fdr<-p.adjust(xmp,method="BH")
xm <- cbind(xmbeta,xmse,xmp,fdr)
xm
write.csv(xm, file="depre_meta.csv")









#signature
library(glmnet)
X <- as.matrix(data_daixie[, 43:210]) 
y <- as.numeric(data_daixie$expo)   
cat("维度检查 - X:", dim(X), "y 长度:", length(y), "\n")
set.seed(1234)
cv_lasso <- cv.glmnet(X, y, alpha = 1, family = "binomial") 
coefficients <- coef(cv_lasso)
coef_se <- coef(cv_lasso, s = "lambda.min", exact = TRUE)
plot(cv_lasso)
title("Cross-Validation for LASSO (Logistic Regression)")
best_lambda <- cv_lasso$lambda.min
cat("最佳 lambda 值:", best_lambda, "\n")
final_model <- glmnet(X, y, alpha = 1, family = "binomial", lambda = best_lambda)
coefficients <- coef(final_model)
important_proteins <- coefficients[coefficients[, 1] != 0, , drop = FALSE]  # 只保留非零系数
print(important_proteins)
protein_names <- rownames(important_proteins)[rownames(important_proteins) != "(Intercept)"]
protein_names

important_df <- as.data.frame(as.matrix(important_proteins))
colnames(important_df) <- "coefficient"
important_df <- important_df[!rownames(important_df) == "(Intercept)", , drop = FALSE]
biomarkers <- rownames(important_df)
coefficients <- important_df$coefficient

print(data.frame(Biomarker = biomarkers, Coefficient = coefficients))

missing_vars <- setdiff(biomarkers, colnames(data_daixie))
if (length(missing_vars) > 0) {
  cat("警告: data数据集中缺少以下变量:\n")
  print(missing_vars)
} else {
  cat("data数据集中包含所有需要的标志物变量\n")
  data_daixie$weighted_score <- rowSums(
    sapply(seq_along(biomarkers), function(i) {
      coef_i <- coefficients[i]
      var_i <- biomarkers[i]
      coef_i * data_daixie[[var_i]]
    })
  )
  print(head(data_daixie[, c("weighted_score", biomarkers)], 10))
  print(summary(data_daixie$weighted_score))
}


library(survival)
model_macro <- coxph(Surv(macrotime,macro)~weighted_metabo_score+age+sex+cvdfam+jiangzhi+duration+bmi+social+
                       as.factor(ethic)+as.factor(hypertension)+as.factor(drink)+as.factor(smoking)+as.factor(activity),data=data_daixie)
summary(model_macro)#

model_cad <- coxph(Surv(cadtime,cad)~weighted_metabo_score+age+sex+cvdfam+jiangzhi+duration+bmi+social+
                     as.factor(ethic)+as.factor(hypertension)+as.factor(drink)+as.factor(smoking)+as.factor(activity),data=data_daixie)
summary(model_cad)#
model_pad <- coxph(Surv(padtime,pad)~weighted_metabo_score+age+sex+cvdfam+jiangzhi+duration+bmi+social+
                     as.factor(ethic)+as.factor(hypertension)+as.factor(drink)+as.factor(smoking)+as.factor(activity),data=data_daixie)
summary(model_pad)#
model_is <- coxph(Surv(istime,is)~weighted_metabo_score+age+sex+cvdfam+jiangzhi+duration+bmi+social+
                    as.factor(ethic)+as.factor(hypertension)+as.factor(drink)+as.factor(smoking)+as.factor(activity),data=data_daixie)
summary(model_is)
model_HF <- coxph(Surv(HFtime,HF)~weighted_metabo_score+age+sex+cvdfam+jiangzhi+duration+bmi+social+
                    as.factor(ethic)+as.factor(hypertension)+as.factor(drink)+as.factor(smoking)+as.factor(activity),data=data_daixie)
summary(model_HF)#
model_micro <- coxph(Surv(microtime,micro)~weighted_metabo_score+age+sex+cvdfam+jiangzhi+duration+bmi+social+
                       as.factor(ethic)+as.factor(hypertension)+as.factor(drink)+as.factor(smoking)+as.factor(activity),data=data_daixie)
summary(model_micro)#
model_DKD <- coxph(Surv(DKDtime,DKD)~weighted_metabo_score+age+sex+cvdfam+jiangzhi+duration+bmi+social+
                     as.factor(ethic)+as.factor(hypertension)+as.factor(drink)+as.factor(smoking)+as.factor(activity),data=data_daixie)
summary(model_DKD)
model_shenjing <- coxph(Surv(shenjingtime,shenjing)~weighted_metabo_score+age+sex+cvdfam+jiangzhi+duration+bmi+social+
                          as.factor(ethic)+as.factor(hypertension)+as.factor(drink)+as.factor(smoking)+as.factor(activity),data=data_daixie)
summary(model_shenjing)#
model_eye <- coxph(Surv(eyetime,eye)~weighted_metabo_score+age+sex+cvdfam+jiangzhi+duration+bmi+social+
                     as.factor(ethic)+as.factor(hypertension)+as.factor(drink)+as.factor(smoking)+as.factor(activity),data=data_daixie)
summary(model_eye)






#中介分析
str(data_daixie)
cat_vars <- c("sex","cvdfam","jiangzhi","ethic",
              "hypertension","drink","smoking","activity")
data_daixie[cat_vars] <- lapply(data_daixie[cat_vars], function(x) factor(x))
mval_weighted_metabo_score <- median(data_daixie$weighted_metabo_score, na.rm = TRUE)
library(CMAverse)
set.seed(1234)
model.med <- cmest(data = data_daixie,
                   model = "rb",
                   multimp = FALSE, 
                   exposure = 'expo', mediator = 'weighted_metabo_score',
                   outcome = 'macrotime', event = 'macro',
                   EMint = FALSE, # 是否有暴露-中介交互作用
                   basec = c('age','sex','cvdfam','jiangzhi','duration','bmi','social','ethic','hypertension','drink','smoking','activity','fasting'), 
                   mreg = list("linear"), # 中介模型类型
                   mval = list(mval_weighted_metabo_score), # 中介变量参考值
                   yreg = "coxph", # 结局模型类型
                   estimation = "imputation", # 反事实插补结果
                   inference = "bootstrap", nboot = 1000, boot.ci.type = "per")
summary(model.med)
results_med_signature <- summary(model.med)[["summarydf"]]
results_med_signature


model.med <- cmest(data = data_daixie,
                   model = "rb",
                   multimp = FALSE, 
                   exposure = 'expo', mediator = 'weighted_metabo_score',
                   outcome = 'HFtime', event = 'HF',
                   EMint = FALSE, # 是否有暴露-中介交互作用
                   basec = c('age','sex','cvdfam','jiangzhi','duration','bmi','social','ethic','hypertension','drink','smoking','activity','fasting'), 
                   mreg = list("linear"), # 中介模型类型
                   mval = list(mval_weighted_metabo_score), # 中介变量参考值
                   yreg = "coxph", # 结局模型类型
                   estimation = "imputation", # 反事实插补结果
                   inference = "bootstrap", nboot = 1000, boot.ci.type = "per")
summary(model.med)
results_med_signature <- summary(model.med)[["summarydf"]]
results_med_signature

model.med <- cmest(data = data_daixie,
                   model = "rb",
                   multimp = FALSE, 
                   exposure = 'expo', mediator = 'weighted_metabo_score',
                   outcome = 'cadtime', event = 'cad',
                   EMint = FALSE, # 是否有暴露-中介交互作用
                   basec = c('age','sex','cvdfam','jiangzhi','duration','bmi','social','ethic','hypertension','drink','smoking','activity','fasting'), 
                   mreg = list("linear"), # 中介模型类型
                   mval = list(mval_weighted_metabo_score), # 中介变量参考值
                   yreg = "coxph", # 结局模型类型
                   estimation = "imputation", # 反事实插补结果
                   inference = "bootstrap", nboot = 1000, boot.ci.type = "per")
summary(model.med)
results_med_signature <- summary(model.med)[["summarydf"]]
results_med_signature


model.med <- cmest(data = data_daixie,
                   model = "rb",
                   multimp = FALSE, 
                   exposure = 'expo', mediator = 'weighted_metabo_score',
                   outcome = 'padtime', event = 'pad',
                   EMint = FALSE, # 是否有暴露-中介交互作用
                   basec = c('age','sex','cvdfam','jiangzhi','duration','bmi','social','ethic','hypertension','drink','smoking','activity','fasting'), 
                   mreg = list("linear"), # 中介模型类型
                   mval = list(mval_weighted_metabo_score), # 中介变量参考值
                   yreg = "coxph", # 结局模型类型
                   estimation = "imputation", # 反事实插补结果
                   inference = "bootstrap", nboot = 1000, boot.ci.type = "per")
summary(model.med)
results_med_signature <- summary(model.med)[["summarydf"]]
results_med_signature


model.med <- cmest(data = data_daixie,
                   model = "rb",
                   multimp = FALSE, 
                   exposure = 'expo', mediator = 'weighted_metabo_score',
                   outcome = 'shenjingtime', event = 'shenjing',
                   EMint = FALSE, # 是否有暴露-中介交互作用
                   basec = c('age','sex','cvdfam','jiangzhi','duration','bmi','social','ethic','hypertension','drink','smoking','activity','fasting'), 
                   mreg = list("linear"), # 中介模型类型
                   mval = list(mval_weighted_metabo_score), # 中介变量参考值
                   yreg = "coxph", # 结局模型类型
                   estimation = "imputation", # 反事实插补结果
                   inference = "bootstrap", nboot = 100, boot.ci.type = "per")
summary(model.med)
results_med_signature <- summary(model.med)[["summarydf"]]
results_med_signature

model.med <- cmest(data = data_daixie,
                   model = "rb",
                   multimp = FALSE, 
                   exposure = 'expo', mediator = 'weighted_metabo_score',
                   outcome = 'istime', event = 'is',
                   EMint = FALSE, # 是否有暴露-中介交互作用
                   basec = c('age','sex','cvdfam','jiangzhi','duration','bmi','social','ethic','hypertension','drink','smoking','activity','fasting'), 
                   mreg = list("linear"), # 中介模型类型
                   mval = list(mval_weighted_metabo_score), # 中介变量参考值
                   yreg = "coxph", # 结局模型类型
                   estimation = "imputation", # 反事实插补结果
                   inference = "bootstrap", nboot = 1000, boot.ci.type = "per")
summary(model.med)
results_med_signature <- summary(model.med)[["summarydf"]]
results_med_signature

model.med <- cmest(data = data_daixie,
                   model = "rb",
                   multimp = FALSE, 
                   exposure = 'expo', mediator = 'weighted_metabo_score',
                   outcome = 'microtime', event = 'micro',
                   EMint = FALSE, # 是否有暴露-中介交互作用
                   basec = c('age','sex','cvdfam','jiangzhi','duration','bmi','social','ethic','hypertension','drink','smoking','activity','fasting'), 
                   mreg = list("linear"), # 中介模型类型
                   mval = list(mval_weighted_metabo_score), # 中介变量参考值
                   yreg = "coxph", # 结局模型类型
                   estimation = "imputation", # 反事实插补结果
                   inference = "bootstrap", nboot = 1000, boot.ci.type = "per")
summary(model.med)
results_med_signature <- summary(model.med)[["summarydf"]]
results_med_signature


model.med <- cmest(data = data_daixie,
                   model = "rb",
                   multimp = FALSE, 
                   exposure = 'expo', mediator = 'weighted_metabo_score',
                   outcome = 'DKDtime', event = 'DKD',
                   EMint = FALSE, # 是否有暴露-中介交互作用
                   basec = c('age','sex','cvdfam','jiangzhi','duration','bmi','social','ethic','hypertension','drink','smoking','activity','fasting'), 
                   mreg = list("linear"), # 中介模型类型
                   mval = list(mval_weighted_metabo_score), # 中介变量参考值
                   yreg = "coxph", # 结局模型类型
                   estimation = "imputation", # 反事实插补结果
                   inference = "bootstrap", nboot = 1000, boot.ci.type = "per")
summary(model.med)
results_med_signature <- summary(model.med)[["summarydf"]]
results_med_signature

model.med <- cmest(data = data_daixie,
                   model = "rb",
                   multimp = FALSE, 
                   exposure = 'expo', mediator = 'weighted_metabo_score',
                   outcome = 'eyetime', event = 'eye',
                   EMint = FALSE, # 是否有暴露-中介交互作用
                   basec = c('age','sex','cvdfam','jiangzhi','duration','bmi','social','ethic','hypertension','drink','smoking','activity','fasting'), 
                   mreg = list("linear"), # 中介模型类型
                   mval = list(mval_weighted_metabo_score), # 中介变量参考值
                   yreg = "coxph", # 结局模型类型
                   estimation = "imputation", # 反事实插补结果
                   inference = "bootstrap", nboot = 1000, boot.ci.type = "per")
summary(model.med)
results_med_signature <- summary(model.med)[["summarydf"]]
results_med_signature




library(haven)
data_olink <- read_sas("E:\\ukb\\olink.sas7bdat")
colnames(data_olink)
data_protein<-merge(data,data_olink,by="n_eid")
colnames(data_protein)



# 如果代谢物数据里有0或负值
data_protein[, 43:2962] <- scale(data_protein[, 43:2962])
library(dplyr)

data_protein <- data_protein %>%
  mutate(
    # 综合结局变量：任意一个事件为1则 vascular = 1，否则为0
    vascular = if_else(HF == 1 | micro == 1 | macro == 1, 1, 0),
    
    # 综合事件时间：当 vascular = 1 时取三个事件时间的最小值，否则取最大值
    vasculartime = if_else(
      vascular == 1,
      pmin(HFtime, microtime, macrotime, na.rm = TRUE),
      pmax(HFtime, microtime, macrotime, na.rm = TRUE)
    )
  )
model<- coxph(Surv(vasculartime,vascular)~mdd+age+sex+cvdfam+jiangzhi+duration+bmi+social+
                          as.factor(ethic)+as.factor(hypertension)+as.factor(drink)+as.factor(smoking)+as.factor(activity),data=data_protein)
summary(model)#

xmmodel <- list()
for (i in 1:2920) {
  xmmodel[[i]]<-  glm(data_protein[,42+i]~expo+age+sex+cvdfam+jiangzhi+duration+bmi+social+fasting+
                        as.factor(ethic)+as.factor(hypertension)+as.factor(drink)+as.factor(smoking)+as.factor(activity),data=data_protein)
}


xmbeta <- list()
for (i in 1:2920) {
  xmbeta[i]<-summary(xmmodel[[i]])[[12]][2]
}
xmse <- list()
for (i in 1:2920) {
  xmse[i]<-summary(xmmodel[[i]])[[12]][20]
}
xmp <- list()
for (i in 1:2920) {
  xmp[i]<-summary(xmmodel[[i]])[[12]][56]
}

fdr<-p.adjust(xmp,method="BH")

xm <- cbind(xmbeta,xmse,xmp,fdr)

head(xm)
write.csv(xm, file="depre_protein.csv")



#HF
coxmodel <- list()
for (i in 1:2920) {
  coxmodel[[i]]<-  coxph(Surv(HFtime,HF)~data_protein[,42+i]+age+sex+cvdfam+jiangzhi+duration+bmi+social+fasting+
                           as.factor(ethic)+as.factor(hypertension)+as.factor(drink)+as.factor(smoking)+as.factor(activity),data=data_protein)
}
HR <- list()
for (i in 1:2920) {
  HR[i]<-summary(coxmodel[[i]])[[8]][1]
}
low <- list()
for (i in 1:2920) {
  low[i]<-summary(coxmodel[[i]])[[8]][35]
}
up <- list()
for (i in 1:2920) {
  up[i]<-summary(coxmodel[[i]])[[8]][52]
}
p <- list()
for (i in 1:2920) {
  p[i]<-summary(coxmodel[[i]])[[7]][69]
}
fdr<-p.adjust(p,method="BH")
my <- cbind(HR,low,up,p,fdr)
my
write.csv(my,file = "F:\\桌面\\idea\\HF_olink.csv")

#cad
coxmodel <- list()
for (i in 1:2920) {
  coxmodel[[i]]<-  coxph(Surv(cadtime,cad)~data_protein[,42+i]+age+sex+cvdfam+jiangzhi+duration+bmi+social+fasting+
                           as.factor(ethic)+as.factor(hypertension)+as.factor(drink)+as.factor(smoking)+as.factor(activity),data=data_protein)
}
HR <- list()
for (i in 1:2920) {
  HR[i]<-summary(coxmodel[[i]])[[8]][1]
}
low <- list()
for (i in 1:2920) {
  low[i]<-summary(coxmodel[[i]])[[8]][35]
}
up <- list()
for (i in 1:2920) {
  up[i]<-summary(coxmodel[[i]])[[8]][52]
}
p <- list()
for (i in 1:2920) {
  p[i]<-summary(coxmodel[[i]])[[7]][69]
}
fdr<-p.adjust(p,method="BH")
my <- cbind(HR,low,up,p,fdr)
my
write.csv(my,file = "F:\\桌面\\idea\\cad_olink.csv")
#pad
coxmodel <- list()
for (i in 1:2920) {
  coxmodel[[i]]<-  coxph(Surv(padtime,pad)~data_protein[,42+i]+age+sex+cvdfam+jiangzhi+duration+bmi+social+fasting+
                           as.factor(ethic)+as.factor(hypertension)+as.factor(drink)+as.factor(smoking)+as.factor(activity),data=data_protein)
}
HR <- list()
for (i in 1:2920) {
  HR[i]<-summary(coxmodel[[i]])[[8]][1]
}
low <- list()
for (i in 1:2920) {
  low[i]<-summary(coxmodel[[i]])[[8]][35]
}
up <- list()
for (i in 1:2920) {
  up[i]<-summary(coxmodel[[i]])[[8]][52]
}
p <- list()
for (i in 1:2920) {
  p[i]<-summary(coxmodel[[i]])[[7]][69]
}
fdr<-p.adjust(p,method="BH")
my <- cbind(HR,low,up,p,fdr)
my
write.csv(my,file = "F:\\桌面\\idea\\pad_olink.csv")

#shenjing
coxmodel <- list()
for (i in 1:2920) {
  coxmodel[[i]]<-  coxph(Surv(shenjingtime,shenjing)~data_protein[,42+i]+age+sex+cvdfam+jiangzhi+duration+bmi+social+fasting+
                           as.factor(ethic)+as.factor(hypertension)+as.factor(drink)+as.factor(smoking)+as.factor(activity),data=data_protein)
}
HR <- list()
for (i in 1:2920) {
  HR[i]<-summary(coxmodel[[i]])[[8]][1]
}
low <- list()
for (i in 1:2920) {
  low[i]<-summary(coxmodel[[i]])[[8]][35]
}
up <- list()
for (i in 1:2920) {
  up[i]<-summary(coxmodel[[i]])[[8]][52]
}
p <- list()
for (i in 1:2920) {
  p[i]<-summary(coxmodel[[i]])[[7]][69]
}
fdr<-p.adjust(p,method="BH")
my <- cbind(HR,low,up,p,fdr)
my

write.csv(my,file = "F:\\桌面\\idea\\DN_olink.csv")
