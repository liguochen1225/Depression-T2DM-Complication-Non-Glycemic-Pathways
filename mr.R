library(TwoSampleMR)
library(ieugwasr)
Sys.setenv(OPENGWAS_JWT="eyJhbGciOiJSUzI1NiIsImtpZCI6ImFwaS1qd3QiLCJ0eXAiOiJKV1QifQ.eyJpc3MiOiJhcGkub3Blbmd3YXMuaW8iLCJhdWQiOiJhcGkub3Blbmd3YXMuaW8iLCJzdWIiOiJsaWd1b2NoZW4xMjI1QDEyNi5jb20iLCJpYXQiOjE3NjE1NjY0NzcsImV4cCI6MTc2Mjc3NjA3N30.Ubh43gpqQEW3tWtrrKUdihqf84EmnXCyguRnXNY1RN8HaPnElnnL5XBVIIF-w5WqcP8tIeC-9Hjl0UIzX4TeB59JB_w1bI8LTQHqjpPxUDRBcDkuce5ErSQFo1z97Jsep0vn1FXZgJ9uEkKCj3YjAmPGCZNEn7uEhuMtnwF30OQrmiqC479dUyaj7A1odsfkJ22NsdpYEIm8JI7nGI9w9Swt2twDVglZIJ69tU0SJmU3ldKJeFWGRXhHNGz4M2ctjj7OSldVRBFQJi8nl_64mZjwEbeYvW7O4j01W-HcZ8i1vP_Hf0v5UVdrPy9S8OLypoEI9ezjqSNebsIUzc2oNQ")

#================ MDD 2025 x-y ==========================================

MDD <- data.table::fread("pgc-mdd2025_no23andMe-noUKBB_eur_v3-49-24-11_formatted.tsv.gz")
head(MDD)
MDD$Phenotype <- "MDD"
MDD$N <-MDD$ncases + MDD$ncontrols
MDD <- MDD[MDD$p_value < 5e-8, ]
MDD <- as.data.frame(MDD)

MDD_tranform <- format_data(MDD,
                            type = "exposure",
                            phenotype_col = "Phenotype",
                            snp_col = "rsid",
                            beta_col = "beta",
                            se_col = "standard_error",
                            eaf_col = "effect_allele_frequency",
                            effect_allele_col = "effect_allele",
                            other_allele_col = "other_allele",
                            pval_col = "p_value",
                            samplesize_col = "N")

MDD_clump <- clump_data(MDD_tranform)


#================ MDD 2018 x-y ==========================================

MDD <- data.table::fread("daner_pgc_mdd_meta_w2_no23andMe_rmUKBB.gz")
head(MDD)
MDD$Phenotype <- "MDD"
MDD$beta <- log(MDD$OR)
MDD$N <-MDD$Nca + MDD$Nco
MDD <- MDD[MDD$P < 5e-8, ]
MDD <- as.data.frame(MDD)

MDD_tranform <- format_data(MDD,
                            type = "exposure",
                            phenotype_col = "Phenotype",
                            snp_col = "SNP",
                            beta_col = "beta",
                            se_col = "SE",
                            eaf_col = "FRQ_A_45396",
                            effect_allele_col = "A1",
                            other_allele_col = "A2",
                            pval_col = "P",
                            samplesize_col = "N")

MDD_clump <- clump_data(MDD_tranform)


#(1)
NEUROPATHY<-read_outcome_data(filename = "F:\\下载\\finngen_R12_DM_NEUROPATHY.gz",
                       sep = "\t",
                       snp_col = "rsids",
                       beta_col = "beta",
                       se_col = "sebeta",
                       effect_allele_col = "alt",
                       other_allele_col = "ref",
                       pval_col = "pval",
                       eaf_col = "af_alt")
NEUROPATHY$outcome<-"NEUROPATHY"
NEUROPATHY$samplesize.outcome<-3862+92612

dat1 <- harmonise_data(exposure_dat = MDD_clump,outcome_dat = NEUROPATHY,action = 2)

#(2)
NEPHROPATHY<-read_outcome_data(filename = "F:\\下载\\finngen_R12_DM_NEPHROPATHY.gz",
                               sep = "\t",
                               snp_col = "rsids",
                               beta_col = "beta",
                               se_col = "sebeta",
                               effect_allele_col = "alt",
                               other_allele_col = "ref",
                               pval_col = "pval",
                               eaf_col = "af_alt")
NEPHROPATHY$outcome<-"NEPHROPATHY"
NEPHROPATHY$samplesize.outcome<-5579+90951

dat2 <- harmonise_data(exposure_dat = MDD_clump,outcome_dat = NEPHROPATHY,action = 2)
#(3)
RETINOPATHY<-read_outcome_data(filename = "F:\\下载\\finngen_R12_DM_RETINOPATHY.gz",
                               sep = "\t",
                               snp_col = "rsids",
                               beta_col = "beta",
                               se_col = "sebeta",
                               effect_allele_col = "alt",
                               other_allele_col = "ref",
                               pval_col = "pval",
                               eaf_col = "af_alt")
RETINOPATHY$outcome<-"RETINOPATHY"
RETINOPATHY$samplesize.outcome<-14142+82287

dat3 <- harmonise_data(exposure_dat = MDD_clump,outcome_dat = RETINOPATHY,action = 2)

#(4)
pad<-read_outcome_data(filename = "F:\\下载\\finngen_R8_E4_DM2PERIPH.gz",
                               sep = "\t",
                               snp_col = "rsids",
                               beta_col = "beta",
                               se_col = "sebeta",
                               effect_allele_col = "alt",
                               other_allele_col = "ref",
                               pval_col = "pval",
                               eaf_col = "af_alt")
pad$outcome<-"pad"
pad$samplesize.outcome<-1975+283224

dat4 <- harmonise_data(exposure_dat = MDD_clump,outcome_dat = pad,action = 2)
dat <- rbind(dat1,dat2,dat3,dat4)

#分析#
res<-mr(dat)
or <- generate_odds_ratios(res)
write.csv(or,"MDD-outcome.csv")








#================ MDD 2025-Meta ==================
MDD <- data.table::fread("F:/桌面/pgc-mdd2025_no23andMe-noUKBB_eur_v3-49-24-11_formatted.tsv.gz")
head(MDD)
MDD$Phenotype <- "MDD"
MDD$N <-MDD$ncases + MDD$ncontrols
MDD <- MDD[MDD$p_value < 5e-8, ]
MDD <- as.data.frame(MDD)

MDD_tranform <- format_data(MDD,
                            type = "exposure",
                            phenotype_col = "Phenotype",
                            snp_col = "rsid",
                            beta_col = "beta",
                            se_col = "standard_error",
                            eaf_col = "effect_allele_frequency",
                            effect_allele_col = "effect_allele",
                            other_allele_col = "other_allele",
                            pval_col = "p_value",
                            samplesize_col = "N")

MDD_clump <- clump_data(MDD_tranform)

ebi_ids <- c(
  "ebi-a-GCST90092966",
  "ebi-a-GCST90092937",
  "ebi-a-GCST90092887",
  "ebi-a-GCST90092926",
  "ebi-a-GCST90092892",
  "ebi-a-GCST90092803",
  "ebi-a-GCST90092946",
  "ebi-a-GCST90092884",
  "ebi-a-GCST90092889",
  "ebi-a-GCST90092943",
  "ebi-a-GCST90092962",
  "ebi-a-GCST90093012",
  "ebi-a-GCST90092890",
  "ebi-a-GCST90092874",
  "ebi-a-GCST90092994",
  "ebi-a-GCST90092978",
  "ebi-a-GCST90092923",
  "ebi-a-GCST90092951",
  "ebi-a-GCST90092960",
  "ebi-a-GCST90092876",
  "ebi-a-GCST90092910",
  "ebi-a-GCST90092807",
  "ebi-a-GCST90092880",
  "ebi-a-GCST90092804",
  "ebi-a-GCST90092904",
  "ebi-a-GCST90092950",
  "ebi-a-GCST90093006",
  "ebi-a-GCST90092809",
  "ebi-a-GCST90092982",
  "ebi-a-GCST90092952",
  "ebi-a-GCST90092914",
  "ebi-a-GCST90092944",
  "ebi-a-GCST90092970",
  "ebi-a-GCST90092933",
  "ebi-a-GCST90092906",
  "ebi-a-GCST90092900",
  "ebi-a-GCST90092894",
  "ebi-a-GCST90092924",
  "ebi-a-GCST90092911",
  "ebi-a-GCST90093000",
  "ebi-a-GCST90092888",
  "ebi-a-GCST90092899",
  "ebi-a-GCST90093014",
  "ebi-a-GCST90092875",
  "ebi-a-GCST90092896",
  "ebi-a-GCST90092878",
  "ebi-a-GCST90092998",
  "ebi-a-GCST90092988",
  "ebi-a-GCST90092980",
  "ebi-a-GCST90092883",
  "ebi-a-GCST90092813",
  "ebi-a-GCST90093016",
  "ebi-a-GCST90093036",
  "ebi-a-GCST90093047",
  "ebi-a-GCST90092938",
  "ebi-a-GCST90092916",
  "ebi-a-GCST90092816",
  "ebi-a-GCST90092912",
  "ebi-a-GCST90092806",
  "ebi-a-GCST90093022",
  "ebi-a-GCST90092902",
  "ebi-a-GCST90092885",
  "ebi-a-GCST90092819",
  "ebi-a-GCST90092805",
  "ebi-a-GCST90093034",
  "ebi-a-GCST90093001",
  "ebi-a-GCST90093010",
  "ebi-a-GCST90093028",
  "ebi-a-GCST90092920",
  "ebi-a-GCST90092891",
  "ebi-a-GCST90092985",
  "ebi-a-GCST90092936",
  "ebi-a-GCST90092818",
  "ebi-a-GCST90093003",
  "ebi-a-GCST90092815",
  "ebi-a-GCST90092886",
  "ebi-a-GCST90093050",
  "ebi-a-GCST90092898",
  "ebi-a-GCST90092975",
  "ebi-a-GCST90092811",
  "ebi-a-GCST90093004",
  "ebi-a-GCST90092922",
  "ebi-a-GCST90092854",
  "ebi-a-GCST90092908",
  "ebi-a-GCST90092968",
  "ebi-a-GCST90093008",
  "ebi-a-GCST90092963",
  "ebi-a-GCST90092821",
  "ebi-a-GCST90092863",
  "ebi-a-GCST90092999",
  "ebi-a-GCST90092882",
  "ebi-a-GCST90092833",
  "ebi-a-GCST90093023",
  "ebi-a-GCST90092991",
  "ebi-a-GCST90092989",
  "ebi-a-GCST90092997",
  "ebi-a-GCST90092872",
  "ebi-a-GCST90092942",
  "ebi-a-GCST90092870",
  "ebi-a-GCST90092866",
  "ebi-a-GCST90092939",
  "ebi-a-GCST90092841",
  "ebi-a-GCST90092839",
  "ebi-a-GCST90092931",
  "ebi-a-GCST90092918",
  "ebi-a-GCST90092827",
  "ebi-a-GCST90093032",
  "ebi-a-GCST90092820",
  "ebi-a-GCST90092828",
  "ebi-a-GCST90092864",
  "ebi-a-GCST90092846",
  "ebi-a-GCST90092993",
  "ebi-a-GCST90092808",
  "ebi-a-GCST90092974",
  "ebi-a-GCST90092844",
  "ebi-a-GCST90092814",
  "ebi-a-GCST90092987",
  "ebi-a-GCST90092837",
  "ebi-a-GCST90092838",
  "ebi-a-GCST90092948",
  "ebi-a-GCST90092995",
  "ebi-a-GCST90092829",
  "ebi-a-GCST90092986",
  "ebi-a-GCST90092850",
  "ebi-a-GCST90093011",
  "ebi-a-GCST90092928",
  "ebi-a-GCST90092831",
  "ebi-a-GCST90092826",
  "ebi-a-GCST90093044",
  "ebi-a-GCST90092868",
  "ebi-a-GCST90092958",
  "ebi-a-GCST90092852",
  "ebi-a-GCST90093020",
  "ebi-a-GCST90093040",
  "ebi-a-GCST90092848",
  "ebi-a-GCST90092990",
  "ebi-a-GCST90092862",
  "ebi-a-GCST90093024",
  "ebi-a-GCST90093026",
  "ebi-a-GCST90092954",
  "ebi-a-GCST90092856",
  "ebi-a-GCST90092972",
  "ebi-a-GCST90092843",
  "ebi-a-GCST90092824",
  "ebi-a-GCST90093042",
  "ebi-a-GCST90092825",
  "ebi-a-GCST90092812",
  "ebi-a-GCST90092984",
  "ebi-a-GCST90092976",
  "ebi-a-GCST90092996",
  "ebi-a-GCST90092956",
  "ebi-a-GCST90093002",
  "ebi-a-GCST90092992",
  "ebi-a-GCST90093018",
  "ebi-a-GCST90092835",
  "ebi-a-GCST90092858",
  "ebi-a-GCST90092830",
  "ebi-a-GCST90092860",
  "ebi-a-GCST90092930",
  "ebi-a-GCST90092851",
  "ebi-a-GCST90093046",
  "ebi-a-GCST90092823",
  "ebi-a-GCST90092822",
  "ebi-a-GCST90093035",
  "ebi-a-GCST90092964",
  "ebi-a-GCST90093048",
  "ebi-a-GCST90093030",
  "ebi-a-GCST90093038")

blood<-extract_outcome_data(snps = MDD_clump$SNP,
                            outcomes = ebi_ids,
                            proxies = F)


dat<-harmonise_data(exposure_dat = MDD_clump,outcome_dat = blood,action = 2)


#分析#
res<-mr(dat)

write.csv(res,"F:/桌面/MDD2025-meta.csv")
write.csv(dat,"F:/桌面/MDD2025-meta_dat.csv",row.names = F)



















#======================== 2025 MDD symptom ====================================
MDD <- data.table::fread("pgc-mdd2025_Quest-noUKBB_eur_v3-49-24-11_formatted.tsv.gz")
head(MDD)
MDD$Phenotype <- "Depressive symptom"
MDD$N <-MDD$ncases + MDD$ncontrols
MDD <- MDD[MDD$p_value < 5e-8, ]
MDD <- as.data.frame(MDD)

MDD_tranform <- format_data(MDD,
                            type = "exposure",
                            phenotype_col = "Phenotype",
                            snp_col = "rsid",
                            beta_col = "beta",
                            se_col = "standard_error",
                            eaf_col = "effect_allele_frequency",
                            effect_allele_col = "effect_allele",
                            other_allele_col = "other_allele",
                            pval_col = "p_value",
                            samplesize_col = "N")

MDD_clump <- clump_data(MDD_tranform)



ebi_ids <- c(
  "ebi-a-GCST90092966",
  "ebi-a-GCST90092937",
  "ebi-a-GCST90092887",
  "ebi-a-GCST90092926",
  "ebi-a-GCST90092892",
  "ebi-a-GCST90092803",
  "ebi-a-GCST90092946",
  "ebi-a-GCST90092884",
  "ebi-a-GCST90092889",
  "ebi-a-GCST90092943",
  "ebi-a-GCST90092962",
  "ebi-a-GCST90093012",
  "ebi-a-GCST90092890",
  "ebi-a-GCST90092874",
  "ebi-a-GCST90092994",
  "ebi-a-GCST90092978",
  "ebi-a-GCST90092923",
  "ebi-a-GCST90092951",
  "ebi-a-GCST90092960",
  "ebi-a-GCST90092876",
  "ebi-a-GCST90092910",
  "ebi-a-GCST90092807",
  "ebi-a-GCST90092880",
  "ebi-a-GCST90092804",
  "ebi-a-GCST90092904",
  "ebi-a-GCST90092950",
  "ebi-a-GCST90093006",
  "ebi-a-GCST90092809",
  "ebi-a-GCST90092982",
  "ebi-a-GCST90092952",
  "ebi-a-GCST90092914",
  "ebi-a-GCST90092944",
  "ebi-a-GCST90092970",
  "ebi-a-GCST90092933",
  "ebi-a-GCST90092906",
  "ebi-a-GCST90092900",
  "ebi-a-GCST90092894",
  "ebi-a-GCST90092924",
  "ebi-a-GCST90092911",
  "ebi-a-GCST90093000",
  "ebi-a-GCST90092888",
  "ebi-a-GCST90092899",
  "ebi-a-GCST90093014",
  "ebi-a-GCST90092875",
  "ebi-a-GCST90092896",
  "ebi-a-GCST90092878",
  "ebi-a-GCST90092998",
  "ebi-a-GCST90092988",
  "ebi-a-GCST90092980",
  "ebi-a-GCST90092883",
  "ebi-a-GCST90092813",
  "ebi-a-GCST90093016",
  "ebi-a-GCST90093036",
  "ebi-a-GCST90093047",
  "ebi-a-GCST90092938",
  "ebi-a-GCST90092916",
  "ebi-a-GCST90092816",
  "ebi-a-GCST90092912",
  "ebi-a-GCST90092806",
  "ebi-a-GCST90093022",
  "ebi-a-GCST90092902",
  "ebi-a-GCST90092885",
  "ebi-a-GCST90092819",
  "ebi-a-GCST90092805",
  "ebi-a-GCST90093034",
  "ebi-a-GCST90093001",
  "ebi-a-GCST90093010",
  "ebi-a-GCST90093028",
  "ebi-a-GCST90092920",
  "ebi-a-GCST90092891",
  "ebi-a-GCST90092985",
  "ebi-a-GCST90092936",
  "ebi-a-GCST90092818",
  "ebi-a-GCST90093003",
  "ebi-a-GCST90092815",
  "ebi-a-GCST90092886",
  "ebi-a-GCST90093050",
  "ebi-a-GCST90092898",
  "ebi-a-GCST90092975",
  "ebi-a-GCST90092811",
  "ebi-a-GCST90093004",
  "ebi-a-GCST90092922",
  "ebi-a-GCST90092854",
  "ebi-a-GCST90092908",
  "ebi-a-GCST90092968",
  "ebi-a-GCST90093008",
  "ebi-a-GCST90092963",
  "ebi-a-GCST90092821",
  "ebi-a-GCST90092863",
  "ebi-a-GCST90092999",
  "ebi-a-GCST90092882",
  "ebi-a-GCST90092833",
  "ebi-a-GCST90093023",
  "ebi-a-GCST90092991",
  "ebi-a-GCST90092989",
  "ebi-a-GCST90092997",
  "ebi-a-GCST90092872",
  "ebi-a-GCST90092942",
  "ebi-a-GCST90092870",
  "ebi-a-GCST90092866",
  "ebi-a-GCST90092939",
  "ebi-a-GCST90092841",
  "ebi-a-GCST90092839",
  "ebi-a-GCST90092931",
  "ebi-a-GCST90092918",
  "ebi-a-GCST90092827",
  "ebi-a-GCST90093032",
  "ebi-a-GCST90092820",
  "ebi-a-GCST90092828",
  "ebi-a-GCST90092864",
  "ebi-a-GCST90092846",
  "ebi-a-GCST90092993",
  "ebi-a-GCST90092808",
  "ebi-a-GCST90092974",
  "ebi-a-GCST90092844",
  "ebi-a-GCST90092814",
  "ebi-a-GCST90092987",
  "ebi-a-GCST90092837",
  "ebi-a-GCST90092838",
  "ebi-a-GCST90092948",
  "ebi-a-GCST90092995",
  "ebi-a-GCST90092829",
  "ebi-a-GCST90092986",
  "ebi-a-GCST90092850",
  "ebi-a-GCST90093011",
  "ebi-a-GCST90092928",
  "ebi-a-GCST90092831",
  "ebi-a-GCST90092826",
  "ebi-a-GCST90093044",
  "ebi-a-GCST90092868",
  "ebi-a-GCST90092958",
  "ebi-a-GCST90092852",
  "ebi-a-GCST90093020",
  "ebi-a-GCST90093040",
  "ebi-a-GCST90092848",
  "ebi-a-GCST90092990",
  "ebi-a-GCST90092862",
  "ebi-a-GCST90093024",
  "ebi-a-GCST90093026",
  "ebi-a-GCST90092954",
  "ebi-a-GCST90092856",
  "ebi-a-GCST90092972",
  "ebi-a-GCST90092843",
  "ebi-a-GCST90092824",
  "ebi-a-GCST90093042",
  "ebi-a-GCST90092825",
  "ebi-a-GCST90092812",
  "ebi-a-GCST90092984",
  "ebi-a-GCST90092976",
  "ebi-a-GCST90092996",
  "ebi-a-GCST90092956",
  "ebi-a-GCST90093002",
  "ebi-a-GCST90092992",
  "ebi-a-GCST90093018",
  "ebi-a-GCST90092835",
  "ebi-a-GCST90092858",
  "ebi-a-GCST90092830",
  "ebi-a-GCST90092860",
  "ebi-a-GCST90092930",
  "ebi-a-GCST90092851",
  "ebi-a-GCST90093046",
  "ebi-a-GCST90092823",
  "ebi-a-GCST90092822",
  "ebi-a-GCST90093035",
  "ebi-a-GCST90092964",
  "ebi-a-GCST90093048",
  "ebi-a-GCST90093030",
  "ebi-a-GCST90093038"
)

blood<-extract_outcome_data(snps = MDD_clump$SNP,
                            outcomes = ebi_ids,
                            proxies = F)



dat<-harmonise_data(exposure_dat = MDD_clump,outcome_dat = blood,action = 2)

#分析#
res<-mr(dat)
write.csv(res,"ds2025-meta.csv")





#==================== meta-disease ========================
ebi_ids <- c(
  "ebi-a-GCST90092966",
  "ebi-a-GCST90092937",
  "ebi-a-GCST90092887",
  "ebi-a-GCST90092926",
  "ebi-a-GCST90092892",
  "ebi-a-GCST90092803",
  "ebi-a-GCST90092946",
  "ebi-a-GCST90092884",
  "ebi-a-GCST90092889",
  "ebi-a-GCST90092943",
  "ebi-a-GCST90092962",
  "ebi-a-GCST90093012",
  "ebi-a-GCST90092890",
  "ebi-a-GCST90092874",
  "ebi-a-GCST90092994",
  "ebi-a-GCST90092978",
  "ebi-a-GCST90092923",
  "ebi-a-GCST90092951",
  "ebi-a-GCST90092960",
  "ebi-a-GCST90092876",
  "ebi-a-GCST90092910",
  "ebi-a-GCST90092807",
  "ebi-a-GCST90092880",
  "ebi-a-GCST90092804",
  "ebi-a-GCST90092904",
  "ebi-a-GCST90092950",
  "ebi-a-GCST90093006",
  "ebi-a-GCST90092809",
  "ebi-a-GCST90092982",
  "ebi-a-GCST90092952",
  "ebi-a-GCST90092914",
  "ebi-a-GCST90092944",
  "ebi-a-GCST90092970",
  "ebi-a-GCST90092933",
  "ebi-a-GCST90092906",
  "ebi-a-GCST90092900",
  "ebi-a-GCST90092894",
  "ebi-a-GCST90092924",
  "ebi-a-GCST90092911",
  "ebi-a-GCST90093000",
  "ebi-a-GCST90092888",
  "ebi-a-GCST90092899",
  "ebi-a-GCST90093014",
  "ebi-a-GCST90092875",
  "ebi-a-GCST90092896",
  "ebi-a-GCST90092878",
  "ebi-a-GCST90092998",
  "ebi-a-GCST90092988",
  "ebi-a-GCST90092980",
  "ebi-a-GCST90092883",
  "ebi-a-GCST90092813",
  "ebi-a-GCST90093016",
  "ebi-a-GCST90093036",
  "ebi-a-GCST90093047",
  "ebi-a-GCST90092938",
  "ebi-a-GCST90092916",
  "ebi-a-GCST90092816",
  "ebi-a-GCST90092912",
  "ebi-a-GCST90092806",
  "ebi-a-GCST90093022",
  "ebi-a-GCST90092902",
  "ebi-a-GCST90092885",
  "ebi-a-GCST90092819",
  "ebi-a-GCST90092805",
  "ebi-a-GCST90093034",
  "ebi-a-GCST90093001",
  "ebi-a-GCST90093010",
  "ebi-a-GCST90093028",
  "ebi-a-GCST90092920",
  "ebi-a-GCST90092891",
  "ebi-a-GCST90092985",
  "ebi-a-GCST90092936",
  "ebi-a-GCST90092818",
  "ebi-a-GCST90093003",
  "ebi-a-GCST90092815",
  "ebi-a-GCST90092886",
  "ebi-a-GCST90093050",
  "ebi-a-GCST90092898",
  "ebi-a-GCST90092975",
  "ebi-a-GCST90092811",
  "ebi-a-GCST90093004",
  "ebi-a-GCST90092922",
  "ebi-a-GCST90092854",
  "ebi-a-GCST90092908",
  "ebi-a-GCST90092968",
  "ebi-a-GCST90093008",
  "ebi-a-GCST90092963",
  "ebi-a-GCST90092821",
  "ebi-a-GCST90092863",
  "ebi-a-GCST90092999",
  "ebi-a-GCST90092882",
  "ebi-a-GCST90092833",
  "ebi-a-GCST90093023",
  "ebi-a-GCST90092991",
  "ebi-a-GCST90092989",
  "ebi-a-GCST90092997",
  "ebi-a-GCST90092872",
  "ebi-a-GCST90092942",
  "ebi-a-GCST90092870",
  "ebi-a-GCST90092866",
  "ebi-a-GCST90092939",
  "ebi-a-GCST90092841",
  "ebi-a-GCST90092839",
  "ebi-a-GCST90092931",
  "ebi-a-GCST90092918",
  "ebi-a-GCST90092827",
  "ebi-a-GCST90093032",
  "ebi-a-GCST90092820",
  "ebi-a-GCST90092828",
  "ebi-a-GCST90092864",
  "ebi-a-GCST90092846",
  "ebi-a-GCST90092993",
  "ebi-a-GCST90092808",
  "ebi-a-GCST90092974",
  "ebi-a-GCST90092844",
  "ebi-a-GCST90092814",
  "ebi-a-GCST90092987",
  "ebi-a-GCST90092837",
  "ebi-a-GCST90092838",
  "ebi-a-GCST90092948",
  "ebi-a-GCST90092995",
  "ebi-a-GCST90092829",
  "ebi-a-GCST90092986",
  "ebi-a-GCST90092850",
  "ebi-a-GCST90093011",
  "ebi-a-GCST90092928",
  "ebi-a-GCST90092831",
  "ebi-a-GCST90092826",
  "ebi-a-GCST90093044",
  "ebi-a-GCST90092868",
  "ebi-a-GCST90092958",
  "ebi-a-GCST90092852",
  "ebi-a-GCST90093020",
  "ebi-a-GCST90093040",
  "ebi-a-GCST90092848",
  "ebi-a-GCST90092990",
  "ebi-a-GCST90092862",
  "ebi-a-GCST90093024",
  "ebi-a-GCST90093026",
  "ebi-a-GCST90092954",
  "ebi-a-GCST90092856",
  "ebi-a-GCST90092972",
  "ebi-a-GCST90092843",
  "ebi-a-GCST90092824",
  "ebi-a-GCST90093042",
  "ebi-a-GCST90092825",
  "ebi-a-GCST90092812",
  "ebi-a-GCST90092984",
  "ebi-a-GCST90092976",
  "ebi-a-GCST90092996",
  "ebi-a-GCST90092956",
  "ebi-a-GCST90093002",
  "ebi-a-GCST90092992",
  "ebi-a-GCST90093018",
  "ebi-a-GCST90092835",
  "ebi-a-GCST90092858",
  "ebi-a-GCST90092830",
  "ebi-a-GCST90092860",
  "ebi-a-GCST90092930",
  "ebi-a-GCST90092851",
  "ebi-a-GCST90093046",
  "ebi-a-GCST90092823",
  "ebi-a-GCST90092822",
  "ebi-a-GCST90093035",
  "ebi-a-GCST90092964",
  "ebi-a-GCST90093048",
  "ebi-a-GCST90093030",
  "ebi-a-GCST90093038"
)

meta <- extract_instruments(
  ebi_ids,
  p1 = 5e-08,
  clump = TRUE,
  p2 = 5e-08,
  r2 = 0.001,
  kb = 10000,
  opengwas_jwt = ieugwasr::get_opengwas_jwt(),
  force_server = FALSE
)




pad<-read_outcome_data(filename = "F:\\下载\\finngen_R8_E4_DM2PERIPH.gz",
                       sep = "\t",
                       snp_col = "rsids",
                       beta_col = "beta",
                       se_col = "sebeta",
                       effect_allele_col = "alt",
                       other_allele_col = "ref",
                       pval_col = "pval",
                       eaf_col = "af_alt")
pad$outcome<-"pad"
pad$samplesize.outcome<-1975+283224

dat<-harmonise_data(exposure_dat =meta,outcome_dat = pad,action = 2)

#分析#
res<-mr(dat)
or <- generate_odds_ratios(res)
het<-mr_heterogeneity(dat)
mr_ivw<-mr(dat,method_list = c("mr_ivw_mre","mr_ivw_fe"))
ple<-mr_pleiotropy_test(dat)

write.csv(or,"meta-PAD.csv")
write.csv(het,"meta-PAD_het.csv")
write.csv(mr_ivw,"meta-PAD_mr_ivw.csv")
write.csv(ple,"meta-PAD_ple.csv")




dn<-read_outcome_data(filename = "F:\\下载\\finngen_R12_DM_NEUROPATHY.gz",
                       sep = "\t",
                       snp_col = "rsids",
                       beta_col = "beta",
                       se_col = "sebeta",
                       effect_allele_col = "alt",
                       other_allele_col = "ref",
                       pval_col = "pval",
                       eaf_col = "af_alt")
dn$outcome<-"dn"
dn$samplesize.outcome<-3862+92612


dat<-harmonise_data(exposure_dat =meta,outcome_dat = dn,action = 2)

#分析#
res<-mr(dat)
or <- generate_odds_ratios(res)
het<-mr_heterogeneity(dat)
mr_ivw<-mr(dat,method_list = c("mr_ivw_mre","mr_ivw_fe"))
ple<-mr_pleiotropy_test(dat)

write.csv(or,"meta-dn.csv")
write.csv(het,"meta-dn_het.csv")
write.csv(mr_ivw,"meta-dn_mr_ivw.csv")
write.csv(ple,"meta-dn_ple.csv")





























#======================== 2025 MDD ====================================
#======================== 2025 MDD ====================================
MDD <- data.table::fread("pgc-mdd2025_no23andMe-noUKBB_eur_v3-49-24-11_formatted.tsv.gz")
head(MDD)
MDD$Phenotype <- "MDD"
MDD$N <-MDD$ncases + MDD$ncontrols
MDD <- MDD[MDD$p_value < 5e-8, ]
MDD <- as.data.frame(MDD)

MDD_tranform <- format_data(MDD,
                            type = "exposure",
                            phenotype_col = "Phenotype",
                            snp_col = "rsid",
                            beta_col = "beta",
                            se_col = "standard_error",
                            eaf_col = "effect_allele_frequency",
                            effect_allele_col = "effect_allele",
                            other_allele_col = "other_allele",
                            pval_col = "p_value",
                            samplesize_col = "N")

MDD_clump <- clump_data(MDD_tranform)



outcome <- c("ebi-a-GCST005186","ieu-b-104")

blood<-extract_outcome_data(snps = MDD_clump$SNP,
                            outcomes = outcome,
                            proxies = F)



dat<-harmonise_data(exposure_dat = MDD_clump,outcome_dat = blood,action = 2)

#分析#
res<-mr(dat)
write.csv(res,"mdd2025-glucose.csv")
