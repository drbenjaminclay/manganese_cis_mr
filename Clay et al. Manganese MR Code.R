library(TwoSampleMR)

#Formatting Exposure Variable Import from Excel
exp <- format_data(
  Manganese_Exposure_Data,
  type = "exposure",
  snps = NULL,
  header = TRUE,
  snp_col = "ID",
  beta_col = "Beta",
  se_col = "SEM",
  eaf_col = "Allele Frequency",
  effect_allele_col = "Effect Allele",
  other_allele_col = "Other Allele",
  pval_col = "P",
  ncase_col = "N",
  phenotype_col = "Element"
)

#Clumping SNPs
clump_exp <- clump_data(
  exp,
  clump_kb = 10000,
  clump_r2 = 0.001,
  pop = "EUR"
)

#Extracting Outcomes from OpenGWAS
out <- extract_outcome_data(
  snps = clump_exp$SNP,
  outcomes = c("ieu-b-5130","ieu-b-5131","ieu-b-5132","ieu-b-5133","ieu-b-5134","ebi-a-GCST90025980"),
  palindromes = 0)

#Harmonising SNPs
dat <- harmonise_data(
  exposure_dat = clump_exp,
  outcome_dat = out
)

#Running MR analyses
res <- mr_singlesnp(
  dat,
  single_method = "mr_wald_ratio",
  all_method = "mr_ivw"
)

#Generating odds ratios
res <- generate_odds_ratios(res)