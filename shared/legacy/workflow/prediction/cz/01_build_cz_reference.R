#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(data.table);library(readxl)})

args <- commandArgs(trailingOnly=TRUE)
config_file <- if(length(args)) normalizePath(args[1]) else normalizePath("config.R")
e <- new.env(parent=baseenv()); sys.source(config_file,envir=e); cfg <- as.list(e)

raw_root <- file.path(cfg$RAW_DATA_ROOT,"reference","carrasco_zanini_2024")
out_root <- file.path(cfg$INTERMEDIATE_DATA_ROOT,"reference","carrasco_zanini_2024")
dir.create(out_root,recursive=TRUE,showWarnings=FALSE)

xlsx <- file.path(raw_root,"cz_supp_tables.xlsx")
icd_file <- file.path(cfg$RAW_DATA_ROOT,"reference","ukb31063.ICD10_phenotypes.both_sexes.summary.tsv")
x_file <- file.path(cfg$INPUT_BUILD_ROOT,"01_canonical_proteome","X_normalized_unresidualized.rds")
for(f in c(xlsx,icd_file,x_file,cfg$DISEASE_LIST)) if(!file.exists(f)) stop("Missing CZ reference input: ",f)

normalize_name <- function(x){
  x<-tolower(trimws(as.character(x)))
  repl<-c("anaemia"="anemia","leukaemia"="leukemia","coeliac"="celiac","thrombocytopaenia"="thrombocytopenia","polymenorrhoea"="polymenorrhea")
  for(a in names(repl)) x<-gsub(a,repl[[a]],x,fixed=TRUE)
  x<-gsub("&"," and ",x,fixed=TRUE);x<-gsub("[^a-z0-9]+"," ",x);x<-gsub("\\s+"," ",x);trimws(x)
}
normalize_gene <- function(x) toupper(gsub("[^A-Za-z0-9]","",as.character(x)))
short_icd_description <- function(x) sub("^Diagnoses - main ICD10: [A-Z][0-9][0-9] +","",as.character(x))

final_codes<-trimws(readLines(cfg$DISEASE_LIST,warn=FALSE));final_codes<-unique(final_codes[grepl("^[A-Z][0-9]{2}$",final_codes)])
ci<-fread(icd_file);if(!all(c("code","description")%in%names(ci)))stop("ICD description file needs code and description")
icd<-unique(ci[grepl("^[A-Z][0-9]{2}$",as.character(code)),.(code=as.character(code),description=as.character(description))],by="code")
icd[,description_short:=short_icd_description(description)];icd[,description_norm:=normalize_name(description_short)]

cz<-as.data.table(read_excel(xlsx,sheet="Supplementary Table 19",skip=2,col_names=TRUE))
need<-c("Disease","Specialty","protein_ID","Panel","Model weight")
if(!all(need%in%names(cz)))stop("Unexpected Supplementary Table 19 columns: ",paste(names(cz),collapse=", "))
setnames(cz,need,c("cz_disease","specialty","protein_id","panel","weight"))
cz[,`:=`(cz_disease=trimws(as.character(cz_disease)),specialty=trimws(as.character(specialty)),protein_id=trimws(as.character(protein_id)),weight=suppressWarnings(as.numeric(weight)))]
cz<-cz[!is.na(cz_disease)&nzchar(cz_disease)&!is.na(protein_id)&nzchar(protein_id)&is.finite(weight)]
cz[,gene:=sub("_[0-9]+$","",protein_id)]
fwrite(cz,file.path(out_root,"cz_weights.tsv"),sep="\t")

models<-cz[,.(specialty=paste(unique(na.omit(specialty)),collapse="; "),n_proteins=.N,n_unique_genes=uniqueN(gene),sum_abs_weight=sum(abs(weight))),by=cz_disease]
setorder(models,cz_disease);fwrite(models,file.path(out_root,"cz_models.tsv"),sep="\t")

map<-unique(cz[,.(cz_disease,specialty)],by="cz_disease")
map[,cz_norm:=normalize_name(cz_disease)]
map[,`:=`(code=NA_character_,icd_description=NA_character_,mapping_source=NA_character_,mapping_confidence=NA_character_,mapping_note=NA_character_)]

# 1) deterministic exact normalized match against all ICD3 descriptions.
for(i in seq_len(nrow(map))){
  jj<-which(icd$description_norm==map$cz_norm[i])
  if(length(jj)==1L) map[i,`:=`(code=icd$code[jj],icd_description=icd$description[jj],mapping_source="exact_description_all_ICDs",mapping_confidence="high")]
  if(length(jj)>1L) map[i,`:=`(mapping_source="ambiguous_exact_description",mapping_confidence="requires_review")]
}

# 2) Curated aliases used in the validated CZ comparison.
curated<-data.table(
cz_disease=c(
"Agranulocytosis","Benign neoplasm of colon, rectum, anus and anal canal","Benign neoplasm of stomach and duodenum","Chronic Kidney Disease","Dilated cardiomyopathy","Heart failure","Hepatic failure","Hyperparathyroidism","Menorrhagia and polymenorrhoea","Motor neuron disease","Multiple myeloma and malignant plasma cell neoplasms","Non-Hodgkin Lymphoma","Other interstitial pulmonary diseases with fibrosis","Postmenopausal bleeding","Primary Malignancy Breast","Primary Malignancy Prostate","Psoriasis","Thrombophilia","Acute Kidney Injury","Carpal tunnel syndrome","Chronic sinusitis","Diabetes Type I","Gout","Hypothyroidism","Leiomyoma of uterus","Liver fibrosis, sclerosis and cirrhosis","Nonrheumatic mitral valve disorders","Osteoporosis","Other anaemias","Peripheral neuropathies","Pleural effusion","Sjogren disease","Urinary Tract Infections","Vitamin B12 deficiency anaemia","Anxiety disorders","Atrial fibrillation","COPD","Cataract","Coeliac disease","Diabetes Type II","Gastritis and duodenitis","Hyperplasia of prostate","Hypertension","Iron deficiency anaemia","Lower Respiratory Tract Infections","Osteoarthritis","Other or unspecified infectious organisms","Respiratory failure","Secondary Malignancy Bone","Stable angina"),
code=c("D70","D12","D13","N18","I42","I50","K72","E21","N92","G12","C90","C85","J84","N95","C50","C61","L40","D68","N17","G56","J32","E10","M10","E03","D25","K74","I34","M81","D64","G62","J90","M35","N39","D51","F41","I48","J44","H26","K90","E11","K29","N40","I10","D50","J22","M19","B99","J96","C79","I20"))
for(i in seq_len(nrow(curated))){
  j<-which(map$cz_disease==curated$cz_disease[i]&is.na(map$code));if(!length(j))next
  cc<-curated$code[i];desc<-icd[code==cc,description][1]
  map[j,`:=`(code=cc,icd_description=desc,mapping_source="curated_alias_existing",mapping_confidence="high")]
}

# 3) Explicit final manuscript harmonization choices. These are deliberately
# encoded here so the CZ -> ICD map is fully auditable from package code.
harm<-data.table(
cz_disease=c("Bacterial Diseases","Dementia","Diabetic neurological complications","Diabetic ophthalmic complications","End stage renal disease","Fatty Liver","Hypo or hyperthyroidism","Infections of the digestive system","Leukaemia","Monoclonal gammopathy of undetermined significance","Other Cardiomyopathy","Portal hypertension","Primary or Idiopathic Thrombocytopaenia","Primary pulmonary hypertension","Rheumatic fever","Secondary or other Thrombocytopaenia","Secondary pulmonary hypertension"),
code=c("A49","F03","E11","E11","N18","K76","E03","A09","C95","D47","I42","K76","D69","I27","I00","D69","I27"),
mapping_confidence=c("approximate_broad","close","parent_ICD3","parent_ICD3","parent_ICD3","close","approximate_composite","approximate_broad","close","parent_ICD3","close","parent_ICD3","parent_ICD3","parent_ICD3","approximate_broad","parent_ICD3","parent_ICD3"),
mapping_note=c(
"Broad CZ bacterial-disease phenotype harmonized to bacterial infection of unspecified site.",
"Generic dementia phenotype harmonized to F03.",
"CZ complication phenotype is narrower than E11; collapsed to the 3-character type 2 diabetes parent used in our analysis.",
"CZ complication phenotype is narrower than E11; collapsed to the 3-character type 2 diabetes parent used in our analysis.",
"End-stage renal disease is narrower than N18 chronic kidney disease; collapsed to the 3-character parent.",
"Fatty liver lies within K76 (for example K76.0).",
"Composite CZ phenotype spans hypo- and hyperthyroidism; pragmatically harmonized to E03 because E03 is the corresponding final manuscript thyroid phenotype.",
"Broad digestive-system infection phenotype harmonized to A09 infectious gastroenteritis/diarrhoeal disease.",
"Generic leukaemia phenotype harmonized to C95.",
"MGUS lies within D47 (for example D47.2); collapsed to the 3-character parent.",
"Other cardiomyopathy lies within I42.",
"Portal hypertension lies within K76 (for example K76.6); collapsed to the 3-character parent.",
"Primary/idiopathic thrombocytopaenia lies within D69; collapsed to the 3-character parent.",
"Primary pulmonary hypertension lies within I27; collapsed to the 3-character parent.",
"Broad rheumatic-fever phenotype spans I00-I02; pragmatically represented by I00.",
"Secondary/other thrombocytopaenia lies within D69; collapsed to the 3-character parent.",
"Secondary pulmonary hypertension lies within I27; collapsed to the 3-character parent."))
for(i in seq_len(nrow(harm))){
  j<-which(map$cz_disease==harm$cz_disease[i]&is.na(map$code));if(!length(j))next
  cc<-harm$code[i];map[j,`:=`(code=cc,icd_description=icd[code==cc,description][1],mapping_source="final_manuscript_harmonization",mapping_confidence=harm$mapping_confidence[i],mapping_note=harm$mapping_note[i])]
}
fwrite(harm,file.path(out_root,"final_harmonization_choices.tsv"),sep="\t")

# Optional local override file retained for future corrections without editing
# the published-weight source.
manual_d<-file.path(raw_root,"cz_to_icd_manual_mapping.tsv")
if(file.exists(manual_d)){
  md<-fread(manual_d);if(!all(c("cz_disease","code")%in%names(md)))stop("Manual disease map needs cz_disease, code")
  for(i in seq_len(nrow(md))){j<-which(map$cz_disease==as.character(md$cz_disease[i]));if(!length(j))next;cc<-as.character(md$code[i]);if(!cc%in%icd$code)stop("Unknown manual ICD: ",cc);map[j,`:=`(code=cc,icd_description=icd[code==cc,description][1],mapping_source="manual_override",mapping_confidence="manual",mapping_note=if("note"%in%names(md))as.character(md$note[i])else mapping_note)]}
}
map[,code_in_current_paper:=!is.na(code)&code%in%final_codes]
map[,disease_mapping_status:=fcase(is.na(code),"unresolved_disease_mapping",code_in_current_paper,"mapped_to_current_paper_ICD",default="mapped_outside_current_paper")]
fwrite(map,file.path(out_root,"cz_disease_to_icd.tsv"),sep="\t")

# Protein/assay -> current canonical Olink column mapping.
X<-readRDS(x_file);pcols<-colnames(X);rm(X);gc(FALSE)
cm<-data.table(protein_column=pcols);cm[,gene_norm:=normalize_gene(protein_column)]
pm<-unique(cz[,.(protein_id,gene)]);pm[,gene_norm:=normalize_gene(gene)];pm[,`:=`(protein_column=NA_character_,n_column_matches=0L)]
for(i in seq_len(nrow(pm))){j<-which(cm$gene_norm==pm$gene_norm[i]);pm$n_column_matches[i]<-length(j);if(length(j)==1L)pm$protein_column[i]<-cm$protein_column[j]}
manual_p<-file.path(raw_root,"cz_protein_manual_mapping.tsv")
if(file.exists(manual_p)){
  mp<-fread(manual_p);if(!all(c("protein_id","protein_column")%in%names(mp)))stop("Manual protein map needs protein_id, protein_column")
  for(i in seq_len(nrow(mp))){pid<-as.character(mp$protein_id[i]);pc<-as.character(mp$protein_column[i]);if(!pc%in%pcols)stop("Manual protein column absent from canonical X: ",pc);j<-which(pm$protein_id==pid);if(length(j))pm[j,`:=`(protein_column=pc,n_column_matches=1L)]}
}
pm[,protein_mapping_status:=fcase(n_column_matches==1L&!is.na(protein_column),"matched",n_column_matches>1L,"ambiguous_multiple_columns",default="unmatched")]
fwrite(pm,file.path(out_root,"cz_protein_to_olink.tsv"),sep="\t")

# Per-model readiness for the CURRENT package.  Analysis readiness here means
# disease is in the paper and the complete published protein score is exactly
# reconstructable from the canonical proteome. Runtime prediction-input
# availability is checked by 02_evaluate_cz_sparse_scores.R.
cp<-merge(cz,pm[,.(protein_id,protein_column,protein_mapping_status)],by="protein_id",all.x=TRUE)
comp<-cp[,.(n_proteins_published=.N,n_proteins_matched=sum(protein_mapping_status=="matched",na.rm=TRUE),n_unique_columns=uniqueN(protein_column[protein_mapping_status=="matched"]),unmatched_proteins=paste(unique(protein_id[protein_mapping_status!="matched"]),collapse=";")),by=cz_disease]
ready<-merge(map,comp,by="cz_disease",all.x=TRUE)
ready[,complete_protein_mapping:=n_proteins_matched==n_proteins_published&n_unique_columns==n_proteins_published]
ready[,analysis_status:=fcase(disease_mapping_status!="mapped_to_current_paper_ICD",paste0("BLOCKED_",disease_mapping_status),!complete_protein_mapping,"BLOCKED_incomplete_protein_mapping",default="READY")]
fwrite(ready,file.path(out_root,"cz_model_readiness.tsv"),sep="\t")

fwrite(data.table(file=c(xlsx,icd_file,x_file,cfg$DISEASE_LIST),md5=unname(tools::md5sum(c(xlsx,icd_file,x_file,cfg$DISEASE_LIST)))),file.path(out_root,"input_hashes.tsv"),sep="\t")
writeLines(c(paste0("n_CZ_models=",nrow(models)),paste0("n_READY=",ready[analysis_status=="READY",.N]),paste0("n_current_paper_ICDs_with_READY_CZ=",uniqueN(ready[analysis_status=="READY",code]))),file.path(out_root,"COMPLETE"))
message("CZ reference built: ",out_root)
message("READY CZ models: ",ready[analysis_status=="READY",.N],"; unique current ICDs: ",uniqueN(ready[analysis_status=="READY",code]))
