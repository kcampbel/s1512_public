library(readxl)
library(data.table)
library(tidyverse)
library(patchwork)
library(ggpubr)

# Clinical data annotation
path <- read_excel("~/manuscript/s1512/S1512 Centralized path annotation v4 kmc.xlsx", sheet = "Cohort A",
                   skip = 3, na = "NA")
# clin <- read_excel("~/clin/s1512/S1512A_MSFINAL_UCLA.xlsx")#fread("~/clin/s1512/S1512A_16NOV22.csv")
clin <- fread("~/clin/s1512/S1512A_MSFINAL_UCLA_2025JUL09.csv")
oldclin <- read_excel("~/clin/s1512/S1512A_MSFINAL_UCLA.xlsx") %>% select(PATNO, RESP4, PATHRES)
# 272132 and 270057 ineligible/withdrew consent
SUBJECTS <- clin %>% dplyr::select(PATNO, RESP4, PATHRES) %>% left_join(oldclin, by = c("PATNO"), suffix = c("", "_old")) %>% left_join(path)
SUBJECTS %>% select(PATNO, matches("DX_BX"), matches("ONTX_BX"), matches("SURGERY_"), RESP4, PATHRES)

# Order response information# Order response informationPATHRES
response_table <- tibble(RESP4 = c('CR','INC','NASSF','NASSI','PR','STA','UCR','UPR'),
                         resp = c('CR','PD',NA,NA,'PR','SD','CR','PR'))
response_table$resp <- factor(response_table$resp, levels = c('CR','PR','SD','PD'))

# Use for numbers in CONSORT diagram
path %>% group_by(across(matches("DX_BX"))) %>% count
path %>% group_by(across(matches("ONTX_BX"))) %>% count
path %>% group_by(across(matches("SURGERY_"))) %>% count

SUBJECTS %>% filter(! PATNO %in% c(272132,270057)) %>% group_by(PATHRES, SURGERY_PATHOLOGICRESPONSE) %>% count

# Sample annotation
master_ss <- "/Users/katiecampbell/manuscript/s1512_tm/2024-10-16 s1512 specimen annotation.xlsx"
sa <- read_excel(master_ss, sheet = "Sample processing")
wes_sp <- sa %>% filter(specimen_type != "pbmc" & !is.na(wes.id) & wes.id != "DNE" & is.na(wes.exclusion)) %>%
  filter(subject %in% path$ID)
sa %>% filter(specimen_type == "pbmc" & !is.na(wes.id) & wes.id != "DNE" & is.na(wes.exclusion)) %>%
  filter(subject %in% path$ID) %>% select(wes.meanX_coverage) %>% summary
wes_sp$timepoint <- factor(wes_sp$timepoint, levels = c('Screening','OnTx- C2','Surgery'))
WESall <- wes_sp %>% mutate(s100.s100_percpos = ifelse(is.na(s100.s100_percpos), -1, s100.s100_percpos),
                            cd8.cd8_percpos = ifelse(is.na(cd8.cd8_percpos), -1, cd8.cd8_percpos)) %>%
  arrange(subject, timepoint, desc(cd8.cd8_percpos), desc(s100.s100_percpos), desc(wes.meanX_coverage)) %>%
  dplyr::select(subject, specimen, timepoint, s100.s100_percpos, cd8.cd8_percpos,
                wes.purity, wes.meanX_coverage, wes.perc_50X, wes.ploidy, 
                wes.experiment_name, wes.id, dna.id, library_name_mislabeled, wes.exclusion, wes.note) %>% 
  mutate(s100.s100_percpos = ifelse(s100.s100_percpos == -1, NA, s100.s100_percpos),
         cd8.cd8_percpos = ifelse(cd8.cd8_percpos == -1, NA, cd8.cd8_percpos))
WESremove <- fread("s1512a_lowquality.tsv")
WESrep <- wes_sp %>% mutate(s100.s100_percpos = ifelse(is.na(s100.s100_percpos), -1, s100.s100_percpos),
                            cd8.cd8_percpos = ifelse(is.na(cd8.cd8_percpos), -1, cd8.cd8_percpos)) %>%
  arrange(subject, timepoint, desc(cd8.cd8_percpos), desc(s100.s100_percpos), desc(wes.meanX_coverage)) %>%
  anti_join(WESremove) %>%
  group_by(subject) %>% slice_head(n = 1) %>%
  dplyr::select(subject, specimen, timepoint, s100.s100_percpos, cd8.cd8_percpos,
                wes.purity, wes.meanX_coverage, wes.ploidy, wes.id, dna.id) %>% 
  mutate(s100.s100_percpos = ifelse(s100.s100_percpos == -1, NA, s100.s100_percpos),
         cd8.cd8_percpos = ifelse(cd8.cd8_percpos == -1, NA, cd8.cd8_percpos))
# saveRDS(WESrep, file = "~/projects/desmoplastic/int_dat/WESrep/s1512a.rds")

WESall %>% group_by(subject, timepoint) %>% summarise(n = 1) %>% 
  spread(timepoint, n) %>% full_join(path, by = c("subject" = "ID")) %>% 
  group_by(`Screening`, `OnTx- C2`, across(matches("diagnostic")), across(matches("ontx"))) %>% count
WESall %>% group_by(subject, timepoint) %>% summarise(n = 1) %>% 
  spread(timepoint, n) %>% full_join(path, by = c("subject" = "ID")) %>% 
  group_by(`Screening`, `OnTx- C2`) %>% count

# Prepare genomics data LAST UPDATED 11/16/24
# # Variants
# dir <- "~/Google Drive/Shared drives/Ribas Lab- SWOG/Processed Data/WES outputs/variants"
# var <- lapply(list.files(dir, pattern = ".csv\\b", full.names = TRUE), fread) %>%
#   enframe %>% mutate(name = gsub("_somatic_fat_variants.csv", "", list.files(dir, pattern = ".csv\\b"))) %>%
#   unnest(value)
# varX <- var %>% group_by(sample, name) %>% count
# 
# # Check what's missing
# WESall %>% select(dna.id, wes.id, wes.perc_50X, library_name_mislabeled, wes.experiment_name, wes.exclusion, wes.note) %>% distinct %>%
#   mutate(insa = TRUE) %>%
#   left_join(varX, by = c("dna.id" = "sample")) %>% mutate(bydna = ifelse(!is.na(name), TRUE, NA)) %>%
#   left_join(varX, by = c("wes.id" = "sample"), suffix = c(".bydna", ".bywes")) %>% mutate(bywes = ifelse(!is.na(name.bywes), TRUE, NA)) %>%
#   filter(is.na(bydna) & is.na(bywes))
# WESvar <- WESall %>%
#   dplyr::select(subject, specimen, timepoint, dna.id, wes.id,
#                 library_name_mislabeled, wes.experiment_name,
#                 wes.perc_50X, s100.s100_percpos,
#                 wes.exclusion, wes.note) %>% distinct %>%
#   mutate(insa = TRUE) %>%
#   left_join(varX, by = c("dna.id" = "sample")) %>% mutate(bydna = ifelse(!is.na(name), TRUE, NA)) %>%
#   left_join(varX, by = c("wes.id" = "sample"), suffix = c(".bydna", ".bywes")) %>% mutate(bywes = ifelse(!is.na(name.bywes), TRUE, NA)) %>%
#   mutate(sample = ifelse(!is.na(bydna), dna.id, ifelse(!is.na(bywes), wes.id, NA))) %>%
#   filter(!is.na(sample) & is.na(wes.exclusion))
# WESvar <- WESvar %>% dplyr::select(subject, specimen, timepoint, sample)
# VAR <- var %>% filter(sample %in% WESvar$sample) %>%
#   filter(IMPACT %in% c('HIGH','MODERATE')) %>% rowwise %>%
#   mutate(collapsed.consequences = head(unlist(strsplit(Consequence, split = "&")), 1))
# 
# # Copy number segments
# dir <- "~/Google Drive/Shared drives/Ribas Lab- SWOG/Processed Data/WES outputs/Sequenza copy number segments"
# seg <- lapply(list.files(dir, pattern = ".t.v\\b", full.names = TRUE), fread) %>%
#   enframe(name = "topfile", value = "tm_value") %>% mutate(topfile = gsub(".segments.t.v\\b", "", list.files(dir, pattern = ".t.v\\b"))) %>%
#   unnest(tm_value)
# segX <- seg %>% group_by(file, topfile) %>% count %>% mutate(sample = gsub("_segments.txt", "", file)) %>%
#   group_by(sample) %>% mutate(tm = n()) %>% filter(tm==1 | grepl("repair", topfile)) %>% mutate(tm = NULL)
# WESall %>% select(dna.id, wes.id, wes.perc_50X, library_name_mislabeled, wes.experiment_name, wes.exclusion, wes.note) %>% distinct %>%
#   mutate(insa = TRUE) %>%
#   left_join(segX, by = c("dna.id" = "sample")) %>% mutate(bydna = ifelse(!is.na(file), TRUE, NA)) %>%
#   left_join(segX, by = c("wes.id" = "sample"), suffix = c(".bydna", ".bywes")) %>% mutate(bywes = ifelse(!is.na(topfile.bywes), TRUE, NA)) %>%
#   filter(is.na(bydna) & is.na(bywes))
# WESseg <- WESall %>%
#   select(subject, specimen, timepoint, dna.id, wes.id,
#          library_name_mislabeled, wes.experiment_name,
#          wes.perc_50X, s100.s100_percpos,
#          wes.exclusion, wes.note) %>% distinct %>%
#   mutate(insa = TRUE) %>%
#   left_join(segX, by = c("dna.id" = "sample")) %>% mutate(bydna = ifelse(!is.na(file), TRUE, NA)) %>%
#   left_join(segX, by = c("wes.id" = "sample"), suffix = c(".bydna", ".bywes")) %>% mutate(bywes = ifelse(!is.na(topfile.bywes), TRUE, NA)) %>%
#   mutate(sample = ifelse(!is.na(bydna), dna.id, ifelse(!is.na(bywes), wes.id, NA))) %>%
#   filter(!is.na(sample) & is.na(wes.exclusion))
# WESseg <- WESseg %>% select(subject, specimen, timepoint, sample, wes.perc_50X, s100.s100_percpos)
# SEG <- seg %>% mutate(sample = gsub("_segments.txt", "", file)) %>%
#   inner_join(segX) %>% filter(sample %in% WESseg$sample) %>% mutate(file = NULL, n = NULL)
# 
# library(GenomicRanges)
# library(biomaRt)
# segs_gr <- GRanges(seqnames = SEG$chromosome, IRanges(start = SEG$start.pos, end = SEG$end.pos))
# mcols(segs_gr) <- SEG[,c('CNt','A','B','sample')]
# #
# ensembl <- useMart(biomart="ensembl", dataset="hsapiens_gene_ensembl", host="https://www.ensembl.org")
# ensembl <- useDataset("hsapiens_gene_ensembl",mart=ensembl)
# gene_loc <- getBM(attributes = c('ensembl_gene_id','hgnc_symbol','chromosome_name','start_position','end_position'),
#                   filter = 'transcript_is_canonical', values = TRUE,
#                   mart = ensembl)
# gene_loc <- gene_loc %>% filter(chromosome_name %in% c(1:22,'X','Y')) %>% mutate(chromosome_name = paste0("chr", chromosome_name))
# gene_gr <- GRanges(seqnames = gene_loc$chromosome_name, IRanges(start = gene_loc$start_position, end = gene_loc$end_position))
# mcols(gene_gr) <- gene_loc[,c('ensembl_gene_id','hgnc_symbol')]
# #
# find_genes<- findOverlaps(gene_gr, segs_gr)
# gene_segs <- gene_gr[queryHits(find_genes)]
# mcols(gene_segs) <- c(mcols(gene_segs), as.data.frame(segs_gr[subjectHits(find_genes)]))
# #
# genes_cn <- as.data.frame(gene_segs) %>%
#   filter(seqnames %in% paste0("chr", 1:22) & hgnc_symbol != "")
# genes_cn <- genes_cn %>%
#   group_by(sample, ensembl_gene_id, hgnc_symbol, CNt, A, B) %>%
#   summarise(n = n()) %>% filter(n == 1)
# GENECN <- genes_cn %>% ungroup %>% dplyr::select(sample, hgnc_symbol, CNt, A, B) %>%
#   filter(! (A==1 & B==1)) %>%
#   mutate(status = case_when(CNt == 0 ~ "homozygous loss",
#                             B == 0 ~ "loh",
#                             CNt > 4 ~ "total cn>4",
#                             TRUE ~ "other alteration"))
# save(WESvar, WESseg, VAR, SEG, GENECN, file = "~/manuscript/s1512/s1512a/preprocessed_genomics.Rda")
load("~/manuscript/s1512/s1512a/preprocessed_genomics.Rda")

# Load colors and theme elements
load("~/dat/shared/palettes.Rda")
geom_text_sizes <- 7*0.36
text_sizes <- 10
title_sizes <- 10
add_theme <- list(theme_bw(),
                  theme(text = element_text(size = text_sizes), title = element_text(size = title_sizes)))

##### TMB #####
tmb <- VAR %>% filter(tumorVAF>0.05) %>% group_by(sample) %>% count %>%
  left_join(WESvar) %>% left_join(WESall) %>%
  rowwise %>% mutate(TMB = n/(wes.perc_50X*35694053/1e6))

#### Genetic drivers/alterations ####
# A: ckb has information about gene variants (complex cancer genomic profiles database), here we are just creating a dataset that has all the relevant information we need
ckb <- fread("~/tm/ckb_gene_variant_table.tsv")
ckb <- ckb %>% mutate(Variant_ = ifelse(grepl("^(\\w+\\d+)(\\w+|\\*|\\?)\\b", Variant), gsub("^(\\w+\\d+)(\\w+|\\*|\\?)\\b", "\\1", Variant), NA))
ckb <- tibble(Gene = "NRAS", "Variant" = "GQ60-61GK", "Impact" = "missense", "Protein Effect" = "loss of function - predicted") %>% full_join(ckb)
ckb_kras <- ckb %>% filter(Gene == "NRAS") %>% mutate(Gene = "KRAS")
ckb_other <- c('B2M','JAK1')

# Perfect Gene/Mutation match for known function (KRAS is not included in the publicly available database, but known to be similar to HRAS/NRAS)
#A: Adding CKB descriptions to our variants, do not fully understand this besides it is making a more complete Variant matrix
#basically this is adding descriptions, creating different dataframes to update description columns programatically based on groups
VARperfect <- VAR %>% filter(tumorVAF>0.05) %>% inner_join(ckb, by = c("SYMBOL" = "Gene", "Mutation" = "Variant")) %>%
  mutate(in_ckb = TRUE)
VARperfect_kras <- VAR %>% filter(tumorVAF>0.05) %>% inner_join(ckb_kras, by = c("SYMBOL" = "Gene", "Mutation" = "Variant")) %>%
  mutate(in_ckb = NA)

VARnf1 <- VAR %>% filter(SYMBOL == "NF1" & tumorVAF>0.05) %>% 
  mutate(`Protein Effect` = ifelse(IMPACT == "HIGH", "loss of function - predicted", "unknown"),
         in_ckb = NA)
VAR_ <- VARperfect %>% full_join(VARperfect_kras) %>% full_join(VARnf1)
# Add in anything outside of ckb
VAR_ <- VAR %>% filter(tumorVAF>0.05 & SYMBOL %in% union(ckb$Gene, c(ckb_kras$Gene, ckb_other))) %>% anti_join(VAR_) %>% 
  mutate(`Protein Effect` = ifelse(IMPACT == "HIGH", "loss of function - predicted", "unknown"), in_ckb = NA) %>%
  full_join(VAR_)
# saveRDS(VAR_, file = "~/projects/desmoplastic/int_dat/VAR_/s1512a.rds")

# Get copy number gains and deep deletions
#A: filter for just those in ckb
GENECN_ <- GENECN %>% filter(hgnc_symbol %in% union(ckb$Gene, c(ckb_kras$Gene, ckb_other)) & status %in% c('homozygous loss','total cn>4'))


##### Prep plot inputs #####
# Summarize at the patient level
SUBJECTS_ <- SUBJECTS %>% mutate(subject = ID) %>% left_join(response_table)
TMBxSUB <- tmb %>% inner_join(WESrep) %>% inner_join(SUBJECTS_) #A: join the subject level repsonse information with the TMB
VARxSUB <- VAR_ %>% left_join(WESvar) %>% inner_join(WESrep) %>% #A: join the individual variants data with the WES / subject data
  inner_join(SUBJECTS_)
GENECNxSUB <- GENECN_ %>% left_join(WESseg) %>% inner_join(WESrep) %>% #A: join the grouped gene data with the WES / subject data
  inner_join(SUBJECTS_)

#
impact_levels <- c('gain of function','gain of function - predicted',
                   'loss of function','loss of function - predicted',
                   'no effect','no effect - predicted',
                   'unknown',
                   'homozygous loss',#'loh',
                   'total cn>4')
VARxSUB$description <- factor(VARxSUB$`Protein Effect`, levels = impact_levels)
GENECNxSUB$description <- factor(GENECNxSUB$status, levels = impact_levels)

# Quantify mutation rates to sort genes
tmp <- select(GENECNxSUB, subject, specimen, hgnc_symbol)
ngene_sort <- select(VARxSUB, subject, specimen, SYMBOL) %>% 
  full_join(tmp, by = c("subject", "specimen", "SYMBOL" = "hgnc_symbol")) %>% 
  group_by(subject, SYMBOL) %>% summarise() %>% 
  group_by(SYMBOL) %>% count() %>% filter(n>2) %>% arrange(desc(n))
n_subjects <- WESrep %>% inner_join(SUBJECTS_)
mut_rate <- VARxSUB %>% 
  arrange(description) %>% group_by(subject, resp, SYMBOL) %>%
  slice_head(n = 1) %>% group_by(subject, resp, SYMBOL, description) %>% summarise(n = 1, freq = 1/nrow(n_subjects))
mut_rate <- mut_rate %>% group_by(SYMBOL, description) %>% summarise(freq = sum(freq)) %>%
  filter(freq>(3/nrow(n_subjects)))
#
gene_sort <- ngene_sort$SYMBOL
VARxSUB$SYMBOL <- factor(VARxSUB$SYMBOL, levels = gene_sort)
GENECNxSUB$SYMBOL <- factor(GENECNxSUB$hgnc_symbol, levels = gene_sort)
mut_rate$SYMBOL <- factor(mut_rate$SYMBOL, levels = gene_sort)
#
sub_sort <- VARxSUB %>% full_join(GENECNxSUB) %>% full_join(TMBxSUB) %>%
  arrange(SYMBOL, description, desc(TMB), resp)
TMBxSUB$subject <- factor(TMBxSUB$subject, levels = unique(sub_sort$subject))
VARxSUB$subject <- factor(VARxSUB$subject, levels = unique(sub_sort$subject))
GENECNxSUB$subject <- factor(GENECNxSUB$subject, levels = unique(sub_sort$subject))

#
blank <- expand.grid(unique(sub_sort$subject), gene_sort, impact_levels) %>% 
  as.data.frame %>% dplyr::rename("subject" = "Var1", "SYMBOL" = "Var2", "description" = "Var3") %>%
  left_join(SUBJECTS_)
blank$SYMBOL <- factor(blank$SYMBOL, levels = gene_sort)
blank$subject <- factor(blank$subject, levels = unique(sub_sort$subject))

# Plot oncoprint
impact_colors <- c(flatui_aussie$`pure apple`, flatui_aussie$`june bud`,
                   flatui_aussie$`carmine pink`, flatui_aussie$`pink glamour`,
                   flatui_aussie$`hint of ice`, flatui_aussie$`coastal breeze`,
                   flatui_aussie$`exodus fruit`,
                   flatui_aussie$`deep cove`, #flatui_aussie$`quince jelly`,
                   flatui_aussie$`turbo`)

# Plot 1: TMB 
tmb_barplot <- ggplot(data = TMBxSUB, aes(x = as.numeric(subject))) +
  geom_tile(data = blank, aes(y = 1), fill = NA, colour = NA) +
  geom_col(aes(y = ifelse(TMB<1, 0.01, log10(TMB))), fill = flatui_aussie$`deep koamaru`, width = 0.7, colour = NA) +
  coord_cartesian(expand = 0) +
  scale_y_continuous(limits = c(0, 3.1),
                     breaks = c(1,2,3), labels = c(10,100,1000)) +
  labs(y = "TMB (Mut/Mb)") +
  add_theme +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.title.x = element_blank(),
        axis.title.y = element_text(angle = 0, vjust = 0.5),
        strip.background = element_blank(), strip.text = element_blank(),
        plot.margin = unit(c(0,0,0,1), 'line'),
        panel.grid.minor.x = element_blank(), panel.grid.major.x = element_blank())

# Plot 2: Sample timepoint used
# timepoint: baseline, ontx c2, prior to pd1
timepoint_colors <- list("Screening" = flatui_aussie$`coastal breeze`,
                         "OnTx- C2" = flatui_aussie$`middle blue`)
timepoint_colorbar <- ggplot(data = TMBxSUB, aes(x = as.numeric(subject))) +
  geom_blank(data = blank) +
  geom_tile(aes(y = 1, fill = timepoint), colour = 'white') +
  coord_cartesian(expand = 0) +
  scale_fill_manual(values = timepoint_colors) +
  scale_y_reverse(breaks = 1:1, labels = c('time')) +
  labs(y = NULL, fill = "WES Timepoint") +
  guides(fill = guide_legend(override.aes = list(colour = 'black'), title.position = "top", nrow=2)) +
  add_theme +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.title.x = element_blank(),
        axis.title.y = element_text(angle = 0, vjust = 0.5),
        strip.background = element_blank(), strip.text = element_blank(),
        plot.margin = unit(c(0,0,0,1), 'line'),
        panel.grid.minor = element_blank(), panel.grid.major = element_blank())

frac_altered <- ngene_sort %>% mutate(freq = n/nrow(n_subjects))
mutrate_barplot <- ggplot(data = NULL, aes(x = freq, y = factor(SYMBOL, levels = rev(gene_sort)),
                                           fill = factor(description, levels = rev(impact_levels)))) +
  geom_col(data = frac_altered, fill = flatui_aussie$`deep koamaru`, width = 0.7) +
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.15))) +
  scale_y_discrete(drop = FALSE) +
  scale_fill_manual(breaks = impact_levels, values = impact_colors, drop = FALSE) +
  guides(colour = guide_legend(override.aes = list(fill = NA), title.position = "top"),
         fill = guide_legend(override.aes = list(colour = 'black', linewidth = 0.25), nrow = 7, title.position = "top")
  ) +
  labs(x = "Frac altered") +
  add_theme +
  theme(axis.text.y = element_blank(), axis.title.y = element_blank(),
        plot.margin = unit(c(0,1,0,0), 'line'))


# Plot 6: Oncoprint
VARxSUB_ <- VARxSUB %>% arrange(description, in_ckb) %>%
  group_by(subject, SYMBOL) %>% slice_head(n = 1)
oncoprint <- ggplot(data = blank, aes(x = as.numeric(subject), y = as.numeric(SYMBOL), fill = description)) +
  # Aesthetics: Keep heights expanded outside of tile
  #A Changed!!!!!! Added another blank with all categories filled so that all categories would display on legend
  geom_tile(data = blank, aes(fill = description), colour = 'white', show.legend=TRUE) +
  geom_tile(data = blank, fill = 'grey95', colour = 'white') +
  # Copy number layer
  geom_tile(data = GENECNxSUB, aes(fill = description), colour = 'white') +
  # Mutation layer
  geom_tile(data = VARxSUB_, aes(fill = description, colour = factor(in_ckb)), height = 0.6, width = 0.6, size = 0.4) +
  # Axes/limits
  coord_cartesian(expand = 0) +
  scale_y_reverse(breaks = 1:length(gene_sort), labels = gene_sort,
                  sec.axis = sec_axis(~., breaks = 1:length(gene_sort), labels = gene_sort)) +
  scale_x_continuous(breaks = 1:length(levels(blank$subject)), labels = levels(blank$subject)) +
  # Scales
  scale_fill_manual(breaks = impact_levels, values = impact_colors, drop = FALSE) +
  scale_colour_manual(values = c('black'), na.value = NA, na.translate = FALSE) +
  # Theme elements
  guides(colour = guide_legend(override.aes = list(fill = NA), title.position = "top"),
         fill = guide_legend(override.aes = list(colour = 'black', linewidth = 0.25), nrow = 7, title.position = "top")
  ) +
  labs(colour = "Mutation in CKB", fill = "Alteration",
       # x = paste0("Patient (n=", length(levels(blank$subject)), ")"),
       y = "Gene") +
  add_theme +
  theme(axis.text.y = element_text(face = 'italic'), axis.text.y.right = element_text(hjust = 0.5),
        # axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.title.x = element_blank(),
        axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
        axis.title.y = element_text(angle = 0, vjust = 0.5),
        strip.background = element_blank(), strip.text = element_blank(),
        plot.margin = unit(c(0,0,0,1), 'line'),
        panel.grid.minor = element_blank(), panel.grid.major = element_blank())

# Plot 2: Patient metadata
# resp = CR, PR, SD, PD (4 groups)
resp_colors <- list("CR" = flatui_aussie$`pure apple`, "PR" = flatui_aussie$`june bud`,
                    "SD" = flatui_aussie$blurple, "PD" = flatui_aussie$`carmine pink`)
sub_colorbar <- ggplot(data = TMBxSUB, aes(x = as.numeric(subject))) +
  geom_blank(data = blank) +
  geom_tile(aes(y = 2, fill = resp), colour = 'white') +
  coord_cartesian(expand = 0) +
  scale_y_reverse(breaks = 2, labels = c('bor')) +
  scale_x_continuous(breaks = 1:length(levels(blank$subject)), labels = levels(blank$subject)) +
  scale_fill_manual(breaks = names(resp_colors),
                    values = resp_colors,
                    na.value = 'grey90') +
  labs(y = "Patient", 
       x = paste0("Patient (n=", length(levels(blank$subject)), ")"),
       fill = "Patient\nmetadata") +
  # guides(fill = guide_legend(nrow=4)) +
  add_theme +
  theme(axis.title.y = element_text(angle = 0, vjust = 0.5),
        axis.text.x = element_blank(), axis.ticks.x = element_blank(), #axis.title.x = element_blank(),
        # axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
        strip.background = element_blank(), strip.text = element_blank(),
        plot.margin = unit(c(0,0,1,1), 'line'),
        panel.grid.minor = element_blank(), panel.grid.major = element_blank())

# Plot 4: Sample purity
purity_colorbar <- ggplot(data = TMBxSUB, aes(x = as.numeric(subject))) +
  geom_blank(data = blank) +
  geom_tile(aes(y = 1, fill = cut(wes.purity, seq(0, 1, 0.25))), colour = 'white') +
  coord_cartesian(expand = 0) +
  scale_fill_viridis_d(option = 'magma') +
  scale_y_reverse(breaks = 1:1, labels = c('purity')) +
  labs(y = "Sample", fill = "Tumor\npurity") +
  guides(fill = guide_legend(override.aes = list(colour = 'black', size = 0.25))) +
  add_theme +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.title.x = element_blank(),
        axis.title.y = element_text(angle = 0, vjust = 0.5),
        strip.background = element_blank(), strip.text = element_blank(),
        plot.margin = unit(c(0,0,0,1), 'line'),
        panel.grid.minor = element_blank(), panel.grid.major = element_blank())

# Plot: Central path
# TMBxSUB$diagnostic_desmoplastic <- factor(TMBxSUB$diagnostic_desmoplastic, levels = c('confirmed desmoplastic melanoma','not confirmed as desmoplastic melanoma'))
# path_colorbar <- ggplot(data = TMBxSUB, aes(x = as.numeric(subject))) +
#   geom_blank(data = blank) +
#   geom_tile(aes(y = 1, fill = diagnostic_desmoplastic), colour = 'white') +
#   coord_cartesian(expand = 0) +
#   scale_fill_manual(values = c(flatui_aussie$`wizard hat`, flatui_aussie$`quince jelly`),
#                     na.value = flatui_aussie$`soaring eagle`,
#                     labels = c(levels(TMBxSUB$diagnostic_desmoplastic), "diagnostic bx not available")) +
#   scale_y_reverse(breaks = 1:1, labels = c("biopsy")) +
#   labs(y = "Central pathology", fill = "Diagnostic biopsy") +
#   guides(fill = guide_legend(override.aes = list(colour = 'black', size = 0.25))) +
#   add_theme +
#   theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.title.x = element_blank(),
#         axis.title.y = element_text(angle = 0, vjust = 0.5),
#         strip.background = element_blank(), strip.text = element_blank(),
#         plot.margin = unit(c(0,0,0,1), 'line'),
#         panel.grid.minor = element_blank(), panel.grid.major = element_blank())

# Plot 5: Sample ploidy
ploidy_colorbar <- ggplot(data = TMBxSUB, aes(x = as.numeric(subject))) +
  geom_blank(data = blank) +
  geom_tile(aes(y = 1, fill = wes.ploidy), colour = 'white') +
  coord_cartesian(expand = 0) +
  scale_fill_distiller(palette = 'Blues', direction = 1, 
                       limits = c(1.5,4.5), breaks = c(2, 3, 4), labels = c(2,3,'>4'),
                       oob = scales::squish) +
  scale_y_reverse(breaks = 1:1, labels = c('ploidy')) +
  labs(y = NULL, fill = "Tumor\nploidy") +
  guides(fill = guide_colorbar(ticks.colour = 'black')) +
  add_theme +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.title.x = element_blank(),
        axis.title.y = element_text(angle = 0, vjust = 0.5),
        strip.background = element_blank(), strip.text = element_blank(),
        plot.margin = unit(c(0,0,0,1), 'line'),
        panel.grid.minor = element_blank(), panel.grid.major = element_blank())

tmb_barplot + plot_spacer() + 
  (oncoprint) + (mutrate_barplot) + 
  purity_colorbar + plot_spacer() +
  ploidy_colorbar + plot_spacer() +
  (timepoint_colorbar) + plot_spacer() + 
  # path_colorbar + plot_spacer() +
  (sub_colorbar ) + plot_spacer() + 
  plot_layout(ncol = 2, widths = c(4,1),
              heights = c(#length(gene_sort)/4,
                length(gene_sort)/4,
                length(gene_sort),
                1,1,1,1), 
              guides = 'collect') &
  theme(panel.background = element_rect(fill = NA, colour = NA), 
        plot.margin = unit(c(0,0,0,0), 'line'),
        legend.position = "none"
  )
# ggsave("~/manuscript/s1512/s1512b/oncoprint.pdf", height = 7, width = 7)

# justif <- c(0,1)
# oncoprint_l <- as_ggplot(get_legend(oncoprint + theme(legend.position = 'bottom', legend.justification = justif)))
# ploidy_l <- as_ggplot(get_legend(ploidy_colorbar + theme(legend.direction = 'vertical', legend.position = 'bottom', legend.justification = justif)))
# purity_l <- as_ggplot(get_legend(purity_colorbar + theme(legend.direction = 'vertical', legend.position = 'bottom', legend.justification = justif)))
# sub_l <- as_ggplot(get_legend(sub_colorbar + theme(legend.direction = 'vertical', legend.position = 'bottom', legend.justification = justif)))
# timepoint_l <- as_ggplot(get_legend(timepoint_colorbar + theme(legend.direction = 'vertical', legend.position = 'bottom', legend.justification = justif)))
# path_l <- as_ggplot(get_legend(path_colorbar + theme(legend.direction = 'vertical', legend.position = 'bottom', legend.justification = justif)))
# 
# layout <- "
# AAABCF
# AAADEF
# "
# oncoprint_l + purity_l + ploidy_l + timepoint_l + path_l + sub_l +
#   plot_layout(design = layout)
# ggsave("~/manuscript/s1512/s1512b/oncoprint_legend.pdf", height = 4, width = 7)
# 
# # Three four TMB cases
# TMBxSUB %>% filter(TMB<10)
# # PT0527 # CR, diagnostic biopsy contained tumor, but was not desmoplastic (wasn't sequenced), ontx biopsy did contain tumor, and was desmoplastic, pPR
# # PT0723 # PR, diagnostic biopsy confirmed desmoplastic (not sequenced), ontx had some tumor not desmo, pPR
# # PT0772 # PR, diagnostic biopsy confirmed desmoplastic (not sequenced), ontx does not have tumor, pCR
# # PT0789 # PR diagnostic biopsy confirmed desmoplastic (sequenced/shown), ontx does have some desmo, pPR
# SUBJECTS %>% filter(ID %in% c('PT0527','PT0723','PT0772','PT0789'))
 
SUBJECTS_ %>% filter(subject == "PT0674")
WESrep %>% filter(subject == "PT0674")
WESvar %>% filter(subject == "PT0674")

WESvar %>% filter(subject == "PT0773") %>% inner_join(VAR_)

##### Final figure #####
new_muttypes <- tibble(collapsed.consequences = c("frameshift_variant","missense_variant","splice_acceptor_variant","stop_gained"),
       muttype = c("Frameshift","Missense","Splice acceptor", "Nonsense"))
new_muttypes$muttype <- factor(new_muttypes$muttype, levels = c('Missense','Nonsense','Frameshift','Splice acceptor'))
newVARxSUB_ <- VARxSUB_ %>% left_join(new_muttypes)

addgenes <- c("B2M","JAK1","JAK2","BRAF")
newgene_sort <- newVARxSUB_ %>% filter(!is.na(SYMBOL)) %>% group_by(subject, SYMBOL) %>% count %>% 
  group_by(SYMBOL) %>% count(name = "genecount") %>% filter(genecount>4 | SYMBOL %in% addgenes) %>% arrange(-genecount)
newgene_sort$SYMBOL <- factor(newgene_sort$SYMBOL, levels = newgene_sort$SYMBOL)

final_shown_meta <- WESrep %>% inner_join(TMBxSUB)
final_shown_meta$PATHRES <- factor(final_shown_meta$PATHRES, levels = c('Y','N'))
final_shown_meta$SURGERY_PATHOLOGICRESPONSE <- factor(final_shown_meta$SURGERY_PATHOLOGICRESPONSE, 
                                                      levels = c('pCR','pPR with near pCR','NR'))
final_shown_vars <- final_shown_meta %>% inner_join(newVARxSUB_) %>% left_join(newgene_sort)
final_shown_vars$PATHRES <- factor(final_shown_vars$PATHRES, levels = c('Y','N'))
final_shown_vars$SURGERY_PATHOLOGICRESPONSE <- factor(final_shown_vars$SURGERY_PATHOLOGICRESPONSE, 
                                                      levels = c('pCR','pPR with near pCR','NR'))
final_shown_vars$SYMBOL <- factor(final_shown_vars$SYMBOL, levels = newgene_sort$SYMBOL)
final_shown_vars <- final_shown_vars %>% arrange(PATHRES, SURGERY_PATHOLOGICRESPONSE, SYMBOL, -TMB, subject)
final_shown_vars$SYMBOL <- factor(final_shown_vars$SYMBOL, levels = unique(final_shown_vars$SYMBOL))
final_shown_vars$subject <- factor(final_shown_vars$subject, levels = unique(final_shown_vars$subject))
final_shown_meta$subject <- factor(final_shown_meta$subject, levels = levels(final_shown_vars$subject))

newblank <- tibble(SYMBOL = list(levels(final_shown_vars$SYMBOL)), subject = list(levels(final_shown_vars$subject))) %>%
  unnest(SYMBOL) %>% unnest(subject)
newblank$SYMBOL <- factor(newblank$SYMBOL, levels = levels(final_shown_vars$SYMBOL))
newblank$subject <- factor(newblank$subject, levels = levels(final_shown_vars$subject))

#
tag_loh <- newgene_sort %>% inner_join(GENECN, by = c("SYMBOL" = "hgnc_symbol")) %>%
  inner_join(WESvar) %>% inner_join(WESrep) %>% filter(status == "loh")
tag_loh$SYMBOL <- factor(tag_loh$SYMBOL, levels = levels(final_shown_vars$SYMBOL))
tag_loh$subject <- factor(tag_loh$subject, levels = levels(final_shown_vars$subject))

tag <- filter(final_shown_vars, SYMBOL == "BRAF", description == "gain of function")
tag_data <- tag %>% group_by(subject, SYMBOL) %>%
  summarise(x = list(c(as.numeric(subject)-0.5, as.numeric(subject), as.numeric(subject)-0.5)),
            y = list(c(as.numeric(SYMBOL)-0.5, as.numeric(SYMBOL)-0.5, as.numeric(SYMBOL)))) %>%
  unnest(x, y)
tag_loh <- final_shown_vars %>% select(SYMBOL, subject) %>% distinct %>%
  inner_join(tag_loh) %>%
  group_by(subject, SYMBOL) %>%
  summarise(x = list(c(as.numeric(subject)+0.5, as.numeric(subject), as.numeric(subject)+0.5)),
            y = list(c(as.numeric(SYMBOL)-0.5, as.numeric(SYMBOL)-0.5, as.numeric(SYMBOL)))) %>%
  unnest(x, y)

newoncoprint <- ggplot(data = NULL, aes(x = as.numeric(subject), y = as.numeric(SYMBOL))) +
  geom_tile(data = newblank, fill = 'grey90', colour = 'white', size = 0.25) +
  geom_tile(data = final_shown_vars, aes(fill = muttype), colour = 'white', size = 0.25) +
  scale_fill_manual(values = c("#130f40","#eb4d4b","#22a6b3","#f9ca24")) +
  # BRAF tag
  geom_polygon(data = tag_data, aes(x = x, y = y, colour = "BRAF V600E"), fill = "#badc58", size = 0.25) +
  # LOH data
  geom_polygon(data = tag_loh, aes(x = x, y = y, colour = "LOH", group = interaction(subject, SYMBOL)), 
               fill = "#686de0", size = 0.25) +
  scale_colour_manual(values = c("black","black")) +
  coord_cartesian(expand = 0) +
  scale_y_reverse(breaks = 1:length(levels(final_shown_vars$SYMBOL)), labels = levels(final_shown_vars$SYMBOL)) +
  scale_x_continuous(breaks = 1:length(levels(final_shown_vars$subject)), labels = levels(final_shown_vars$subject)) +
  labs(fill = "Mutation type", colour = "") +
  theme_bw() +
  theme(#axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5), 
        axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.title.x = element_blank(),
        axis.text.y = element_text(face = 'italic', hjust = 0.5), axis.title.y = element_blank())

newmutrate <- final_shown_vars %>% group_by(SYMBOL) %>% count() %>% filter(!is.na(SYMBOL)) %>% 
  mutate(frac = n/length(levels(final_shown_vars$subject)))
newmutrate$SYMBOL <- factor(newmutrate$SYMBOL, levels = rev(levels(final_shown_vars$SYMBOL)))
newmutrateplot <- ggplot(data = newmutrate, aes(x = frac, y = SYMBOL)) +
  geom_col(fill = "#130f40") +
  scale_x_reverse(limits = c(0.8, 0), breaks = seq(0, 1, 0.25), labels = c(0, 0.25, 0.5, 0.75, 1)) +
  labs(y = "Gene", x= "Frac. mutated") +
  theme_bw() +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())

compare_means(TMB ~ PATHRES, final_shown_meta, method = "wilcox.test")
newtmbplot <- ggplot(data = final_shown_meta, aes(x = as.numeric(subject), y = ifelse(TMB<1, 0.1, log10(TMB)))) +
  geom_text(data = filter(final_shown_meta, TMB<1), label = "*", vjust = 0, size = 21*0.36) +
  geom_col(width = 0.8, fill = "#130f40") +
  geom_hline(yintercept = 1, colour = 'red', alpha = 0.5) +
  coord_cartesian(expand = 0) +
  scale_y_continuous(limits = c(-0.1, 2.9), 
                     breaks = log10(c(1,10,100,1000)), labels = c(0, 10, 100, 1000),
                     minor_breaks = log10(c(5,50,500,1500))) +
  scale_x_continuous(limits = c(0.5, length(levels(final_shown_vars$subject))+0.5), breaks = 1:length(levels(final_shown_vars$subject)), labels = levels(final_shown_vars$subject)) +
  theme_bw() +
  theme(axis.title.y = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.title.x = element_blank())

final_shown_meta %>%
  group_by(resp, RESP4) %>% count
final_shown_meta %>% select(subject, PATNO, RESP4, PATHRES, matches("_old")) %>% filter(PATHRES != PATHRES_old)
newmetaplot <- ggplot(final_shown_meta, aes(x = as.numeric(subject))) +
  geom_tile(aes(y = 1, fill = resp), colour = 'white', size = 0.25) +
  geom_tile(aes(y = 2, fill = PATHRES), colour = 'white', size = 0.25) +
  geom_point(aes(y = 2, shape = SURGERY_PATHOLOGICRESPONSE), fill = '#6ab04c', size = 2) +
  coord_cartesian(expand = 0) +
  scale_y_continuous(breaks = 1:2,
                     labels = c("C", "P")) +
  scale_fill_manual(values = c("#6ab04c", "#badc58","#4834d4","#eb4d4b","grey90",
                               "#be2edd","#95afc0"),
                    labels = c("CR","PR","SD","PD","Not assessed","pCR","Not pCR")) +
  scale_shape_manual(values = c(23, 17, 1), na.value = 4,
                     labels = c("pCR","pPR with near pCR","NR","Sample not available for central review")) +
  labs(fill = "Metadata", x = paste0("Patient (n=", nrow(final_shown_meta),")"),
       shape = "Pathologic response (central review)") +
  theme_bw() +
  theme(axis.title.y = element_blank(),
        axis.text.x = element_blank(), axis.ticks.x = element_blank())

plot_spacer() + newtmbplot +
  newmutrateplot + newoncoprint +
  plot_spacer() + newmetaplot +
  plot_layout(guides = 'collect', nrow = 3, heights = c(3, 7, 1), widths = c(1, 2)) &
  theme(text = element_text(size = 10), title = element_text(size = 10), axis.text = element_text(size = 10), legend.position = 'bottom')
# ggsave("~/manuscript/s1512/s1512a_naturecancer/figures/oncoprint_raw.pdf", width = 180, height = 150, units = 'mm', family="ArialMT")

##### REVISIONS: Copy number #####
dir <- "~/Google Drive/Shared drives/Ribas Lab- SWOG/Processed Data/WES outputs/Sequenza copy number segments"
seg <- lapply(list.files(dir, pattern = ".t.v\\b", full.names = TRUE), fread) %>%
  enframe(name = "topfile", value = "tm_value") %>% mutate(topfile = gsub(".segments.t.v\\b", "", list.files(dir, pattern = ".t.v\\b"))) %>%
  unnest(tm_value)
segX <- seg %>% group_by(file, topfile) %>% count %>% mutate(sample = gsub("_segments.txt", "", file)) %>%
  group_by(sample) %>% mutate(tm = n()) %>% filter(tm==1 | grepl("repair", topfile)) %>% mutate(tm = NULL)
seg <- WESrep %>% inner_join(WESseg) %>% inner_join(segX) %>% inner_join(seg)

library(BSgenome.Hsapiens.UCSC.hg38)
chr_lengths <- seqlengths(BSgenome.Hsapiens.UCSC.hg38)[1:22]
chr_lengths <- chr_lengths %>% enframe(name = "chromosome", value = "length")
chr_lengths$chromosome <- factor(chr_lengths$chromosome, levels = paste0("chr", 1:22))
seg <- seg %>% inner_join(chr_lengths)
seg$chromosome <- factor(seg$chromosome, levels = paste0("chr", 1:22))
seg$subject <- factor(seg$subject, levels = levels(final_shown_vars$subject))
ploidies <- split(WESrep$wes.ploidy, WESrep$subject)
gradient <- RColorBrewer::brewer.pal(n=5, name = "RdBu") %>% rev()
gradient <- gradient[c(1,3:5)]
left <- ggplot(data = NULL) +
  geom_rect(data = chr_lengths, aes(xmin = 0, xmax = length, ymin = -Inf, ymax = Inf), colour = NA, fill = NA) +
  geom_rect(data = seg, aes(xmin = start.pos, xmax = end.pos, ymin = as.numeric(subject)-0.5, ymax = as.numeric(subject)+0.5, fill = CNt), colour = NA) +
  scale_y_reverse(breaks = 1:length(levels(seg$subject)), labels = levels(seg$subject),
                  sec.axis = sec_axis(~ ., breaks = 1:length(levels(seg$subject)), labels = ploidies[levels(seg$subject)])) +
  scale_fill_gradientn(colours = gradient,
                       values = scales::rescale(c(0, 2, 4, 5)),  # sets 2.5 (midpoint) to be the center
                       breaks = c(0, 2, 4, 5),
                       labels = c(0,2,4,">5"),
                       limits = c(0, 5.1),
                       oob = scales::squish) +
  coord_cartesian(expand = 0) +
  facet_grid(. ~ chromosome, scales = 'free_x', space = 'free_x') +
  labs(y = "Patient") +
  guides(fill = guide_colorbar(ticks.colour = 'black', frame.colour = 'black', ticks.linewidth = 0.1, frame.linewidth = 0.1)) +
  theme_bw() +
  theme(text = element_text(size = 7), title = element_text(),
        strip.background = element_blank(),
        axis.ticks.x = element_blank(), axis.text.x = element_blank(),
        panel.spacing.x = unit(0, 'pt'),
        panel.grid = element_blank(), strip.clip = "off",
        strip.text.x = element_text(size = 5, hjust = 0, angle = 45, vjust = 0),
        axis.ticks = element_line(size = 0.1), panel.border = element_rect(linewidth = 0.1, colour = 'black'),
        axis.text.y.right = element_text(face = 'bold.italic'),
        legend.position = 'bottom', legend.title.position = 'top', legend.justification = 'left')
right <- ggplot(final_shown_meta, aes(x = as.numeric(subject))) +
  geom_tile(aes(y = 1, fill = resp), colour = 'white', size = 0.25) +
  geom_tile(aes(y = 2, fill = PATHRES), colour = 'white', size = 0.25) +
  geom_point(aes(y = 2, shape = SURGERY_PATHOLOGICRESPONSE), fill = '#6ab04c', size = 2) +
  scale_x_reverse() +
  coord_flip(expand = 0) +
  scale_y_continuous(breaks = 1:2,
                     labels = c("Clin.", "Path.")) +
  scale_fill_manual(values = c("#6ab04c", "#badc58","#4834d4","#eb4d4b","grey90",
                               "#be2edd","#95afc0"),
                    labels = c("CR","PR","SD","PD","Not assessed","pCR","Not pCR")) +
  scale_shape_manual(values = c(23, 17, 1), na.value = 4,
                     labels = c("pCR","pPR with near pCR","NR","Sample not available for central review")) +
  labs(fill = "Metadata", x = paste0("Patient (n=", nrow(final_shown_meta),")"),
       shape = "Pathologic response (central review)") +
  theme_bw() +
  theme(axis.title.x = element_blank(),
        axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        axis.title = element_blank(),
        axis.text.x = element_text(size = 5, angle = 45, hjust = 1, vjust = 1),
        axis.ticks = element_line(size = 0.1), panel.border = element_rect(linewidth = 0.1, colour = 'black'),
        legend.position = 'none')

left + right + plot_layout(widths = c(12,1))
ggsave("~/manuscript/s1512/s1512a_revision/chromosome_copynumber.pdf", height = 3.9, width = 8)
##### END #####