#### ### ----------------- ### ####
# Nicholas Judd - njudd.com
# Stockholm University & Donders Institute
# File: p2.1_IRT_CodecSplit.R - Created on 2026-04-16
#### ### ----------------- ### ####

# Goals:

# pick 25 items to overlap

# maybe make sure they overlap with the Raven's

# if they don't respond in time == incorrect (schmedick style)


# 1) do reliablity
# 2) fit IRTs
# show off stuff
# 3) remove items & redo reliability & the cor between adults & kids
# 4) do the cor between different tasks using the estimated IRT params (refit)

# 5) start making item sub samples (wait for the new data)

### color codes
# Codec 70; #B8D4FF 30; #2B7FFF
# Pav 70; #80DBD0 30; #2A9689
# Adults 70; #BDA4E5 30; #895CD1

# ------------------------------------------------------------------------------
# ------------------------------------------------------------------------------
# pkgs & loading data
# ------------------------------------------------------------------------------
rm(list=ls())
# packages & data
options(rgl.useNULL = TRUE) # needed for easyRasch with mac
if (!require(pacman)){install.packages('pacman')}; options(scipen = 999)
pacman::p_load(tidyverse, data.table, ggrain, psych, ggridges, mirt, ltm, pak, 
               patchwork, flextable, officer)
# devtools::install_github("masurp/ggmirt")
pacman::p_load_gh("masurp/ggmirt")
# pak::pkg_install("pgmj/easyRasch")
setwd("~/Nextcloud/2025_2030_DevShocksLabHome_308/Assembled Chaos/10 Projects/10.06 OMSS RavGen_color/")
source("MasterAnalysisOMSS/funcs/IRT_stability.R")
Mpath_key <- fread("MasterAnalysisOMSS/data/mPath_key.csv") # a key to get from mpath index to the item dir codign

# eduVPN + mount 
# codec <- fread("/Volumes/3017084.01/Analysis/pre_processing_unified/Wave 1.1 (until March 31st)/data-codec-v03-519children-2026-04-10.csv")
codec <- fread("~/Nextcloud/2025_2030_DevShocksLabHome_308/Assembled Chaos/10 Projects/10.06 OMSS RavGen_color/MasterAnalysisOMSS/data/data-codec-v02_nkj.csv")

# grabbing the IRT matricies; cleaned & formatted from scripts f1.1 & p1.2
codec_irtCast <- fread("~/Nextcloud/2025_2030_DevShocksLabHome_308/Assembled Chaos/10 Projects/10.06 OMSS RavGen_color/MasterAnalysisOMSS/data/p1.2_CODEC1.1_IRTcast.csv", header = T)

PavDat <- fread("MasterAnalysisOMSS/data/f1.1_PavDat130.csv")

# ------------------------------------------------------------------------------
# ------------------------------------------------------------------------------
# Key Mapping!
# ------------------------------------------------------------------------------
# there are keys from fMRI -> to -> Clair & keys from Claire -> to -> CODEC & keys from CODEC -> to -> Mpath indexes
fMRIkey_to_Claire <- fread("/Users/niju9118/Nextcloud/2025_2030_DevShocksLabHome_308/Assembled Chaos/10 Projects/10.06 OMSS RavGen_color/040625_fullarchive/040625_OMSS_surfdrive/stim/Clair_fMRI_key.csv")
# the mappings of clair to codec are the same there is just more/diff items (see code below)
Claire_to_CODEC <- fread("/Users/niju9118/Nextcloud/2025_2030_DevShocksLabHome_308/Assembled Chaos/10 Projects/10.06 OMSS RavGen_color/040625_fullarchive/040625_OMSS_surfdrive/stim/codec_pilot_stim_names.csv")
Mpath_key

# which problems are in the OG fMRI set...?
fMRI_items <- unique(fread("/Users/niju9118/Nextcloud/2025_2030_DevShocksLabHome_308/Assembled Chaos/10 Projects/10.06 OMSS RavGen_color/UvA_analysisFinal/fMRIcorr/FINALSPRING_Database_AllParticipants_RavGenfMRIproj_362222_2024-06-04_18h25.36_c3105ccf-b30a-4a47-bdc2-02cfaa4db202.csv")$thisGrid)
fMRI_items <- str_split(fMRI_items, "/", simplify = T)[,3]
fMRI_items <- str_split(fMRI_items, "\\.", simplify = T)[,1]
fMRI_items <- fMRI_items[fMRI_items != ""] %>% str_remove("stim")

# checking that the coding from clair to CODEC is 1==1 
Claire_to_CODEC$ClairCode <- str_split(Claire_to_CODEC$taken_from, "/", simplify = T)[,2]
# Claire_to_CODEC[ClairCode != ""][, is_equal := itemid == ClairCode][] # good it is same

fMRI_items_coded <- fMRIkey_to_Claire[!is.na(stimulus_fMRI)]$stimulus_clair %>% str_c("s", .)

sum(Mpath_key$key %in% fMRI_items_coded) # 20 survived
fMRI_surviveditems <- Mpath_key[Mpath_key$key %in% fMRI_items_coded]

# ------------------------------------------------------------------------------
# ------------------------------------------------------------------------------
# Descriptives & floor/ceiling
# ------------------------------------------------------------------------------

# item summary
pi_pav <- PavDat %>% 
  data.table::melt() %>% 
  group_by(variable) %>% 
  summarise(c = sum(value, na.rm = T), n = n(), n_na = sum(is.na(value))) %>% 
  mutate(pi_pav = c/(n-n_na), pi_na = n_na/n) #%>%
# {boxplot(.$pi_na)}
pi_CODEC <- codec_irtCast[,-1] %>% 
  data.table::melt() %>% 
  group_by(variable) %>% 
  summarise(c = sum(value, na.rm = T), n = n(), n_na = sum(is.na(value))) %>% 
  mutate(pi_codec = c/(n-n_na)) %>% dplyr::select(-c, -n, -n_na)
pi_merged <- cbind(pi_CODEC, pi_pav[,-1])
cor(pi_merged$pi_codec, pi_merged$pi_pav) # R = .94

sf_1 <- ggplot(pi_merged, aes(pi_codec, pi_pav)) +
  geom_point() +
  geom_smooth(method = "lm") +
  xlim(0,1.1) + ylim(0,1.1) +
  labs(title = "Correlation of percentage correct (130 items set)", x = "130 items (Children)", y = "130 items (Adults)") +
  theme_classic(base_size = 15)
# ggsave("Publication/Figures/SIfigs/sf_1.png", sf_1, width = 8, height = 8, bg = "white")


# making an item diff rain cloud & coloring fMRI items
pi_merged$fMRIitem <- pi_merged$variable %in% fMRI_surviveditems$index

pi_piv <- pi_merged %>%
  pivot_longer(
    cols = c(pi_codec, pi_pav),
    names_to = "group",
    values_to = "pi")

ggplot(pi_piv, aes(group, pi, fill = group)) +
  ggrain::geom_rain(cov = "fMRIitem") +
  theme_classic(base_size = 25) + labs(x = "", y = "Percent Correct") +
  scale_fill_manual(values = c("#2B7FFF", "#2A9689")) +
  ylim(0,1) +
  theme(legend.position = "none")
# could snag all old items below the median PI on adults

setDT(pi_merged)
teatherItems <- as.numeric(pi_merged[pi_pav < median(pi_merged$pi_pav) & fMRIitem == TRUE]$variable)

ggplot(pi_merged, aes(pi_codec, pi_pav)) +
  geom_point(aes(color = fMRIitem)) +
  geom_smooth(method = "lm") +
  xlim(0,1.1) + ylim(0,1.1) +
  labs(title = "Correlation of percentage correct (130 items set)", x = "130 items (Children)", y = "130 items (Adults)") +
  theme_classic(base_size = 15)

# number of correct items per subject or subject PI
descSUB_codec <- reshape2::melt(codec_irtCast, id = "alias") %>% 
  group_by(alias) %>% 
  summarize(cor = sum(value, na.rm = T), incor = sum(!value, na.rm = T), miss = sum(is.na(value)), totaln = length(value) - miss, pi = cor/totaln)

PavDat$alias <- 1:dim(PavDat)[1]
descSUB_pav <- reshape2::melt(PavDat, id = "alias") %>% 
  group_by(alias) %>% 
  summarize(cor = sum(value, na.rm = T), incor = sum(!value, na.rm = T), miss = sum(is.na(value)), totaln = length(value) - miss, pi = cor/totaln)

descSUB_codec$sample <- rep('codec', dim(descSUB_codec)[1])
descSUB_pav$sample <- rep('pav', dim(descSUB_pav)[1])

descSUB_codec$sample_names <- rep('130 Set (children)', dim(descSUB_codec)[1])
descSUB_pav$sample_names <- rep('130 Set (adults)', dim(descSUB_pav)[1])
descSUB_pav$sample_names <- factor(descSUB_pav$sample_names, levels = c('130 Set (children)', '130 Set (adults)'))

descSUB <- rbind(descSUB_pav, descSUB_codec)

table1 <- descSUB %>% group_by(sample) %>% 
  summarize(n = n(), n_items = max(totaln), cor = mean(cor), incor = mean(incor), missing = mean(miss), m_pi = mean(pi), sd_pi = sd(pi),
            ceiling95 = sum(pi > .95)/n*100, floor30 = sum(pi < .30)/n*100) %>% 
  mutate(across(where(is.numeric), round, 2)) %>% 
  mutate(ceiling95 = str_c(ceiling95, "%"), floor30 = str_c(floor30, "%")) %>%
  flextable() |>
  theme_vanilla() |>
  fontsize(size = 12, part = "all") |>
  font(fontname = "Times New Roman", part = "all") |>
  align(align = "center", part = "all") |>
  autofit()

# read_docx() |>
#   body_add_par("Table 1", style = "heading 1") |>
#   body_add_flextable(table1) |>
#   print(target = "Publication/Tables/table1.docx")

setDT(descSUB)
sum(descSUB[sample == "pav"]$pi > .95)/dim(descSUB[sample == "pav"])[1]
sum(descSUB[sample == "codec"]$pi > .95)/dim(descSUB[sample == "codec"])[1]
# 13.5% of Adults got higher than 95% accuracy only .2% of children


sf_2 <- ggplot(descSUB, aes(sample_names, pi, fill = sample_names)) +
  ggrain::geom_rain() +
  theme_classic(base_size = 25) + labs(x = "", y = "Percent Correct") +
  scale_fill_manual(values = c("#2B7FFF", "#2A9689")) +
  ylim(0,1) +
  theme(legend.position = "none")
# ggsave("Publication/Figures/SIfigs/sf_2.png", sf_2, width = 12, height = 8, bg = "white")

#^ jessica might be preproc'n making NAs
# she is recoding misses as NAs & RT == 0 or >40000
# ------------------------------------------------------------------------------
# ------------------------------------------------------------------------------
# fitting IRT's
# ------------------------------------------------------------------------------

# subsetting some subjects (because the 3PL will not converge on Pav without it...)
# https://groups.google.com/g/mirt-package/c/OdBD7XEGnNM
# not fitting a 3PL atm 
# subFilter_65 <- PavDat_subs %>% mutate(pi_cor = n_cor/(n_cor + n_incor)) %>% 
#   {.$pi_cor > .65}

#dropping the alias
PavDat <- PavDat[,-131]
codec_irtCast <- codec_irtCast[,-1]

# 1PL
Pav_1PL <- mirt(PavDat, 1, itemtype = "Rasch", guess = .25)
# Pav_1PL.f <- mirt(PavDat[subFilter_65,], 1, itemtype = "Rasch", guess = .25)
# Pav_1PL_nog <- mirt(PavDat, 1, itemtype = "Rasch")
plot(Pav_1PL, type = 'trace', auto.key = FALSE,facet_items=FALSE)
# anova(Pav_1PL_nog, Pav_1PL) 

CODEC_1PL <- mirt(codec_irtCast, 1, itemtype = "Rasch", guess = .25)
# CODEC_1PL_nog <- mirt(codec_irtCast, 1, itemtype = "Rasch")
# anova(CODEC_1PL_nog, CODEC_1PL)
plot(CODEC_1PL, type = 'trace', auto.key = FALSE,facet_items=FALSE)

# check the correlation between item difficulty estiamtes
coef_1pl <- data.frame(pav_b_1pl = as.numeric(coef(Pav_1PL, simplify=TRUE, IRTpars = TRUE)$items[, "b"]),
                       codec_b_1pl = as.numeric(coef(CODEC_1PL, simplify=TRUE, IRTpars = TRUE)$items[, "b"]))

cor(coef_1pl$pav_b_1pl, coef_1pl$codec_b_1pl)
cor(coef_1pl$pav_b_1pl, coef_1pl$codec_b_1pl, method = "spearman")

sf_3 <- ggplot(coef_1pl, aes(codec_b_1pl, pav_b_1pl)) +
  geom_point() +
  labs(y = "Set#1 Est. Item diff (b) \n(Adults 130 items)", x = "Set#1 Est. Item diff (b) \n(Children 130 items)") +
  geom_smooth(method = "lm") + theme_classic(base_size = 15)
# ggsave("Publication/Figures/SIfigs/sf_3.png", sf_3, width = 8, height = 8, bg = "white")

# 2PL
# Prolific
Pav_2PL <- mirt(PavDat, 1, itemtype = "2PL", guess = .25)
plot(Pav_2PL, type = 'trace', auto.key = FALSE,facet_items=FALSE)
ggmirt::itempersonMap(Pav_2PL)
summary(Pav_2PL) # Proportion Var:  0.42 

pars2PL_pav <- do.call(rbind, coef(Pav_2PL)[-length(coef(Pav_2PL))]) # 1:130 in order
# fwrite(pars2PL_pav, "/Users/niju9118/Nextcloud/2025_2030_DevShocksLabHome_308/Assembled Chaos/10 Projects/10.06 OMSS RavGen_color/MasterAnalysisOMSS/data/pars2PL_pav.csv")

# CODEC
CODEC_2PL <- mirt(codec_irtCast, 1, itemtype = "2PL", guess = .25) # DOES NOT CONVERGE!!!
CODEC_2PL_nog <- mirt(codec_irtCast, 1, itemtype = "2PL")
plot(CODEC_2PL, type = 'trace', auto.key = FALSE,facet_items=FALSE)
ggmirt::itempersonMap(CODEC_2PL)

Pav_3PL <- mirt(PavDat, 1, itemtype = "3PL", technical = list(NCYCLES = 10000))
CODEC_3PL <- mirt(codec_irtCast, 1, itemtype = "3PL")


# the AIC prefers 2PL the BIC prefers 1PL
anova(Pav_1PL, Pav_2PL, Pav_3PL)
anova(CODEC_1PL, CODEC_2PL, CODEC_3PL)

coef_1pl <- data.frame(pav_b_1pl = as.numeric(coef(Pav_1PL, simplify=TRUE, IRTpars = TRUE)$items[, "b"]),
                       codec_b_1pl = as.numeric(coef(CODEC_1PL, simplify=TRUE, IRTpars = TRUE)$items[, "b"]))
coef_2pl <- data.frame(pav_b_2pl = as.numeric(coef(Pav_2PL, simplify=TRUE, IRTpars = TRUE)$items[, "b"]),
                       codec_b_2pl = as.numeric(coef(CODEC_2PL, simplify=TRUE, IRTpars = TRUE)$items[, "b"]),
                       pav_a_2pl = as.numeric(coef(Pav_2PL, simplify=TRUE, IRTpars = TRUE)$items[, "a"]),
                       codec_a_2pl = as.numeric(coef(CODEC_2PL, simplify=TRUE, IRTpars = TRUE)$items[, "a"]))

coef_2pl <- cbind(coef_2pl, Mpath_key)
coef_2pl$fMRIitems <- coef_2pl$index %in% fMRI_surviveditems$index

# png('Publication/Figures/SIfigs/sf_3.5.png', width = 1500, height = 1500, quality = 1000)
# par(mar = c(4.1, 4.4, 4.1, 1.9), xaxs="i", yaxs="i")
# corrplot::corrplot(cor(cbind(coef_1pl, coef_2pl), method = "spearman"), method = 'color',  type = 'lower',addCoef.col = 'black')
# dev.off()
# checking out the correlations with sum scores of the two datasets
# you can't just do rowSums cause you have NA's, need to use the percent correct (pi)

descSUB$theta_1PL <- c(fscores(Pav_1PL),fscores(CODEC_1PL))
descSUB$theta_2PL <- c(fscores(Pav_2PL),fscores(CODEC_2PL))
setDT(descSUB)

cor(descSUB[sample =="pav"]$theta_2PL, descSUB[sample =="pav"]$pi)
cor(descSUB[sample =="codec"]$theta_2PL, descSUB[sample =="codec"]$pi)

# fwrite(coef_2pl, "MasterAnalysisOMSS/data/coef_2pl.csv")



# ------------------------------------------------------------------------------
# ------------------------------------------------------------------------------
# sorting out & checking the teather items for prolific round #2
# ------------------------------------------------------------------------------

teatherItems # these are items that are below the median PI correct for adults; there is a figure above showing them

1:130 %in% teatherItems

Mpath_key[key %in% fMRI_surviveditems]$index

fMRI_surviveditems

setDT(coef_2pl)
keep_index <- coef_2pl[fMRIitems == TRUE][pav_a_2pl >1]$index
keep_index <- keep_index[keep_index != 110]
# try to keep as many as possible; because there is only a 15 problem overlap with Raven's now

# plotting item difficulty params from the two datasets
coef_2pl_b <- coef_2pl[, .(pav_b_2pl, codec_b_2pl)] %>% reshape2::melt() %>% 
  mutate(variable, variable = recode(variable, codec_b_2pl = "130 items (Children)", pav_b_2pl = "130 items (Adults)")) %>% 
  mutate(variable, variable = factor(variable, levels = c("130 items (Children)", "130 items (Adults)")))

# reindexing based on discrimination
coef_2pl_b$selectedItems <- rep(1:130 %in% keep_index, 2)
coef_2pl_b$selectedItems <- recode(as.character(coef_2pl_b$selectedItems), `TRUE` = "Union items (s = 14)", `FALSE` = "Stimuli (s)")

removed_items_vec <- rep(1:130 %in% c(coef_2pl[pav_a_2pl <1 & codec_a_2pl <1]$index, 110), 2)
coef_2pl_b$selectedItems[removed_items_vec] <- rep("Removed items (s = 14)", length(coef_2pl_b$selectedItems[removed_items_vec]))
coef_2pl_b$selectedItems <- factor(coef_2pl_b$selectedItems, levels = c("Stimuli (s)", "Union items (s = 14)", "Removed items (s = 14)"))

# sf_4 <- ggplot(coef_2pl_b, 
#        aes(variable, value, fill = variable)) +
#   geom_rain() + labs(y = "Item Difficulty (b-param)", x = "", fill = "Sample") +
#   theme_minimal(base_size = 20) + scale_fill_manual(values = c("#B8D4FF", "#80DBD0"), name = "Sample")
# ggsave("Publication/Figures/SIfigs/sf_4.png", sf_4, width = 12, height = 8, bg = "white")


b_keep <- ggplot(coef_2pl_b, 
       aes(variable, value, fill = variable)) +
  geom_rain(cov = "selectedItems", seed = 2) + labs(y = "Item Difficulty", x = "", fill = "Sample") +
  theme_minimal(base_size = 20) + scale_fill_manual(values = c("#B8D4FF", "#80DBD0"), name = "") +
  scale_color_manual(values = c("#00000080", "#155DFC80", "#FF205680"), name = "") +
  theme(legend.position = "bottom") + guides(fill = "none")


# using Discrimation cutoffs
# https://stats.stackexchange.com/questions/111301/interpreting-discrimination-values-in-irt-polytomous-grm-models-are-there-any

coef_2pl_a <- coef_2pl[, .(pav_a_2pl, codec_a_2pl)] %>% reshape2::melt() %>% 
  mutate(variable, variable = recode(variable, codec_a_2pl = "130 items (Children)", pav_a_2pl = "130 items (Adults)")) %>% 
  mutate(variable, variable = factor(variable, levels = c("130 items (Children)", "130 items (Adults)")))
# reindexing based on discrimination
coef_2pl_a$selectedItems <- rep(1:130 %in% keep_index, 2)
coef_2pl_a$selectedItems <- recode(as.character(coef_2pl_a$selectedItems), `TRUE` = "Union items (s = 14)", `FALSE` = "Stimuli (s)")

removed_items_vec <- rep(1:130 %in% c(coef_2pl[pav_a_2pl <1 & codec_a_2pl <1]$index, 110), 2)
coef_2pl_a$selectedItems[removed_items_vec] <- rep("Removed items (s = 14)", length(coef_2pl_a$selectedItems[removed_items_vec]))
coef_2pl_a$selectedItems <- factor(coef_2pl_a$selectedItems, levels = c("Stimuli (s)", "Union items (s = 14)", "Removed items (s = 14)"))

a_keep <- ggplot(coef_2pl_a,
       aes(variable, value, fill = variable)) +
  geom_rain(cov = "selectedItems", seed = 2) + labs(y = "Item Discrimination", x = "", fill = "Sample") +
  geom_hline(yintercept = .35, linetype = "dashed", color = "darkblue", alpha = .8) + # above is low
  geom_hline(yintercept = .65, linetype = "dashed", color = "darkgreen", alpha = .8) + # above is moderate
  geom_hline(yintercept = 1.34, linetype = "dashed", color = "darkred", alpha = .8) + # above is high
  theme_minimal(base_size = 20) + scale_fill_manual(values = c("#B8D4FF", "#80DBD0"), name = "Sample") +
  scale_color_manual(values = c("#00000080", "#155DFC80", "#FF205680"), name = "Sample") +
  theme(legend.position = "none")

# ggsave("Publication/Figures/SIfigs/sf_5.png", sf_5, width = 12, height = 8, bg = "white")

# now I want to make a bar plot


sf_6_paramRain <- b_keep / a_keep + plot_annotation(title = "Item Parameters of 130 item set", subtitle = "red denotes union stimuli (N = 14)",tag_levels = "a",
                                                    theme = theme(plot.title = element_text(size = 25, face = "bold")))
# ggsave("Publication/Figures/SIfigs/sf_6_paramRain.png", sf_6_paramRain, width = 8, height = 12, bg = "white")


# ------------------------------------------------------------------------------
# ------------------------------------------------------------------------------
# Refit on a subset
# ------------------------------------------------------------------------------

# could just cut based on a < 1 for both sets (or less than <.65 in either)
# this 2nd criteria gets rid of problematic item 110
lowDiscrim <- sort(unique(c(coef_2pl[pav_a_2pl < 1 & codec_a_2pl < 1]$index, coef_2pl[pav_a_2pl < .65 | codec_a_2pl < .65]$index)))

setDT(codec_irtCast)

r2Codec_irtCast <- as.matrix(codec_irtCast[, .SD, .SDcols = !lowDiscrim])
r2CODEC_2PL <- mirt(r2Codec_irtCast, 1, itemtype = "2PL", guess = .25)

r2PavDat <- as.matrix(PavDat[, .SD, .SDcols = !lowDiscrim])
r2Pav_2PL <- mirt(r2PavDat, 1, itemtype = "2PL", guess = .25)

r2_coef_2pl <- data.table(pav_b_2pl_r2 = as.numeric(coef(r2Pav_2PL, simplify=TRUE, IRTpars = TRUE)$items[, "b"]),
                       codec_b_2pl_r2 = as.numeric(coef(r2CODEC_2PL, simplify=TRUE, IRTpars = TRUE)$items[, "b"]),
                       pav_a_2pl_r2 = as.numeric(coef(r2Pav_2PL, simplify=TRUE, IRTpars = TRUE)$items[, "a"]),
                       codec_a_2pl_r2 = as.numeric(coef(r2CODEC_2PL, simplify=TRUE, IRTpars = TRUE)$items[, "a"]))
r2_coef_2pl <- cbind(r2_coef_2pl, Mpath_key[!index %in% lowDiscrim])
r2_coef_2pl$fMRIitems <- r2_coef_2pl$index %in% Mpath_key[key %in% fMRI_surviveditems]$index


# replotting the param rain cloud plots in the new subset

# plotting item difficulty params from the two datasets
coef_2pl_b_re <- r2_coef_2pl[, .(pav_b_2pl_r2, codec_b_2pl_r2)] %>% reshape2::melt() %>% 
  mutate(variable, variable = recode(variable, codec_b_2pl_r2 = "116 items (Children)", pav_b_2pl_r2 = "116 items (Adults)")) %>% 
  mutate(variable, variable = factor(variable, levels = c("116 items (Children)", "116 items (Adults)")))
# reindexing based on discrimination
coef_2pl_b_re$selectedItems <-rep(r2_coef_2pl$index,2) %in% Mpath_key[key %in% fMRI_surviveditems]$index

b_keep_refit <- ggplot(coef_2pl_b_re, 
                 aes(variable, value, fill = variable)) +
  geom_rain(cov = "selectedItems", seed = 2) + labs(y = "Item Difficulty", x = "", fill = "Sample") +
  theme_minimal(base_size = 20) + scale_fill_manual(values = c("#B8D4FF", "#80DBD0"), name = "Sample") +
  scale_color_manual(values = c("#00000080", "#155DFC80"), name = "Sample") +
  theme(legend.position = "none")

# Discrimation; https://stats.stackexchange.com/questions/111301/interpreting-discrimination-values-in-irt-polytomous-grm-models-are-there-any

coef_2pl_a_re <- r2_coef_2pl[, .(pav_a_2pl_r2, codec_a_2pl_r2)] %>% reshape2::melt() %>%
  mutate(variable, variable = recode(variable, codec_a_2pl_r2 = "116 items (Children)", pav_a_2pl_r2 = "116 items (Adults)")) %>% 
  mutate(variable, variable = factor(variable, levels = c("116 items (Children)", "116 items (Adults)")))
# reindexing based on discrimination
coef_2pl_a_re$selectedItems <-rep(r2_coef_2pl$index,2) %in% Mpath_key[key %in% fMRI_surviveditems]$index

a_keep_refit <- ggplot(coef_2pl_a_re,
                 aes(variable, value, fill = variable)) +
  geom_rain(cov = "selectedItems", seed = 2) + labs(y = "Item Discrimination", x = "", fill = "Sample") +
  geom_hline(yintercept = .35, linetype = "dashed", color = "darkblue", alpha = .8) + # above is low
  geom_hline(yintercept = .65, linetype = "dashed", color = "darkgreen", alpha = .8) + # above is moderate
  geom_hline(yintercept = 1.34, linetype = "dashed", color = "darkred", alpha = .8) + # above is high
  theme_minimal(base_size = 20) + scale_fill_manual(values = c("#B8D4FF", "#80DBD0"), name = "Sample") +
  scale_color_manual(values = c("#00000080", "#155DFC80"), name = "Sample") +
  theme(legend.position = "none")

sf_7_paramRain_subset <- b_keep_refit / a_keep_refit + plot_annotation(title = "Final Item Parameters of 130 item set (refit)", subtitle = "116 items retained after removal of items with low discrimination values (a < 1) in both datasets. \nBlue denotes union stimuli (N = 14)",tag_levels = "a",
                                                    theme = theme(plot.title = element_text(size = 25, face = "bold"))) &
  theme(legend.position = "none")
ggsave("Publication/Figures/SIfigs/sf_7_paramRain.png", sf_7_paramRain_subset, width = 8, height = 12, bg = "white")



# ------------------------------------------------------------------------------
# ------------------------------------------------------------------------------
# Reliability & Unidimensonality 
# ------------------------------------------------------------------------------

# putting this lower because I want to report IRT reliability

# first lets look if it reflects a single factor
scree(PavDat)
scree(codec_irtCast)

fa(PavDat)
fa(codec_irtCast)

# fa.parallel # give an uninformative error message when the cor mat is too large!
# Error in matrix(unlist(templist), ncol = n.iter) : 
#   'data' must be of a vector type, was 'NULL'



# psych::reliability make sure it reverse codes

table2_rel <- as.data.table(rbind(psych::reliability(as.matrix(PavDat), plot.sum = F)$result.df,
                                  psych::reliability(as.matrix(codec_irtCast), plot.sum = F)$result.df))


# For detailed analysis of any one scale, it is recommended to do a complete omega analysis, 
# perhaps combined with a splitHalf analysis. The reliability function is just meant for the 
# case where the user has multiple scales (perhaps scored using scoreItems) and then wants to get 
# more complete reliability information for all of the scales.

psych::splitHalf(as.matrix(codec_irtCast))
psych::splitHalf(as.matrix(PavDat))


table2_rel[, sample := c("130 items (Adults)", "130 items (Children)")][, .(sample, n.items, omega_h, omega.tot, alpha, Uni,ECV)] %>%
  mutate(across(where(is.numeric), round, 2)) %>%
  flextable() |>
  theme_vanilla() |>
  fontsize(size = 12, part = "all") |>
  font(fontname = "Times New Roman", part = "all") |>
  align(align = "center", part = "all") |>
  autofit()


# report average & min split half
# also the marginal reliablity from the IRT models

# you need a cleaning function that just poops this in a table

# you get alpha from the splithalf function

reliablity_welldone <- function(irt_df){
  # functions 
  split_m <- psych::splitHalf(as.matrix(irt_df))
  omega_m <- psych::omega(as.matrix(irt_df))
  undim_m <- psych::unidim(as.matrix(irt_df))
  # outputs 
  n.items <- length(omega_m$key)
  omega_h <- omega_m$omega_h
  omega_tot <- omega_m$omega.tot
  alpha <- omega_m$alpha
  split_half_avg <- split_m$meanr
  split_half_min <- split_m$minrb
  U <- as.numeric(undim_m$uni["u"])
  ECV <- as.numeric(undim_m$uni["ECV"])
  
  out <- data.table(n.items = n.items, omega_h = omega_h, omega_tot = omega_tot, alpha = alpha, 
                    split_half_avg = split_half_avg, split_half_min = split_half_min, U = U, ECV = ECV) %>% 
    mutate(across(where(is.numeric), round, 2)); return(out)
}

Set1_130_children <- reliablity_welldone(as.matrix(codec_irtCast))
Set1_130_adults <- reliablity_welldone(as.matrix(PavDat))

# you need to put a label & do the marginal reliablities

# https://personality-project.org/r/psych/HowTo/omega.pdf # also a paper; you should report Omega_H alpha & omega_total
codec_omega <- psych::omega(as.matrix(codec_irtCast))
# codec_alpha <- psych::alpha(as.matrix(codec_irtCast[, -110]), check.keys =TRUE)
pav_omega <- psych::omega(as.matrix(PavDat))
# pav_alpha <- psych::alpha(as.matrix(PavDat), check.keys =TRUE)

psych::unidim(as.matrix(codec_irtCast[,c(-1, -110)]))
psych::unidim(as.matrix(PavDat))


# splits_pav <- 1:100 %>% # from p2.2_NewRavenOMSScorr_20set.R
#   map_dbl(~randsplits(PavDat))

print(codec_omega$item.stats)

# best.scales()

print(codec_alpha$item.stats)

# remove items lower than .25 & 

# alpha, omega_h and omega_t as well as split half reliablities and the unidim measures
psych::reliability(as.matrix(codec_irtCast[,-1]))
psych::reliability(as.matrix(PavDat))

# kinda low cfi & Uni

# you should find the flipping items & remove them!
# score.items(pav_alpha$keys, pav_alpha$scores)
psych::alpha(as.matrix(PavDat))


psych::alpha(as.matrix(codec_irtCast[,-1]), check.keys =TRUE, na.rm = T)
ltm::cronbach.alpha(as.matrix(codec_irtCast[,-1]), na.rm = T)

# ggplot(desc_sub, aes(1,miss)) +
#   geom_rain() + theme_classic()













#### make a legend 

# stimuli
# union items (n = 14)
# items removed (n = XX)



######################
# game plan for removing!
# could remove all outlier items with the a-param using the CODEC sample
# also under the dashed green cutoff

# https://pgmj.github.io/raschrvignette/RaschRvign.html
# go thru easy Rasch & than reach out to him

fit_CODEC_1PL <- M2(CODEC_1PL)
fit_CODEC_2PL <- M2(CODEC_2PL)

marginal_rxx(CODEC_2PL)
marginal_rxx(Pav_2PL)


anova(CODEC_1PL, CODEC_2PL, CODEC_3PL)

# https://alexanderrobitzsch.github.io/sirt/reference/conf.detect.html
detect_Codec <- sirt::conf.detect(codec_irtCast, as.numeric(fscores(CODEC_2PL)), rep(1, 130))
detect_pav <- sirt::conf.detect(PavDat, as.numeric(fscores(Pav_2PL)), rep(1, 130))



### could remove based on the loadings or the a-param


## dimensionality use FA test & show the scree plots
# also do gutman plots cause why not...


codec_fitboot <- easyRasch::RIbootRestscore(codec_irtCast, iterations = 250, samplesize = 362)

codec_fit <- easyRasch::RIgetfit(codec_irtCast, iterations = 400, cpu = 8)


mirt::itemfit(CODEC_1PL, fit_stats = "PV_Q1")

codec_inoutFIT <- mirt::itemfit(CODEC_2PL, fit_stats = "infit")
ggmirt::itemfitPlot(CODEC_2PL)



tracePlot(CODEC_2PL, facet = F, legend = F) + 
  scale_color_viridis_d(option = "A")

# clean up house

moderate_discrim <- rownames(coef_2pl)[coef_2pl$codec_a_2pl > .65]
tracePlot(CODEC_2PL, items = as.numeric(moderate_discrim), facet = F, legend = F) + 
  scale_color_viridis_d(option = "A")

# good discrim 1.34 = 33 items
# discrim above 1 = 88 items
good_discrim <- rownames(coef_2pl)[coef_2pl$codec_a_2pl > 1]
tracePlot(CODEC_2PL, items = as.numeric(good_discrim), facet = F, legend = F) + 
  scale_color_viridis_d(option = "A")




plot(CODEC_2PL, type = 'trace', facet_items=FALSE)

itemInfoPlot(CODEC_2PL) + 
  scale_color_brewer(palette = "Set3") +
  theme(legend.position = "none")


testInfoPlot(CODEC_2PL, adj_factor = 2)
testInfoPlot(Pav_2PL, adj_factor = 2)
conRelPlot(CODEC_2PL)
conRelPlot(Pav_2PL)



codec_inoutFIT[codec_inoutFIT$outfit > 1.5,]

mirt::itemfit(Pav_2PL, fit_stats = "infit")
# https://www.rasch.org/rmt/rmt162f.htm

cor(mirt::itemfit(CODEC_1PL, fit_stats = "infit")$outfit, mirt::itemfit(Pav_1PL, fit_stats = "infit")$outfit)

# in the 2PL the outfit goes away; probably because of discrimination! 
# remember the a-param (discrimination) isn't super well correlating between adults & children

# learn what it is & remove based on something resonable


easyRasch::RIrestscore(codec_irtCast)

job::job({
  pav_target = easyRasch::RItargeting(PavDat, model = 'RM')
})
easyRasch::RItargeting(PavDat, model = 'RM')
easyRasch::RItargeting(codec_irtCast, model = 'RM')


# checking out the negative discrimination in kids
Mpath_key[Mpath_key$index %in% (1:130)[coef_2pl$codec_a_2pl < 0]]

tracePlot(CODEC_2PL_nog, items = (1:130)[coef_2pl$codec_a_2pl < 0])


tracePlot(CODEC_2PL)

easyRasch::RIheatmap(PavDat) +
  theme(axis.text.x = element_blank())
easyRasch::RIheatmap(codec_irtCast) +
  theme(axis.text.x = element_blank())


# looking at the mods

easyRasch::RItileplot(PavDat)+
  theme(axis.text.x = element_blank())

ggmirt::itempersonMap(Pav_1PL)
ggmirt::itempersonMap(CODEC_1PL)


ggmirt::scaleCharPlot(Pav_1PL)

ggmirt::itemInfoPlot(Pav_2PL)


ggmirt::itemInfoPlot(CODEC_2PL)
ggmirt::itemInfoPlot(CODEC_1PL)



