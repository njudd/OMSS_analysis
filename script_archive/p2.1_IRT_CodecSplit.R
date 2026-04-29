#### ### ----------------- ### ####
# Nicholas Judd - njudd.com
# Stockholm University & Donders Institute
# File: p2.1_IRT_CodecSplit.R - Created on 2026-04-16
#### ### ----------------- ### ####

# Goals:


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


# rm(list=ls())
# packages & data
options(rgl.useNULL = TRUE) # needed for easyRasch with mac
if (!require(pacman)){install.packages('pacman')}; options(scipen = 999)
pacman::p_load(tidyverse, data.table, ggrain, psych, ggridges, mirt, ltm, pak)
# devtools::install_github("masurp/ggmirt")
pacman::p_load_gh("masurp/ggmirt")
pak::pkg_install("pgmj/easyRasch")
setwd("~/Nextcloud/2025_2030_DevShocksLabHome_308/Assembled Chaos/10 Projects/10.06 OMSS RavGen_color/")
source("MasterAnalysisOMSS/funcs/IRT_stability.R")
Mpath_key <- fread("MasterAnalysisOMSS/data/mPath_key.csv") # a key to get from mpath index to the item dir codign

# eduVPN + mount 
# codec <- fread("/Volumes/3017084.01/Analysis/pre_processing_unified/Wave 1.1 (until March 31st)/data-codec-v03-519children-2026-04-10.csv")
codec <- fread("~/Nextcloud/2025_2030_DevShocksLabHome_308/Assembled Chaos/10 Projects/10.06 OMSS RavGen_color/MasterAnalysisOMSS/data/data-codec-v02_nkj.csv")
hold1 <- codec
# hold out a random 30% of subjects (155 at the moment)
set.seed(28934)
testIDs <- sample(unique(codec$alias), 155)

# 70/30 split
codec70 <- codec[!alias %in% testIDs]
codec30 <- codec[alias %in% testIDs]

# grabbing the IRT matricies; cleaned & formatted from scripts f1.1 & p1.2
codec_irtCast <- fread("~/Nextcloud/2025_2030_DevShocksLabHome_308/Assembled Chaos/10 Projects/10.06 OMSS RavGen_color/MasterAnalysisOMSS/data/p1.2_CODEC1.1_IRTcast.csv", header = T)
Codec_irt70 <- codec_irtCast[!alias %in% testIDs] #only IRT'n the 70% set; 362 subs
Codec_irt30 <- codec_irtCast[alias %in% testIDs] #only IRT'n the 70% set; 362 subs

PavDat <- fread("MasterAnalysisOMSS/data/f1.1_PavDat130.csv")
set.seed(28935)
pav30IDs <- sample(1:dim(PavDat)[1], round(length(1:dim(PavDat)[1])*.3))
PavDat70 <- PavDat[!pav30IDs]
PavDat30 <- PavDat[pav30IDs]

# item summary
pi_pav <- PavDat70 %>% 
  data.table::melt() %>% 
  group_by(variable) %>% 
  summarise(c = sum(value, na.rm = T), n = n(), n_na = sum(is.na(value))) %>% 
  mutate(pi_pav = c/(n-n_na), pi_na = n_na/n) #%>%
# {boxplot(.$pi_na)}
pi_CODEC <- Codec_irt70[,-1] %>% 
  data.table::melt() %>% 
  group_by(variable) %>% 
  summarise(c = sum(value, na.rm = T), n = n(), n_na = sum(is.na(value))) %>% 
  mutate(pi_codec = c/(n-n_na)) %>% dplyr::select(-c, -n, -n_na)
pi_merged <- cbind(pi_CODEC, pi_pav[,-1])
cor(pi_merged$pi_codec, pi_merged$pi_pav) # R = .93

sf_1 <- ggplot(pi_merged, aes(pi_codec, pi_pav)) +
  geom_point() +
  geom_smooth(method = "lm") +
  xlim(0,1.1) + ylim(0,1.1) +
  labs(title = "Percentage correct per item (130)", x = "Children (CODEC 70 split)", y = "Adults (Prolific 70 split)") +
  theme_classic(base_size = 15)
# ggsave("Publication/Figures/SIfigs/sf_1.png", sf_1, width = 8, height = 8, bg = "white")


# number of correct items per subject or subject PI
descSUB_codec <- reshape2::melt(Codec_irt70, id = "alias") %>% 
  group_by(alias) %>% 
  summarize(cor = sum(value, na.rm = T), incor = sum(!value, na.rm = T), miss = sum(is.na(value)), totaln = length(value),
            pi = cor/totaln)

PavDat70$alias <- 1:dim(PavDat70)[1]
descSUB_pav <- reshape2::melt(PavDat70, id = "alias") %>% 
  group_by(alias) %>% 
  summarize(cor = sum(value, na.rm = T), incor = sum(!value, na.rm = T), miss = sum(is.na(value)), totaln = length(value))

descSUB_codec$sample <- rep('codec', dim(descSUB_codec)[1])
descSUB_pav$sample <- rep('pav', dim(descSUB_pav)[1])

descSUB <- rbind(descSUB_pav, descSUB_codec)
descSUB$pi <- descSUB$cor/130

descSUB %>% group_by(sample) %>% summarize(m = median(pi))

sf_2 <- ggplot(descSUB, aes(sample, pi, fill = sample)) +
  ggrain::geom_rain() +
  theme_classic(base_size = 20) + labs(x = "", y = "Percent Correct") +
  scale_fill_manual(values = c("#B8D4FF", "#80DBD0"), name = "Sample", labels = c("Codec 70", "Pav 70"))
# ggsave("Publication/Figures/SIfigs/sf_2.png", sf_2, width = 12, height = 8, bg = "white")

# ------------------------------------------------------------------------------
# alpha
# https://stats.stackexchange.com/questions/77125/cronbachs-alpha-with-missing-data
# ------------------------------------------------------------------------------

#dropping the alias
PavDat70 <- PavDat70[,-131]
Codec_irt70 <- Codec_irt70[,-1]

# first lets look if it reflects a single factor
scree(PavDat70)
scree(Codec_irt70)

fa(PavDat70)
fa(Codec_irt70)

# fa.parallel # give an uninformative error message when the cor mat is too large!
# Error in matrix(unlist(templist), ncol = n.iter) : 
#   'data' must be of a vector type, was 'NULL'

# https://personality-project.org/r/psych/HowTo/omega.pdf # also a paper; you should report Omega_H alpha & omega_total
codec_omega <- psych::omega(as.matrix(Codec_irt70[,-1]))
codec_alpha <- psych::alpha(as.matrix(Codec_irt70), check.keys =TRUE)
pav_omega <- psych::omega(as.matrix(PavDat70))
# pav_alpha <- psych::alpha(as.matrix(PavDat70), check.keys =TRUE)

print(codec_omega$item.stats)

best.scales()

print(codec_alpha$item.stats)

# remove items lower than .25 & 

# alpha, omega_h and omega_t as well as split half reliablities and the unidim measures
psych::reliability(as.matrix(Codec_irt70[,-1]))
psych::reliability(as.matrix(PavDat70))

# kinda low cfi & Uni

# you should find the flipping items & remove them!
score.items(pav_alpha$keys, pav_alpha$scores)
psych::alpha(as.matrix(PavDat))


psych::alpha(as.matrix(Codec_irt70[,-1]), check.keys =TRUE, na.rm = T)
ltm::cronbach.alpha(as.matrix(Codec_irt70[,-1]), na.rm = T)

ggplot(desc_sub, aes(1,miss)) +
  geom_rain() + theme_classic()

#^ jessica might be preproc'n making NAs
# she is recoding misses as NAs & RT == 0 or >40000

# ------------------------------------------------------------------------------
# fitting IRT's
# ------------------------------------------------------------------------------

# subsetting some subjects (because the 3PL will not converge on Pav without it...)
# https://groups.google.com/g/mirt-package/c/OdBD7XEGnNM
# not fitting a 3PL atm 
# subFilter_65 <- PavDat_subs %>% mutate(pi_cor = n_cor/(n_cor + n_incor)) %>% 
#   {.$pi_cor > .65}

# 1PL
Pav_1PL <- mirt(PavDat70, 1, itemtype = "Rasch", guess = .25)
# Pav_1PL.f <- mirt(PavDat[subFilter_65,], 1, itemtype = "Rasch", guess = .25)
# Pav_1PL_nog <- mirt(PavDat, 1, itemtype = "Rasch")
plot(Pav_1PL, type = 'trace', auto.key = FALSE,facet_items=FALSE)
# anova(Pav_1PL_nog, Pav_1PL) 

CODEC_1PL <- mirt(Codec_irt70, 1, itemtype = "Rasch", guess = .25)
CODEC_1PL_nog <- mirt(Codec_irt70, 1, itemtype = "Rasch")
anova(CODEC_1PL_nog, CODEC_1PL)
plot(CODEC_1PL, type = 'trace', auto.key = FALSE,facet_items=FALSE)

# check the correlation between item difficulty estiamtes
coef_1pl <- data.frame(pav_b_1pl = as.numeric(coef(Pav_1PL, simplify=TRUE, IRTpars = TRUE)$items[, "b"]),
                       codec_b_1pl = as.numeric(coef(CODEC_1PL, simplify=TRUE, IRTpars = TRUE)$items[, "b"]))

cor(coef_1pl$pav_b_1pl, coef_1pl$codec_b_1pl)
cor(coef_1pl$pav_b_1pl, coef_1pl$codec_b_1pl, method = "spearman")

sf_3 <- ggplot(coef_1pl, aes(codec_b_1pl, pav_b_1pl)) +
  geom_point() +
  labs(y = "Est. Item diff (b) Adults 70", x = "Est. Item diff (b) Children 70") +
  geom_smooth(method = "lm") + theme_classic(base_size = 15)
# ggsave("Publication/Figures/SIfigs/sf_3.png", sf_3, width = 8, height = 8, bg = "white")

# 2PL
# Prolific
Pav_2PL <- mirt(PavDat70, 1, itemtype = "2PL", guess = .25)
plot(Pav_2PL, type = 'trace', auto.key = FALSE,facet_items=FALSE)
ggmirt::itempersonMap(Pav_2PL)
summary(Pav_2PL) # Proportion Var:  0.42 

# CODEC
CODEC_2PL <- mirt(Codec_irt70, 1, itemtype = "2PL", guess = .25) # DOES NOT CONVERGE!!!
CODEC_2PL_nog <- mirt(Codec_irt70, 1, itemtype = "2PL")
plot(CODEC_2PL, type = 'trace', auto.key = FALSE,facet_items=FALSE)
ggmirt::itempersonMap(CODEC_2PL)


CODEC_3PL <- mirt(Codec_irt70, 1, itemtype = "3PL") # DOES NOT CONVERGE!!!


# the AIC prefers 2PL the BIC prefers 1PL
anova(Pav_1PL, Pav_2PL)
anova(CODEC_1PL, CODEC_2PL)

coef_1pl <- data.frame(pav_b_1pl = as.numeric(coef(Pav_1PL, simplify=TRUE, IRTpars = TRUE)$items[, "b"]),
                       codec_b_1pl = as.numeric(coef(CODEC_1PL, simplify=TRUE, IRTpars = TRUE)$items[, "b"]))
coef_2pl <- data.frame(pav_b_2pl = as.numeric(coef(Pav_2PL, simplify=TRUE, IRTpars = TRUE)$items[, "b"]),
                       codec_b_2pl = as.numeric(coef(CODEC_2PL, simplify=TRUE, IRTpars = TRUE)$items[, "b"]),
                       pav_a_2pl = as.numeric(coef(Pav_2PL, simplify=TRUE, IRTpars = TRUE)$items[, "a"]),
                       codec_a_2pl = as.numeric(coef(CODEC_2PL, simplify=TRUE, IRTpars = TRUE)$items[, "a"]))


corrplot::corrplot(cor(cbind(coef_1pl, coef_2pl), method = "spearman"), method = 'color',  type = 'lower',addCoef.col = 'black')

# checking out the correlations with sum scores of the two datasets
# you can't just do rowSums cause you have NA's, need to use the percent correct (pi)

descSUB$theta_1PL <- c(fscores(Pav_1PL),fscores(CODEC_1PL))
descSUB$theta_2PL <- c(fscores(Pav_2PL),fscores(CODEC_2PL))
setDT(descSUB)

cor(descSUB[sample =="pav"]$theta_2PL, descSUB[sample =="pav"]$pi)
cor(descSUB[sample =="codec"]$theta_2PL, descSUB[sample =="codec"]$pi)

# plotting item difficulty params from the two datasets
sf_4 <- ggplot(coef_2pl[c('pav_b_2pl', 'codec_b_2pl')] %>% reshape2::melt() %>% 
         mutate(variable, variable = recode(variable, codec_b_2pl = "Codec 70", pav_b_2pl = "Pav 70")) %>% 
         mutate(variable, variable = factor(variable, levels = c("Codec 70", "Pav 70"))), 
       aes(variable, value, fill = variable)) +
  geom_rain() + labs(y = "Item Difficulty (b-param)", x = "", fill = "Sample") +
  theme_minimal(base_size = 20) + scale_fill_manual(values = c("#B8D4FF", "#80DBD0"), name = "Sample")
# ggsave("Publication/Figures/SIfigs/sf_4.png", sf_4, width = 12, height = 8, bg = "white")


# using Discrimation cutoffs
# https://stats.stackexchange.com/questions/111301/interpreting-discrimination-values-in-irt-polytomous-grm-models-are-there-any

sf_5 <- ggplot(coef_2pl[c('pav_a_2pl', 'codec_a_2pl')] %>% reshape2::melt() %>% 
         mutate(variable, variable = recode(variable, codec_a_2pl = "Codec 70", pav_a_2pl = "Pav 70")) %>% 
         mutate(variable, variable = factor(variable, levels = c("Codec 70", "Pav 70"))), 
       aes(variable, value, fill = variable)) +
  geom_rain() + labs(y = "Item Discrimination (a-param)", x = "", fill = "Sample") +
  geom_hline(yintercept = .35, linetype = "dashed", color = "darkblue", alpha = .8) + # above is low
  geom_hline(yintercept = .65, linetype = "dashed", color = "darkgreen", alpha = .8) + # above is moderate
  geom_hline(yintercept = 1.34, linetype = "dashed", color = "darkred", alpha = .8) + # above is high
  theme_minimal(base_size = 20) + scale_fill_manual(values = c("#B8D4FF", "#80DBD0"), name = "Sample")
# ggsave("Publication/Figures/SIfigs/sf_5.png", sf_5, width = 12, height = 8, bg = "white")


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
detect_Codec <- sirt::conf.detect(Codec_irt70, as.numeric(fscores(CODEC_2PL)), rep(1, 130))
detect_pav <- sirt::conf.detect(PavDat70, as.numeric(fscores(Pav_2PL)), rep(1, 130))



### could remove based on the loadings or the a-param


## dimensionality use FA test & show the scree plots
# also do gutman plots cause why not...


codec_fitboot <- easyRasch::RIbootRestscore(Codec_irt70, iterations = 250, samplesize = 362)

codec_fit <- easyRasch::RIgetfit(Codec_irt70, iterations = 400, cpu = 8)


mirt::itemfit(CODEC_1PL, fit_stats = "PV_Q1")

codec_inoutFIT <- mirt::itemfit(CODEC_2PL, fit_stats = "infit")
ggmirt::itemfitPlot(CODEC_2PL)

tracePlot(CODEC_2PL, facet = F, legend = T) + 
  scale_color_brewer(palette = "Set3") +
  theme(legend.position = "none")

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


easyRasch::RIrestscore(Codec_irt70)

job::job({
  pav_target = easyRasch::RItargeting(PavDat70, model = 'RM')
})
easyRasch::RItargeting(PavDat70, model = 'RM')
easyRasch::RItargeting(Codec_irt70, model = 'RM')


# checking out the negative discrimination in kids
Mpath_key[Mpath_key$index %in% (1:130)[coef_2pl$codec_a_2pl < 0]]

tracePlot(CODEC_2PL_nog, items = (1:130)[coef_2pl$codec_a_2pl < 0])


tracePlot(CODEC_2PL)

easyRasch::RIheatmap(PavDat70) +
  theme(axis.text.x = element_blank())
easyRasch::RIheatmap(Codec_irt70) +
  theme(axis.text.x = element_blank())


# looking at the mods

easyRasch::RItileplot(PavDat70)+
  theme(axis.text.x = element_blank())

ggmirt::itempersonMap(Pav_1PL)
ggmirt::itempersonMap(CODEC_1PL)


ggmirt::scaleCharPlot(Pav_1PL)

ggmirt::itemInfoPlot(Pav_2PL)


ggmirt::itemInfoPlot(CODEC_2PL)
ggmirt::itemInfoPlot(CODEC_1PL)



