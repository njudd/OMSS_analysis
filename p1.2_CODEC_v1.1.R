#### ### ----------------- ### ####
# Nicholas Judd - njudd.com
# Stockholm University & Donders Institute
# File: p1.2_CODEC_v1.1.R - Created on 2026-04-16
#### ### ----------------- ### ####

# update 24-04-2026
# running the script with my updated version v2

# Goals:

# rm(list=ls())
# packages & data
if (!require(pacman)){install.packages('pacman')}; options(scipen = 999)
pacman::p_load(tidyverse, data.table)

# setwd("/Volumes/3017084.01/Analysis/pre_processing_unified/Wave 1.1 (until March 31st)/")
# codec <- fread("data-codec-v03-519children-2026-04-10.csv")
codec <- fread("~/Nextcloud/2025_2030_DevShocksLabHome_308/Assembled Chaos/10 Projects/10.06 OMSS RavGen_color/MasterAnalysisOMSS/data/data-codec-v02_nkj.csv")
# set.seed(28934)
# testIDs <- sample(unique(codec$alias), 155)
# mat70 <- codec[!alias %in% testIDs & task == 'reason']


codec_irtCast <- codec[task == 'reason'] %>% 
  # it is in order # arrange(alias, runsession, session, taskstarttime, taskocc) %>% # dplyr::all_equal(firstprez, ar)
  group_by(alias, stim) %>% 
  dplyr::slice_head(n = 1) %>% ungroup() # value 1 is always the correct answer target ==1

setDT(codec_irtCast)
codec_irtCast[, stim := as.numeric(stim)]
codec_irtCast <- dcast(codec_irtCast, alias ~ stim, value.var = "acc")

# wrote over on 24-04-2025 with my v2 version from jessicas v2 preproc script which I edited
# fwrite(codec_irtCast, "~/Nextcloud/2025_2030_DevShocksLabHome_308/Assembled Chaos/10 Projects/10.06 OMSS RavGen_color/MasterAnalysisOMSS/data/p1.2_CODEC1.1_IRTcast.csv")
