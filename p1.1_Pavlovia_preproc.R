#### ### ----------------- ### ####
# Nicholas Judd - njudd.com
# Donders Institute - LCD Lab
# File: f1.1_Codec_preproc.R - Created on 2025-02-24
#### ### ----------------- ### ####

# Goals:
# converting Jordys rmd "CODEC_MRT_IRT_preprocess" to a df with problem IDs
# will also handle Pavlovia at the same time
# This is the publication update

# packages & data
if (!require(pacman)){install.packages('pacman')}; options(scipen = 999); set.seed(42)
pacman::p_load(tidyverse, data.table, stringr)
setwd("~/Nextcloud/2025_2030_DevShocksLabHome_308/Assembled Chaos/10 Projects/10.06 OMSS RavGen_color/")

CODEC_key <- colnames(fread("MasterAnalysisOMSS/data/CodecLists/CODEC_stim_list_6.txt", sep = ","))
CODEC_key <- data.frame(index = 1:length(CODEC_key), key = map_chr(str_split(CODEC_key, "/"), 8))
# a little bit more cleaning on the string
CODEC_key$key <- map_chr(str_split(CODEC_key$key, "_"), 1)
# fwrite(CODEC_key, "/Volumes/project/3017084.02/analysis/20250221_MasterAnalysis/data/mPath_key.csv")

# doing some pavlovia data cleaning
df_pavlovia <- fread("MasterAnalysisOMSS/data/archive/CODEC_DATA_ALL_PARTICIPANTS.csv") %>%
  filter(thisGrid != "", str_detect(`Prolific ID*`, "^[0-9]")) %>% # Exclude test trials etc
  mutate(unanswered = mouse.clicked_name == "") # Create a column for unanswered trials

colnames(df_pavlovia)[3] <- "subID"
# Determine correctness
df_pavlovia <- df_pavlovia %>%
  mutate(response = case_when(
    str_detect(mouse.clicked_name, "ans1") ~ str_remove(map_chr(str_split(thisAns1, "/"), 3), ".png"),
    str_detect(mouse.clicked_name, "ans2") ~ str_remove(map_chr(str_split(thisAns2, "/"), 3), ".png"),
    str_detect(mouse.clicked_name, "ans3") ~ str_remove(map_chr(str_split(thisAns3, "/"), 3), ".png"),
    str_detect(mouse.clicked_name, "ans4") ~ str_remove(map_chr(str_split(thisAns4, "/"), 3), ".png"),
    TRUE ~ ""
  ))

df_pavlovia <- df_pavlovia %>%
  mutate(correct = str_detect(response, "ans")) %>% 
  mutate(rt = trial.stopped - trial.started) # Calculate reaction time (rt)

# you need to do your standard preproc before this!!
df_pavlovia$stim <- map(str_split(df_pavlovia$thisGrid, "/"), 2) %>% flatten_chr()
df_pavlovia$item_name <- map_chr(str_split(df_pavlovia$thisGrid, "/"), 3)

sum(unique(df_pavlovia$stim) %in% unique(CODEC_key$key))
# okay all items are in df_pavlovia as expected...
# lets only keep the CODEC items
df_pavlovia <- df_pavlovia[stim %in% unique(CODEC_key$key)]

# this was such a nightmare lol... needed to be chars within a char
df_pavlovia$CODEC_index <- car::recode(df_pavlovia$stim, paste0(str_c("\'", CODEC_key$key, "\'", "=", "\'", CODEC_key$index, "\'"), collapse = "; "))

# the 3 different IDs we have going on.
df_pavlovia[, .(CODEC_index, stim, item_name)]

df_pavlovia %>% 
  group_by(CODEC_index) %>%
  mutate(c = sum(correct, na.rm = T), n = n()) %>% 
  summarise(rt = mean(rt, na.rm = T), pi = mean(c/n)) %>% 
  {cor(.$rt, .$pi)}

# first remove subject that are responding too fast & have too many incorrect

# percentage of trials under a secound or under 30% accuracy
desc_df_pav <- df_pavlovia %>% 
  group_by(subID) %>% 
  mutate(fastRT = rt <1) %>% 
  summarise(n = n(), fastRT_pi = sum(fastRT)/n, avgRT = mean(rt), corr_pi = sum(correct)/n)

n_outlier <- df_pavlovia %>% 
  group_by(subID) %>% 
  # filter(correct ==1) %>% 
  summarise(n =n())

trial_outs <- n_outlier[n_outlier$n > boxplot.stats(n_outlier$n)$stats[4] + IQR(n_outlier$n)*3 | n_outlier$n < 30,]$subID

#1300 instead of a 1500 glitch because you select out the items not used in CODEC
# removing subjects with more than 247 trials (upper wisker)
# also those that didn't do 15*60/33 ~ 30 trials

# also exclude based on a sum of the RT
rt_outs <- df_pavlovia %>% 
  group_by(subID) %>% 
  summarise(rt =sum(rt, na.rm = T)/60)
rt_outs <- rt_outs[rt_outs$rt < boxplot.stats(rt_outs$rt)$stats[2] - IQR(rt_outs$rt)*3 | rt_outs$rt > boxplot.stats(rt_outs$rt)$stats[4] + IQR(rt_outs$rt)*3,]$subID # rounded down from the bottom whisker and up fromt he top
# why is there heterogeneity... possibly because of the start screen?
# it is less cause you already selected out problems

setDT(desc_df_pav)
lowACC_outs <- desc_df_pav[corr_pi < .3]$subID

outs <- unique(c(rt_outs, trial_outs, lowACC_outs)) # 73 outliers
df_pavlovia <- df_pavlovia[!subID %in% outs] # making sure they aren't in

hold_beforeSLICE <- df_pavlovia
df_pavlovia <- df_pavlovia %>% 
  group_by(subID, CODEC_index) %>% 
  slice_head() # grab the first instance

# trials under 250ms are recoded as NAs
df_pavlovia$rt[df_pavlovia$rt < .25 & !is.na(df_pavlovia$rt)] <- rep(NA, times = length(df_pavlovia$rt[df_pavlovia$rt < .25 & !is.na(df_pavlovia$rt)]))

setDT(df_pavlovia)
# you need to do over 40s like with CODEC removing them
df_pavlovia[, .(subID, CODEC_index, correct, rt, response)][rt > 33]


df_pavlovia$correct <- as.numeric(df_pavlovia$correct)
df_pavlovia <- dcast(setDT(df_pavlovia), subID ~ CODEC_index, value.var = "correct")


### some subjects actually take their time
# hold_beforeSLICE[subID == '5667a28e3045cd0012c043a5'][, .(subID, rt, stim, CODEC_index, correct, response, trial.stopped)]

fwrite(df_pavlovia[,-1], col.names = F, file = "MasterAnalysisOMSS/data/f1.1_PavDat130.csv")





