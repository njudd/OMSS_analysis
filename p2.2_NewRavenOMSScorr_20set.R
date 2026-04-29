# Nicholas Judd
# LCD Lab - njudd.com
# 20240515 - 20250504 update
# fMRI correlation with IRT

# using ravens fMRI table from Joe on 20250605

# both of these are timed ~30+3 secounds; this chagnes the "nature" of the task a bit
# in particular it will sensor high ability individuals on difficult problems.

# Ravens 72 presented with in the scanner, respond when they wish; 
# grid displayed max 30s than a 3s window with answer alternatives to which they can still respond
# went away when they answered, yet for fMRI purposes didn't move onto the next
# OMSS presented the same, yet accidentally didn't record responses in the 3s response window.
# went to the next stimuli after response.

# this script is identical to the higher dir on /UvA_analysisFinal/fMRIcorr
# updated with a case_when on line 70 to mark correct responses (as it broke); and then a dcast to make it wide for the IRT
# except with updated paths & doing a cor on the 20 items which overlap!


# rm(list = ls())
pacman::p_load(data.table, stringr, mirt, tidyverse,ggmirt)
setwd("~/Nextcloud/2025_2030_DevShocksLabHome_308/Assembled Chaos/10 Projects/10.06 OMSS RavGen_color/UvA_analysisFinal/")
ravens_MR <- data.table::fread("all_participant_events_overview_Joe040525_2ndDF.tsv", header = T)

# getting rid of prefix "sub-"
ravens_MR$participant_id <- str_sub(ravens_MR$participant_id, 5)

# quickly doing the 1PL
mirt_data <- ravens_MR[, -c("participant_id", "new_participant_id")] %>% mutate_if(is.logical,as.numeric)
fit1PL <- mirt(data = mirt_data, 
               model = 1,
               itemtype = "Rasch", 
               verbose = FALSE)
rav_ability <- data.frame(subID = ravens_MR$participant_id, 
                          ability_Raven = as.numeric(fscores(fit1PL)))

pav_MR_old <- fread("FINALSPRING_Database_AllParticipants_RavGenfMRIproj_362222_2024-06-04_18h25.36_c3105ccf-b30a-4a47-bdc2-02cfaa4db202.csv")
# new pavlovia_MR saved on 20260526 from Steven's account
pavlovia_MR <- data.table::fread("RavGenfMRIproj_362222_2026-04-27_15h31.53_b71164bd-1fac-4087-af7a-d2c627a62a1b/db/Database_AllParticipants_RavGenfMRIproj_362222_2026-04-27_15h31.53_536fdd88-c881-407d-a431-edff636d9238.csv")

# there are some hidden characters! a psychopy/prolific issue; need to remove them;  you can see them with charToRaw(x)
pavlovia_MR[, mouse.clicked_name :=
              stringr::str_replace_all(mouse.clicked_name, "[\uFEFF\u200B\u200C\u200D]", "")]

# some data tidying
pavlovia_MR$data <- map_chr(str_split(pavlovia_MR$`__datetime`, "_"), 1)

# grabbing the same subjects
colnames(pavlovia_MR)[colnames(pavlovia_MR) == "participant"] <- "subID"
pavlovia_MR$subID <- toupper(pavlovia_MR$subID)
pavlovia_MR <- pavlovia_MR[subID %in% unique(ravens_MR$participant_id)]

length(unique(pavlovia_MR$subID))
length(unique(ravens_MR$participant_id))

# remove empty line added by adding an additional screen before the problems start
pavlovia_MR <- pavlovia_MR[!pavlovia_MR$thisGrid == "",]

# getting the problem number
# some problems were swapped out; yet it doesn't matter right now
# see RavGen_analysis.R script
pavlovia_MR$problem_code <- map_chr(str_split(pavlovia_MR$thisGrid, "/"), 2)
pavlovia_MR$problem_code <- as.numeric(pavlovia_MR$problem_code)

# answer key
pavlovia_MR$Cor_ANS <- case_when(
  str_detect(pavlovia_MR$thisAns1, "ans") ~ "ans1",
  str_detect(pavlovia_MR$thisAns2, "ans") ~ "ans2",
  str_detect(pavlovia_MR$thisAns3, "ans") ~ "ans3",
  str_detect(pavlovia_MR$thisAns4, "ans") ~ "ans4",
  TRUE ~ ""
)

# now marking it correct if where they clicked was the correct stimuli
pavlovia_MR[, correct := Cor_ANS == mouse.clicked_name]

pavlovia_MR_wide <- dcast(pavlovia_MR, subID ~ problem_code, value.var = "correct")

pavlovia_MR_wide_mirt <- pavlovia_MR_wide[, -1] %>% mutate_if(is.logical,as.numeric)

fit1PL_Pav <- mirt(data = pavlovia_MR_wide_mirt[,-32], 
               model = 1,
               itemtype = "Rasch", 
               verbose = FALSE)
pav_ability <- data.frame(subID = pavlovia_MR_wide$subID, 
                          ability_OMSS = as.numeric(fscores(fit1PL_Pav)))

### quick RT test 
Ability_rt <- pavlovia_MR[, 
            rt := trial.stopped - trial.started][
              , .(rt = mean(rt)), by = "subID"][
              pav_ability, on = "subID"
            ]
cor(Ability_rt$rt, Ability_rt$ability_OMSS)


setDT(pav_ability)
setDT(rav_ability)

ability <- pav_ability[rav_ability, on = "subID"]

cor(ability$ability_OMSS, ability$ability_Raven, use = "pairwise.complete.obs") # drops to .56

# # correlating only the new subs
# colnames(pav_MR_old)[colnames(pav_MR_old) == "participant"] <- "subID"
# pav_MR_old$subID <- toupper(pav_MR_old$subID)
# # it drops but not tragically... these students carried less
# cor(ability[!subID %in% pav_MR_old$subID]$ability_OMSS, ability[!subID %in% pav_MR_old$subID]$ability_Raven, use = "pairwise.complete.obs")
# # r = .51 for new subs (N = 78)
# cor(ability[subID %in% pav_MR_old$subID]$ability_OMSS, ability[subID %in% pav_MR_old$subID]$ability_Raven, use = "pairwise.complete.obs")
# # r = .67 for old subs (n = 58)


JoeTable <- fread("Ability_bookletID.csv") # there are many of these??
JoeTable$subject %in% ability$subID # has 145 subs; same as our ability df

JoeTable <- JoeTable[ability, on = "subject == subID"]
cor(JoeTable$Estimated_Ability, JoeTable$ability_OMSS, use = "pairwise.complete.obs")
cor(JoeTable$Estimated_Ability, JoeTable$ability_Raven, use = "pairwise.complete.obs")

OMSS_item_plt <- tracePlot(fit1PL_Pav, facet = F, legend = T) + viridis::scale_color_viridis(discrete = TRUE, option = "C")


pavlovia_MR[, rt := trial.stopped - trial.started]

OMSS_summary <- pavlovia_MR %>% 
  group_by(subID) %>%
  summarise(total_corr_OMSS = sum(correct, na.rm = T), meanRT_OMSS = mean(rt)) %>% 
  left_join(pav_ability)

ravens_MR[, new_participant_id := NULL] 
ravens_summary <- ravens_MR %>% 
  melt(id.vars = c("participant_id")) %>%
  group_by(participant_id) %>%
  summarise(total_corr_Raven = sum(value, na.rm = T)) %>% 
  left_join(rav_ability, by = c("participant_id" = "subID"))


full_set <- left_join(ravens_summary, OMSS_summary,by = c("participant_id" = "subID"))


cor.test(full_set$total_corr_OMSS, full_set$total_corr_Raven, use = "pairwise.complete.obs")
cor.test(full_set$ability_Raven, full_set$ability_OMSS, use = "pairwise.complete.obs") # .56


cor(full_set$ability_Raven, full_set$total_corr_Raven, use = "pairwise.complete.obs")
cor(full_set$ability_OMSS, full_set$total_corr_OMSS, use = "pairwise.complete.obs")


# ------------------------------------------------------------------------------
# ------------------------------------------------------------------------------
# Trying with just the 20 items that overlap with the older sets
# ------------------------------------------------------------------------------

# this is done in p2.1_IRT_25teather.R
# Mpath_key <- fread("MasterAnalysisOMSS/data/mPath_key.csv") # a key to get from mpath index to the item dir codign
# Claire_to_CODEC <- fread("/Users/niju9118/Nextcloud/2025_2030_DevShocksLabHome_308/Assembled Chaos/10 Projects/10.06 OMSS RavGen_color/040625_fullarchive/040625_OMSS_surfdrive/stim/codec_pilot_stim_names.csv")
# Claire_to_CODEC$stimulus_clair <- str_split(Claire_to_CODEC$taken_from, "/", simplify = T)[,2]
# Claire_to_CODEC <- Claire_to_CODEC[, key := itemid][, .(key, stimulus_clair)]

fMRIkey_to_Claire <- fread("/Users/niju9118/Nextcloud/2025_2030_DevShocksLabHome_308/Assembled Chaos/10 Projects/10.06 OMSS RavGen_color/040625_fullarchive/040625_OMSS_surfdrive/stim/Clair_fMRI_key.csv")
fMRIkey_to_Claire <- fMRIkey_to_Claire[, key := str_c("s",fMRIkey_to_Claire$stimulus_clair)][, .(key, stimulus_fMRI)]
coef_2pl <- fread("/Users/niju9118/Nextcloud/2025_2030_DevShocksLabHome_308/Assembled Chaos/10 Projects/10.06 OMSS RavGen_color/MasterAnalysisOMSS/data/coef_2pl.csv")
coef_2pl <- left_join(coef_2pl, fMRIkey_to_Claire, by = "key")


sum(keep_items == 32) #the item with no variance; look more into
pavlovia_MR_wide_mirt[, .SD, .SDcols =coef_2pl_20$stimulus_fMRI][]

# you are using the coefs as an older part of the code, 
# but now as a key; could rewrite to make it clearer they aren't needed cause of pars2PL_pav
coef_2pl_20 <- coef_2pl[!is.na(stimulus_fMRI)][
  , c("a", "b") := .(pav_a_2pl, pav_b_2pl)][
  , c('pav_a_2pl', 'pav_b_2pl') := NULL][
  ]

coef_2pl_20 <- coef_2pl_20[a > 1]

# pars <- as.data.frame(coef_2pl_20[, .(a,b)])

# snagged from the 2PL pav model
pars2PL_pav <- fread("/Users/niju9118/Nextcloud/2025_2030_DevShocksLabHome_308/Assembled Chaos/10 Projects/10.06 OMSS RavGen_color/MasterAnalysisOMSS/data/pars2PL_pav.csv")
# selecting out the right index's # 1:130 in order
pars2PL_pav <- pars2PL_pav[coef_2pl_20$index,]

est_mod <- mirtCAT::generate.mirt_object(parameters = pars2PL_pav, itemtype = '2PL')

# getting the 20 items
pavlovia_MR_wide_mirt_20 <- pavlovia_MR_wide_mirt[, .SD, .SDcols =coef_2pl_20$stimulus_fMRI]
# but now we need to make sure they are in the correct order; they are!!!

est_scores20 <- data.frame(subID = pavlovia_MR_wide$subID, 
                          ability_20items = as.numeric(fscores(est_mod, response.pattern = pavlovia_MR_wide_mirt_20)))

ability <- ability[est_scores20, on = "subID"]
cor(ability[, -1], use = "pairwise.complete.obs")



# I have already looked at random split half for Ravens in scanner it is .77

randsplits <- function(fulldata){
  # real techno basement going on for this function
  # https://open.spotify.com/track/2WNj9pcYFpYuG4jxQ5vrwT?si=80e126f27f8343c6
  
  fulldata <- as.data.frame(fulldata)
  
  s1_size <- floor(dim(fulldata)[2]/2)
  # s2_size <- ceiling(dim(fulldata)[2]/2) # s2 size will just be everything else
  s1_index <- sample(1:dim(fulldata)[2], s1_size)
  
  s1 <- fulldata[, s1_index]
  s2 <- fulldata[, -s1_index]
  
  s1_mod <- mirt(data = s1, 1, verbose = FALSE, itemtype = "Rasch")
  s2_mod <- mirt(data = s2, 1, verbose = FALSE, itemtype = "Rasch")
  
  s1_scores <- fscores(s1_mod)
  s2_scores <- fscores(s2_mod)
  
  return(as.numeric(cor(s1_scores, s2_scores)))
}

splits <- 1:100 %>% # what an overkill... but will look nicer...
  map_dbl(~randsplits(pavlovia_MR_wide_mirt[,-32]))
mean(splits); sd(splits)



# now we will try to make the OMSS IRT better!
# maybe leave for Aran so he can learn some stuff


# check for problematic trials, any super high RTs? or super, super low. If, so recode to NA.

# first lets throw out problematic items
# do this my looking at percentage correct/incorrect, is it lower than chance?


# throw out problematic subjects
# figure out the fastest 5% of all trials
# than group by subjects & see how many of these "fast trials" they have 
# also look at their percent correct; are they just totally guessing


# now fit an IRT

# now look at the item & person level fits; this will help you remove more if needed

# now correlate the ability scores from Ravens to OMSS















# doing a quick sum of the two
pavlovia_total <- pavlovia_MR %>% 
  group_by(subID) %>% 
  summarise(c_pav = sum(correct))

sum_vals <- left_join(pavlovia_total, ravens_total)

# these subjects have bad info; but I think it is fine since they don't have dupe correct
# they also don't meaninfully change the cor
# sum_vals <- sum_vals[!sum_vals$subID %in% c("JB1903", "SH0404"),]


cor(sum_vals$c_pav, sum_vals$c_rav, use = "pairwise.complete.obs")

ggplot(sum_vals, aes(c_pav, c_rav)) +
  geom_point(alpha = .5) +
  xlim(20, 50) +
  ylim(20, 50) +
  geom_smooth(method = "lm") +
  theme_minimal()

# some subjects have the exact same value in both...
# this is sus.. looking into the raw data
sum(pavlovia_MR[subID == "YM1903"]$correct)
sum(ravens_MR[subID == "YM1903"]$corr)
# hmmmm seems ligit...




?irt.item.diff.rasch

?scoreIrt

?psych::irt.fa()

# making the two DF's the right format
pavlovia_MR_wide <- dcast(pavlovia_MR, subID ~ problem_code, value.var = "correct")
# ravens_MR_wide <- dcast(ravens_MR, subID ~ stimulus, value.var = "corr")

# there are some issues with subjects getting stuff displayed multiple times
table(ravens_MR_wide$`5`)

ct <- ravens_MR %>% 
  group_by(subID, stimulus) %>% 
  summarise(n = n()) %>% 
  filter(n >1)

# issue with two subjects; checking the raw data
unique(ct$subID)

ravens_MR[subID == "JB1903"]

# I see the error in the raw data...
ravens_MR %>% 
  group_by(subID) %>% 
  summarise(n = n()) %>% 
  filter(n > 72)

rav_data_errorSUBS <- c("JB1903", "SH0404")

ravens_MR_wide <- dcast(ravens_MR[!subID %in% rav_data_errorSUBS], subID ~ stimulus, value.var = "corr")


pav_R  <- tetrachoric(pavlovia_MR_wide[, -1],correct=TRUE)
pav_f <- fa(pav_R$rho)
pav_test <- fa2irt(pav_f,pav_R)

rav_R  <- tetrachoric(ravens_MR_wide[, -1],correct=TRUE)
rav_f <- fa(rav_R$rho)
rav_test <- fa2irt(rav_f,rav_R)


# IRT all day... long... https://open.spotify.com/track/0GT2hQQ6mdHeW0AZDl5NlJ?si=8980eb62a4114a1e
pav_irt <- irt.fa(pavlovia_MR_wide[, -1])
rav_irt <- irt.fa(ravens_MR_wide[, -1])

ICC(pavlovia_MR_wide[, -1])
ICC(ravens_MR_wide[, -1])

?ICC
# If the variables are logically distinguishable (e.g., different items on a test), 
# then the more typical coefficient is based upon the inter-class correlation (e.g., a Pearson r) 
# and a statistic such as alpha or omega might be used. alpha and ICC3k are identical.



# wow, both fit like a crisis... maybe it is the low subs

?score.irt()

pav_scores <- scoreIrt(pav_irt,pavlovia_MR_wide[, -1])
pav_scores$subID <- pavlovia_MR_wide$subID

rav_scores <- scoreIrt(rav_irt,ravens_MR_wide[, -1])
rav_scores$subID <- ravens_MR_wide$subID


df_toCor <- pav_scores[, c(1,4)]
colnames(df_toCor)[1] <- "pav_theta"

df_toCor <- left_join(df_toCor, rav_scores[, c(1,4)])
colnames(df_toCor)[3] <- "rav_theta"

cor(df_toCor$pav_theta, df_toCor$rav_theta, use = "pairwise.complete.obs")




