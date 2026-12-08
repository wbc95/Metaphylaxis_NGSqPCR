###DataSetup
main_16S.ps #158 samples, 5 dropped

sum(taxa_sums(main_16S.ps)==0) 
any(sample_sums(main_16S.ps)==0)

View(sample_data(main_16S.ps))

sample_names(main_16S.ps) <- sample_data(main_16S.ps)$ID
unique(sample_data(main_16S.ps)$Pool)

sample_data(main_16S.ps)$Pool <- factor(sample_data(main_16S.ps)$Pool, levels = c("C","D","E","F","G","H","I",
                                                                                                "J","K","L","M","N","O","P",
                                                                                                "Q","R","S","T","U","V","W",
                                                                                                "X","Y","Z","AB","AA","AC",
                                                                                                "AD","AE","AF","AG","AH","AI","AJ",
                                                                                                "AK","AL","AM","AN","AO"))

sample_data(main_16S.ps)$TRTxMETA <- factor(sample_data(main_16S.ps)$TRTxMETA, levels = c("META_YES","META_NO","NO META_YES","NO META_NO"))


rank_names(main_16S.ps)

arrival_16S.ps <- subset_samples(main_16S.ps,Time=="Arrival")
any(taxa_sums(arrival_16S.ps)==0)
arrival_16S.ps <- prune_taxa(taxa_sums(arrival_16S.ps)>0, arrival_16S.ps)

any(sample_sums(arrival_16S.ps)==0)

#Running model
ancom_Family_16S_arrival = ancombc2(data = arrival_16S.ps, assay_name = "counts", tax_level = "Family",
                               fix_formula = "TRTxMETA + Trial", rand_formula = NULL,
                               p_adj_method = "holm", prv_cut = 0.10, lib_cut = 1000, s0_perc = 0.05,
                               group = "TRTxMETA", struc_zero = TRUE, neg_lb = TRUE,
                               alpha = 0.05, n_cl = 2, verbose = TRUE,
                               global = TRUE, pairwise = TRUE,
                               dunnet = FALSE, trend = FALSE,
                               iter_control = list(tol = 1e-5, max_iter = 20,verbose = FALSE),
                               em_control = list(tol = 1e-5, max_iter = 100),
                               lme_control = lme4::lmerControl(),
                               mdfdr_control = list(fwer_ctrl_method = "holm", B = 100),
                               trend_control = list(contrast = list(matrix(c(1, 0, -1, 1),nrow = 2,byrow = TRUE),
                                                                    matrix(c(-1, 0, 1, -1),nrow = 2,byrow = TRUE)),
                                                    node = list(2, 2),solver = "ECOS",B = 100))

ancom_Family_16S_arrival

pair_16S_arrival <- ancom_Family_16S_arrival$res_pair


df_pair_16S_arrival1 = pair_16S_arrival %>%
  dplyr::filter(diff_TRTxMETAMETA_NO==1 |
                  `diff_TRTxMETANO META_YES`==1|
                  `diff_TRTxMETANO META_NO`==1|
                  `diff_TRTxMETANO META_YES_TRTxMETAMETA_NO`==1|
                  `diff_TRTxMETANO META_NO_TRTxMETAMETA_NO`==1|
                  `diff_TRTxMETANO META_NO_TRTxMETANO META_YES`==1) %>%
  dplyr::mutate(lfc1=ifelse(diff_TRTxMETAMETA_NO==1,
                            round(lfc_TRTxMETAMETA_NO,2),0),
                lfc2=ifelse(`diff_TRTxMETANO META_YES`==1,
                            round(`lfc_TRTxMETANO META_YES`, 2),0),
                lfc3=ifelse(`diff_TRTxMETANO META_NO`==1,
                            round(`lfc_TRTxMETANO META_NO`, 2),0),
                lfc4=ifelse(`diff_TRTxMETANO META_YES_TRTxMETAMETA_NO`==1,
                            round(`lfc_TRTxMETANO META_YES_TRTxMETAMETA_NO`,2),0),
                lfc5=ifelse(`diff_TRTxMETANO META_NO_TRTxMETAMETA_NO`==1,
                            round(`lfc_TRTxMETANO META_NO_TRTxMETAMETA_NO`,2),0),
                lfc6=ifelse(`diff_TRTxMETANO META_NO_TRTxMETANO META_YES`==1,
                            round(`lfc_TRTxMETANO META_NO_TRTxMETANO META_YES`,2),0)) %>%
  tidyr::pivot_longer(cols=lfc1:lfc6,
                      names_to = "group",values_to = "value") %>%
  dplyr::arrange(taxon)

df_fig_dunnet_16S_LS2 = dunnet_16S_LS %>%
  dplyr::filter(diff_Number.in.Pool3 ==1 |
                  diff_Number.in.Pool6 ==1 |
                  diff_Number.in.Pool12) %>%
  dplyr::mutate(lfc1= ifelse(passed_ss_Number.in.Pool3 ==1 & diff_Number.in.Pool3 ==1,
                             "aquamarine3","black"),
                lfc2= ifelse(passed_ss_Number.in.Pool6 ==1 & diff_Number.in.Pool6 ==1,
                             "aquamarine3","black"),
                lfc3= ifelse(passed_ss_Number.in.Pool12 ==1 & diff_Number.in.Pool12 ==1,
                             "aquamarine3","black")) %>%
  tidyr::pivot_longer(cols = lfc1:lfc3,
                      names_to = "group",values_to = "color") %>%
  dplyr::arrange(taxon)

df_fig_dunnet_16S_LS = df_fig_dunnet_16S_LS1 %>%
  dplyr::left_join(df_fig_dunnet_16S_LS2, by=c("taxon","group"))

df_fig_dunnet_16S_LS$group = recode(df_fig_dunnet_16S_LS$group,
                                    `lfc1`= "Pools of 3",
                                    `lfc2`= "Pools of 6",
                                    `lfc3`= "Pools of 12")

df_fig_dunnet_16S_LS$group =factor(df_fig_dunnet_16S_LS$group,
                                   levels = c("Pools of 3",
                                              "Pools of 6",
                                              "Pools of 12"))

lo_16S_LS_dunn = floor(min(df_fig_dunnet_16S_LS$value))
up_16S_LS_dunn = ceiling(max(df_fig_dunnet_16S_LS$value))
mid_16S_LS_dunn = (lo_16S_LS_dunn+up_16S_LS_dunn)/2

fig_dunn_16S_LS = df_fig_dunnet_16S_LS %>%
  ggplot(aes(x=group, y=taxon, fill=value)) +
  geom_tile(color="black") +
  scale_fill_gradient2(low = "blue",high = "red",mid = "white",
                       na.value = "white", midpoint = 0, limit=c(lo_16S_LS_dunn,up_16S_LS_dunn),
                       name = NULL)+
  geom_text(aes(group,taxon,label=value, color=color),size=4)+
  scale_color_identity(guide = "none")+
  labs(x=NULL,y=NULL, title = "Log fold changes as compared to individual animals")+
  theme_minimal()+
  theme(plot.title = element_text(hjust = 0.5))

##Trying for week 3 samples
WK3_16S.ps <- subset_samples(main_16S.ps,Time=="Week 3")
any(taxa_sums(WK3_16S.ps)==0)
WK3_16S.ps <- prune_taxa(taxa_sums(WK3_16S.ps)>0, WK3_16S.ps)

any(sample_sums(WK3_16S.ps)==0)

#Running model
ancom_Family_16S_WK3 = ancombc2(data = WK3_16S.ps, assay_name = "counts", tax_level = "Family",
                                    fix_formula = "TRTxMETA", rand_formula = "(1|Trial)",
                                    p_adj_method = "holm", prv_cut = 0.10, lib_cut = 1000, s0_perc = 0.05,
                                    group = "TRTxMETA", struc_zero = TRUE, neg_lb = TRUE,
                                    alpha = 0.05, n_cl = 2, verbose = TRUE,
                                    global = TRUE, pairwise = TRUE,
                                    dunnet = FALSE, trend = FALSE,
                                    iter_control = list(tol = 1e-5, max_iter = 20,verbose = FALSE),
                                    em_control = list(tol = 1e-5, max_iter = 100),
                                    lme_control = lme4::lmerControl(),
                                    mdfdr_control = list(fwer_ctrl_method = "holm", B = 100),
                                    trend_control = list(contrast = list(matrix(c(1, 0, -1, 1),nrow = 2,byrow = TRUE),
                                                                         matrix(c(-1, 0, 1, -1),nrow = 2,byrow = TRUE)),
                                                         node = list(2, 2),solver = "ECOS",B = 100))

ancom_Family_16S_WK3

pair_16S_WK3 <- ancom_Family_16S_WK3$res_pair

unique(pair_16S_WK3$diff_TRTxMETAMETA_NO)

df_pair_16S_WK31 = pair_16S_WK3 %>%
  dplyr::filter(diff_TRTxMETAMETA_NO==1 |
                  `diff_TRTxMETANO META_YES`==1|
                  `diff_TRTxMETANO META_NO`==1|
                  `diff_TRTxMETANO META_YES_TRTxMETAMETA_NO`==1|
                  `diff_TRTxMETANO META_NO_TRTxMETAMETA_NO`==1|
                  `diff_TRTxMETANO META_NO_TRTxMETANO META_YES`==1) %>%
  dplyr::mutate(lfc1=ifelse(diff_TRTxMETAMETA_NO==1,
                            round(lfc_TRTxMETAMETA_NO,2),0),
                lfc2=ifelse(`diff_TRTxMETANO META_YES`==1,
                            round(`lfc_TRTxMETANO META_YES`, 2),0),
                lfc3=ifelse(`diff_TRTxMETANO META_NO`==1,
                            round(`lfc_TRTxMETANO META_NO`, 2),0),
                lfc4=ifelse(`diff_TRTxMETANO META_YES_TRTxMETAMETA_NO`==1,
                            round(`lfc_TRTxMETANO META_YES_TRTxMETAMETA_NO`,2),0),
                lfc5=ifelse(`diff_TRTxMETANO META_NO_TRTxMETAMETA_NO`==1,
                            round(`lfc_TRTxMETANO META_NO_TRTxMETAMETA_NO`,2),0),
                lfc6=ifelse(`diff_TRTxMETANO META_NO_TRTxMETANO META_YES`==1,
                            round(`lfc_TRTxMETANO META_NO_TRTxMETANO META_YES`,2),0)) %>%
  tidyr::pivot_longer(cols=lfc1:lfc6,
                      names_to = "group",values_to = "value") %>%
  dplyr::arrange(taxon)

df_fig_dunnet_16S_LS2 = dunnet_16S_LS %>%
  dplyr::filter(diff_Number.in.Pool3 ==1 |
                  diff_Number.in.Pool6 ==1 |
                  diff_Number.in.Pool12) %>%
  dplyr::mutate(lfc1= ifelse(passed_ss_Number.in.Pool3 ==1 & diff_Number.in.Pool3 ==1,
                             "aquamarine3","black"),
                lfc2= ifelse(passed_ss_Number.in.Pool6 ==1 & diff_Number.in.Pool6 ==1,
                             "aquamarine3","black"),
                lfc3= ifelse(passed_ss_Number.in.Pool12 ==1 & diff_Number.in.Pool12 ==1,
                             "aquamarine3","black")) %>%
  tidyr::pivot_longer(cols = lfc1:lfc3,
                      names_to = "group",values_to = "color") %>%
  dplyr::arrange(taxon)

df_fig_dunnet_16S_LS = df_fig_dunnet_16S_LS1 %>%
  dplyr::left_join(df_fig_dunnet_16S_LS2, by=c("taxon","group"))

df_fig_dunnet_16S_LS$group = recode(df_fig_dunnet_16S_LS$group,
                                    `lfc1`= "Pools of 3",
                                    `lfc2`= "Pools of 6",
                                    `lfc3`= "Pools of 12")

df_fig_dunnet_16S_LS$group =factor(df_fig_dunnet_16S_LS$group,
                                   levels = c("Pools of 3",
                                              "Pools of 6",
                                              "Pools of 12"))

lo_16S_LS_dunn = floor(min(df_fig_dunnet_16S_LS$value))
up_16S_LS_dunn = ceiling(max(df_fig_dunnet_16S_LS$value))
mid_16S_LS_dunn = (lo_16S_LS_dunn+up_16S_LS_dunn)/2

fig_dunn_16S_LS = df_fig_dunnet_16S_LS %>%
  ggplot(aes(x=group, y=taxon, fill=value)) +
  geom_tile(color="black") +
  scale_fill_gradient2(low = "blue",high = "red",mid = "white",
                       na.value = "white", midpoint = 0, limit=c(lo_16S_LS_dunn,up_16S_LS_dunn),
                       name = NULL)+
  geom_text(aes(group,taxon,label=value, color=color),size=4)+
  scale_color_identity(guide = "none")+
  labs(x=NULL,y=NULL, title = "Log fold changes as compared to individual animals")+
  theme_minimal()+
  theme(plot.title = element_text(hjust = 0.5))
