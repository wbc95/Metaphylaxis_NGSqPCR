####InstallPackages####
#### setwd ###
setwd("~/Documents/Research/Projects/USDA_NIFA_AMR/Metaphylaxis_NGSqPCR")

#### load libraries ####
library(devtools)
library(phyloseq);library(metagenomeSeq);library(dplyr);library(scales);
library(pairwiseAdonis); library(vegan); library(metagMisc); library(stringr);
library(ggplot2); library(btools); library(randomcoloR); library(cowplot);
library(pairwiseAdonis); library(picante); library(gridExtra); library(grid); library(wrapr);
library(ggalt); library(ggforce); library(concaveman); library(ggdendro);
library(microbiome); library(rstatix); library(viridis); library(ggprism); library(ggpubr);
library(UpSetR); library(vegan);library(BiodiversityR); library(randomForest);
library(lme4); library(RColorBrewer); library(ggthemes); library(dichromat); #library(MicEco);
library(DAtest); library(readr); library(ANCOMBC);
library(tidyr)

#### source some functions ####
source("~/Documents/Research/Projects/USDA_NIFA_AMR/Metaphylaxis_NGSqPCR/Supplemental Scripts/change16STaxaNames.R")
source("~/Documents/Research/Projects/USDA_NIFA_AMR/Metaphylaxis_NGSqPCR/Supplemental Scripts/w_unifrac.R")
source("~/Documents/Research/Projects/USDA_NIFA_AMR/Metaphylaxis_NGSqPCR/Supplemental Scripts/g_unifrac.R")
source("~/Documents/Research/Projects/USDA_NIFA_AMR/Metaphylaxis_NGSqPCR/Supplemental Scripts/uw_unifrac.R")
source("~/Documents/Research/Projects/USDA_NIFA_AMR/Metaphylaxis_NGSqPCR/Supplemental Scripts/MergeLowAbund.R")
source("~/Documents/Research/Projects/USDA_NIFA_AMR/Metaphylaxis_NGSqPCR/Supplemental Scripts/removeNARows.R")

####Import Data####
#16S#
qiimedata <- import_biom("DATA/16S/table-with-taxonomy.biom","DATA/16S/tree.nwk","DATA/16S/dna-sequences.fasta")
qiimedata # 181978 taxa and 313 samples; this includes individuals used in another project
sample_names(qiimedata)
write.csv(sample_names(qiimedata),"Results/Utility/samplenamesformetadata.csv")
write.csv(sort(sample_sums(qiimedata)),"Results/Utility/readcountsall.csv")

#metadata
map_file <- import_qiime_sample_data("DATA/16S/metadata_16S.txt")

# combining data with metadata
data_16S <- merge_phyloseq(qiimedata, map_file)
data_16S # 181978 taxa and 85 samples
sample_data(data_16S)

sample_names(data_16S) <- sample_data(data_16S)$ID
sample_names(data_16S)

#AMR_TE#
amr_ps <- import_biom("DATA/AMR/SNPconfirmed_AMR_analytic_matrix_phyloseq.biom")
amr_ps_qcgf <- import_biom("DATA/AMR/SNPconfirmed_AMR_0.1gf_0.5qc_analytic_matrix_phyloseq.biom")
sample_names(amr_ps)
sample_names(amr_ps_qcgf)
write.csv(sample_names(amr_ps),"Results/Utility/samplenamesformetadata_allTE.csv")
write.csv(sample_names(amr_ps_qcgf),"Results/Utility/samplenamesformetadata_AMRqcgf.csv")

#metadata
te_mapfile <- import_qiime_sample_data("DATA/TE_metadata.txt")

data_AMR <- merge_phyloseq(amr_ps, te_mapfile)
data_AMR #264 taxa and 106 samples
data_AMR_qcgf <- merge_phyloseq(amr_ps_qcgf,te_mapfile) 
data_AMR_qcgf #2094 taxa and 106 samples

sample_data(data_AMR)
sample_names(data_AMR) <- sample_data(data_AMR)$ID
data_AMR <- subset_samples(data_AMR, Type=="Sample")
data_AMR <- prune_taxa(taxa_sums(data_AMR)>0, data_AMR) #82 samples and 257 taxa, better

sample_data(data_AMR_qcgf)
sample_names(data_AMR_qcgf) <- sample_data(data_AMR_qcgf)$ID
data_AMR_qcgf <- subset_samples(data_AMR_qcgf,Type=="Sample")
data_AMR_qcgf <- prune_taxa(taxa_sums(data_AMR_qcgf)>0,data_AMR_qcgf) #82 samples and 1823 taxa

####This was previously used when we were defining things by strains from NCBI submissions####
#MH_TE 
#mh_ps <- import_biom("~/Documents/Research/Projects/USDA_NIFA_AMR/Sequencing/CombinedTE16S/MH_TE/MH_strain_matrix.biom")
#sample_names(mh_ps)
#write.csv(sample_names(te_ps),"samplenamesformetadata_allTE.csv")

#metadata
#te_mapfile <- import_qiime_sample_data("TE_metadata.txt")

#data_mh <- merge_phyloseq(mh_ps, te_mapfile)
#data_mh #19 taxa and 82 samples
#sample_data(data_mh)
#sample_names(data_mh) <- sample_data(data_mh)$ID
#data_mh <- subset_samples(data_mh, Type=="Sample")
#data_mh <- prune_taxa(taxa_sums(data_mh)>0, data_mh) #82 samples and 17 taxa, better
#tax_table(data_mh)

#### Mh++ load msweep data ####

# Read in metadata
mh_TE_map <- read.csv("DATA/TE_metadata.csv", header = T, row.names = 1)

# Read in count matrix
mh_TE_otu.df <- read.csv("DATA/MH/mSweep_results_count_matrix.csv", header = T, row.names = 1, quote = "")
# Remove scientific notation by formatting the matrix with sprintf to control the number of decimal places
mh_TE_otu_clean <- apply(mh_TE_otu.df, 2, function(x) as.numeric(sprintf("%.3f", x)))

row.names(mh_TE_otu_clean) <- row.names(mh_TE_otu.df)
mh_TE_otu <- otu_table(mh_TE_otu_clean, taxa_are_rows = T)

sample_names(mh_TE_otu)

mh_TE_map

# Make PS object
mh_TE_GSV.ps <- merge_phyloseq(sample_data(mh_TE_map), mh_TE_otu)
mh_TE_GSV.ps
sample_names(mh_TE_GSV.ps) <- sample_data(mh_TE_GSV.ps)$ID


####Processing####
##16S##
## renaming ranks
rank_names(data_16S) # "Rank1" - "Rank7" not ideal, lets change em
head(tax_table(data_16S))
colnames(tax_table(data_16S)) <- c("Kingdom","Phylum","Class","Order","Family","Genus","Species")
rank_names(data_16S) # beauty, now they are named properly

# changing the SILVA style naming (i.e., getting rid of the 'k' in k__Bacteria, etc.)
tax.data <- data.frame(tax_table(data_16S)) # extract the taxonomy table as a data frame
tax.data.names <- change16Staxa(tax.data) # this gets rid of the GG format

# now to change the NAs to a better naming scheme by putting in the highest assigned taxonomy
for (i in 1:7){ tax.data.names[,i] <- as.character(tax.data.names[,i])} # converting all columns to characters
tax.data.names[is.na(tax.data.names)] <- "" # replacing the NAs with an empty string

# now filling in the empty slots with the highest assigned taxonomy
for (i in 1:nrow(tax.data.names)){
  if (tax.data.names[i,2] == ""){
    domain <- paste("unclassified ", tax.data.names[i,1], sep = "")
    tax.data.names[i, 2:7] <- domain
  } else if (tax.data.names[i,3] == ""){
    kingdom <- paste("unclassified ", tax.data.names[i,2], sep = "")
    tax.data.names[i, 3:7] <- kingdom
  } else if (tax.data.names[i,4] == ""){
    phylum <- paste("unclassified ", tax.data.names[i,3], sep = "")
    tax.data.names[i, 4:7] <- phylum
  } else if (tax.data.names[i,5] == ""){
    class <- paste("unclassified ", tax.data.names[i,4], sep = "")
    tax.data.names[i, 5:7] <- class
  } else if (tax.data.names[i,6] == ""){
    order <- paste("unclassified ", tax.data.names[i,5], sep = "")
    tax.data.names[i, 6:7] <- order
  } else if (tax.data.names[i,7] == ""){
    tax.data.names$Genus[i] <- paste("unclassified ",tax.data.names$Family[i], sep = "")
  }
}

head(tax.data.names) # great, no more NAs and no more k__
tax_table(data_16S) <- as.matrix(tax.data.names) # re-insert the taxonomy table into the phyloseq object
head(tax_table(data_16S), 20) # sweet, lookin good!
data_16S_king_melt <- tax_glom(data_16S, taxrank = "Kingdom")%>%
  psmelt()

length(unique(data_16S_king_melt$Kingdom))

data_16S <- subset_taxa(data_16S, Kingdom=="Bacteria"|Kingdom=="Unassigned"|Kingdom=="Archaea")

sum(taxa_sums(data_16S)==0)
data_16S <- prune_taxa(taxa_sums(data_16S)>0, data_16S)
any(sample_sums(data_16S)==0) #Some samples with no taxa, checked it's controls, nice

min(sample_sums(data_16S)) #883
max(sample_sums(data_16S)) # 3858740
mean(sample_sums(data_16S)) # 965783.5
median(sample_sums(data_16S)) # 913869 
sort(sample_sums(data_16S)) # 883 (control), 1274(control), 13022(control), 69343(first sample), 172129 .... going to cutoff at 100K
write.csv(sort(sample_sums(data_16S)),"Results/16S/readcounts.csv")


data_16S <- prune_samples(sample_sums(data_16S) > 100000, data_16S)
data_16S # left with 81 samples
data_16S <- prune_taxa(taxa_sums(data_16S) > 0, data_16S)
any(taxa_sums(data_16S)==0)
sum(sample_sums(data_16S)==0)
data_16S # 63875 taxa and 81 samples remain
mean(sample_sums(data_16S)) #1012433
median(sample_sums(data_16S)) #921452
sort(sample_sums(data_16S))
unique(sample_data(data_16S)$Type) #All ntc are trimmed out

tax_table(data_16S)

data_kingdom <- tax_glom(data_16S, taxrank = "Kingdom", NArm = F)
kingdommelt <- psmelt(data_kingdom)
unique(kingdommelt$Kingdom) #"Bacteria"   "Unassigned" "Archaea", good

write.csv(sort(sample_sums(data_16S)),"Results/16S/trimmed100Kreadcounts.csv")

##AMR-TE##
data_AMR
rank_names(data_AMR) # "Rank1" - "Rank6" not ideal, lets change em
colnames(tax_table(data_AMR)) <- c("Type","Class","Mechanism","Group","Gene","SNP")
rank_names(data_AMR) # beauty, now they are named properly
head(tax_table(data_AMR))

data_AMR_qcgf
rank_names(data_AMR_qcgf)
colnames(tax_table(data_AMR_qcgf)) <- c("Type","Class","Mechanism","Group","Gene","SNP")
rank_names(data_AMR_qcgf)
head(tax_table(data_AMR_qcgf))

# some QC checks
data_AMR <- subset_samples(data_AMR,Type=="Sample")
min(sample_sums(data_AMR)) # 14
max(sample_sums(data_AMR)) # 25237
mean(sample_sums(data_AMR)) #4187
median(sample_sums(data_AMR)) #2224 
sort(sample_sums(data_AMR)) # Trim at 1000 lose 19, trim at 750 12,trim at 500 lose 7, total of 82 samples; doing 500 for now
write.csv(sort(sample_sums(data_AMR)),"Results/TE/AMR_counts.csv")

data_AMR_qcgf <- subset_samples(data_AMR_qcgf,Type=="Sample")
min(sample_sums(data_AMR_qcgf)) #3910
max(sample_sums(data_AMR_qcgf)) #3300701
mean(sample_sums(data_AMR_qcgf)) #212687.3
median(sample_sums(data_AMR_qcgf)) #71056.5
sort(sample_sums(data_AMR_qcgf)) #3910, 6089, 7133, 8242, 8401, 11303

data_AMR_500 <- prune_samples(sample_sums(data_AMR)>500,data_AMR)
median(sample_sums(data_AMR_500)) #2373
mean(sample_sums(data_AMR_500)) #4982
sort(sample_sums(data_AMR_500)) #502 minimum

##MH-TE##
mh_TE_GSV.ps
str(sample_data(mh_TE_GSV.ps))

# some QC checks
min(sample_sums(data_mh)) # 2181216
max(sample_sums(data_mh)) # 90420890
mean(sample_sums(data_mh)) #38409721
median(sample_sums(data_mh)) #41259802
sort(sample_sums(data_mh)) # Trim at 4 mil? We can't do relative abundance
write.csv(sort(sample_sums(data_mh)),"MH_counts.csv")



#data_mh <- prune_samples(sample_sums(data_mh)>4000000,data_mh)
median(sample_sums(data_mh)) #41415084
mean(sample_sums(data_mh)) #39767113
sort(sample_sums(data_mh)) #6620617 minimum


# any taxa with no counted reads
sum(taxa_sums(data_mh)==0) #no, so of the samples removed, none contained genes absent in rest of dataset
any(sample_sums(data_mh)==0) # nope

####SeqDepth####
##16S##
data_16S #63875 taxa and 81 samples 
data_Genus <- tax_glom(data_16S, taxrank = "Genus", NArm=F)
data_Genus_melt <- psmelt(data_Genus)
write.csv(tax_table(data_16S), "taxa_16S.csv"); write.csv(otu_table(data_16S), "otus_16S.csv")

sample_data(data_16S)
sample_data(data_16S)$BRD <- factor(sample_data(data_16S)$BRD, levels = c("YES","NO","LATE"))
sample_data(data_16S)$Trial <- factor(sample_data(data_16S)$Trial, levels = c("Fall 2019","Fall 2020","Spring 2021","Fall 2021"))
sample_data(data_16S)$TRTxMETA <- factor(sample_data(data_16S)$TRTxMETA, levels = c("META_YES","META_NO","NO META_YES","NO META_NO"))

sample_names(data_16S) <- sample_data(data_16S)$ID


#make palettes, for smaller number, pull from bigger viridis




metaxbrd_palette <- c("#3B0F70FF" ,"#8C2981FF" ,"#DE4968FF", "#FE9F6DFF") 
time_palette <- c("maroon","gray")
brd_palette <-c( "#395D9CFF" , "#DEF5E5FF")
meta_palette <- c( "#D2E935FF","#7A0403FF")


##comparequestions
#Main interest (not including late brd)
main_16S <-subset_samples(data_16S, BRD!="LATE")
sum(taxa_sums(main_16S)==0) #2207
main_16S <- prune_taxa(taxa_sums(main_16S)>0,main_16S)
sum(sample_sums(main_16S)==0) #0, no samples without reads
main_16S.ps = main_16S

#Only late BRD
lateBRD_16S <-subset_samples(data_16S, BRD=="LATE")
sum(taxa_sums(lateBRD_16S)==0) #55589
lateBRD_16S <- prune_taxa(taxa_sums(lateBRD_16S)>0,lateBRD_16S)
sum(sample_sums(lateBRD_16S)==0) #0, no samples without reads

#Not include healthy
BRD_16S <- subset_samples(data_16S, BRD=="YES"|BRD=="LATE")
sum(taxa_sums(BRD_16S)==0) #29775
BRD_16S <- prune_taxa(taxa_sums(BRD_16S)>0,BRD_16S)
sum(sample_sums(BRD_16S)==0) #0, no samples without reads

#Looking at only arrival samples
arrival_16S <- subset_samples(data_16S, Time=="Arrival"&BRD!="LATE")
sum(taxa_sums(arrival_16S)==0) #24838
arrival_16S <- prune_taxa(taxa_sums(arrival_16S)>0, arrival_16S)
sum(sample_sums(arrival_16S)==0)

#Looking at only week3 samples
wk3_16S <- subset_samples(data_16S, Time=="Week 3"&BRD!="LATE")
sum(taxa_sums(wk3_16S)==0) #26944
wk3_16S  <- prune_taxa(taxa_sums(wk3_16S)>0, wk3_16S)
sum(sample_sums(wk3_16S)==0)


sample_sum_df <- data.frame(ASV_count = sample_sums(main_16S))
metadata_16S.df <- as(sample_data(main_16S),"data.frame")
SeqDepth_metadata_16S <- cbind(metadata_16S.df, sample_sum_df)

View(SeqDepth_metadata_16S)
# comparing treatment groups
group_by(SeqDepth_metadata_16S, TRTxMETA, Time) %>%
  shapiro_test(ASV_count) #Different from normal use wilcox

group_by(SeqDepth_metadata_16S,Time) %>%
  kruskal_test(ASV_count~TRTxMETA)

#When separated by BRD status and time, no difference in sequencing depth between META and NO META

group_by(SeqDepth_metadata_16S, TxGroup, Time) %>%
  wilcox_test(ASV_count~BRD)

#When separated by TxGroup status and time, no difference in sequencing depth between BRD status

group_by(SeqDepth_metadata_16S,TRTxMETA) %>%
  wilcox_test(ASV_count~Time)
#In meta_no trt, difference in Arrival and Week 3


SeqDepth_metadata_16S %>%
  reframe(median=median(ASV_count), min=min(ASV_count), max=max(ASV_count))

ggplot(SeqDepth_metadata, aes(x=TRTxMETA,y=ASV_count, color=Time, fill=Time, alpha=Time))+
  theme_bw()+
  geom_boxplot()+
  scale_color_manual(values = time_palette)+
  scale_fill_manual(values = time_palette)+
  #scale_x_discrete(limits=c("META_YES","NO META_YES","NO META_NO"))+
  scale_alpha_manual(values=c(0.7,0.7))+
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())

#When separated by TxGroup and BRD, difference in sequencing depth between arrival and 3 weeks in META-no treat group...unfortunate

group_by(SeqDepth_metadata) %>%
  kruskal_test(ASV_count~TRTxMETA)

##No difference in sequencing depth when looking at TRTxMETA
ggplot(SeqDepth_metadata, aes(x=Time,y=ASV_count, color=TRTxMETA, fill=TRTxMETA, alpha=TRTxMETA))+
  theme_bw()+
  geom_boxplot()+
  scale_color_manual(values = metaxbrd_palette)+
  scale_fill_manual(values = metaxbrd_palette)+
  #scale_x_discrete(limits=c("META_YES","NO META_YES","NO META_NO"))+
  scale_alpha_manual(values=c(0.7,0.7,0.7,0.7))+
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())

##TE##
data_amr#257 taxa and 75 sampless
tax_table(data_amr)
data_Gene <- tax_glom(data_amr, taxrank = "Gene", NArm=F)
data_Gene_melt <- psmelt(data_Gene)
write.csv(tax_table(data_Gene), "amr_genes.csv")


sample_data(data_amr)
sample_data(data_amr)$BRD <- factor(sample_data(data_amr)$BRD, levels = c("YES","NO","LATE"))
sample_data(data_amr)$Trial <- factor(sample_data(data_amr)$Trial, levels = c("Fall 2019","Fall 2020","Spring 2021","Fall 2021"))
sample_data(data_amr)$TRTxMETA <- factor(sample_data(data_amr)$TRTxMETA, levels = c("META_YES","META_NO","NO META_YES","NO META_NO"))

#Main interest (not including late brd)
main_amr <-subset_samples(data_amr, BRD!="LATE")
sum(taxa_sums(main_amr)==0) #0
sum(sample_sums(main_amr)==0) #0, no samples without reads

#Only late BRD
lateBRD_amr <-subset_samples(data_amr, BRD=="LATE")
sum(taxa_sums(lateBRD_amr)==0) #168
lateBRD_amr <- prune_taxa(taxa_sums(lateBRD_amr)>0,lateBRD_amr)
sum(sample_sums(lateBRD_amr)==0) #0, no samples without reads

#Not include healthy
BRD_amr <- subset_samples(data_amr, BRD=="YES"|BRD=="LATE")
sum(taxa_sums(BRD_amr)==0) #32
BRD_amr <- prune_taxa(taxa_sums(BRD_amr)>0,BRD_amr)
sum(sample_sums(BRD_amr)==0) #0, no samples without reads

#Looking at only arrival samples
arrival_amr <- subset_samples(data_amr, Time=="Arrival"&BRD!="LATE")
sum(taxa_sums(arrival_amr)==0) #97
arrival_amr <- prune_taxa(taxa_sums(arrival_amr)>0, arrival_amr)
sum(sample_sums(arrival_amr)==0)

#Looking at only week3 samples
wk3_amr <- subset_samples(data_amr, Time=="Week 3"&BRD!="LATE")
sum(taxa_sums(wk3_amr)==0) #12
wk3_amr <- prune_taxa(taxa_sums(wk3_amr)>0, wk3_amr)
sum(sample_sums(wk3_amr)==0)

main_amr.df <- as(sample_data(main_amr), "data.frame")

ggplot(main_amr.df, aes(x= Time, y= InputReads, fill = TRTxMETA, alpha= TRTxMETA,color= TRTxMETA)) +
  theme_bw() +
  geom_boxplot()+
  scale_fill_manual(values=metaxbrd_palette)+
  scale_color_manual(values = metaxbrd_palette)+
  scale_alpha_manual(values=c(0.7,0.7,0.7,0.7))

main_amr.df %>%
  reframe(median=median(InputReads), mean=mean(InputReads), sd=sd(InputReads), n=n())%>%
  mutate(se=sd/sqrt(n), lower_ci=median-qt(1-(0.05/2),n-1)*se,
         upper_ci=median+qt(1-(0.05/2),n-1)*se)

group_by(main_amr.df, Time) %>%
  kruskal_test(InputReads~TRTxMETA) #No difference

ggplot(main_amr.df, aes(x=TRTxMETA,y=InputReads, color=Time, fill=Time, alpha=Time))+
  theme_bw()+
  geom_boxplot()+
  scale_color_manual(values = time_palette)+
  scale_fill_manual(values = time_palette)+
  #scale_x_discrete(limits=c("META_YES","NO META_YES","NO META_NO"))+
  scale_alpha_manual(values=c(0.7,0.7))+
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())

group_by(main_amr.df, TRTxMETA) %>%
  wilcox_test(InputReads~Time) #No difference

##MH##
#data_mh#17 taxa and 79 samples
#tax_table(data_mh)
#data_mh_strain <- tax_glom(data_mh, taxrank = "Species|Strain", NArm=F)
#data_mh_strain_melt <- psmelt(data_mh_strain)
#write.csv(tax_table(data_mh_strain), "MH_strains.csv")

mh_TE_GSV.ps


sample_data(mh_TE_GSV.ps)
sample_data(mh_TE_GSV.ps)$BRD <- factor(sample_data(mh_TE_GSV.ps)$BRD, levels = c("YES","NO","LATE"))
sample_data(mh_TE_GSV.ps)$Trial <- factor(sample_data(mh_TE_GSV.ps)$Trial, levels = c("Fall 2019","Fall 2020","Spring 2021","Fall 2021"))
sample_data(mh_TE_GSV.ps)$TRTxMETA <- factor(sample_data(mh_TE_GSV.ps)$TRTxMETA, levels = c("META_YES","META_NO","NO META_YES","NO META_NO"))


#Main interest (not including late brd)
main_mh <-subset_samples(mh_TE_GSV.ps, BRD!="LATE")
sum(taxa_sums(main_mh)==0) #0
sum(sample_sums(main_mh)==0) #0, no samples without reads

#Only late BRD
lateBRD_mh <-subset_samples(mh_TE_GSV.ps, BRD=="LATE")
sum(taxa_sums(lateBRD_mh)==0) #0
sum(sample_sums(lateBRD_mh)==0) #0, no samples without reads
lateBRD_mh <- prune_taxa(taxa_sums(lateBRD_mh)>0,lateBRD_mh)

#Not include healthy
BRD_mh <- subset_samples(mh_TE_GSV.ps, BRD=="YES"|BRD=="LATE")
sum(taxa_sums(BRD_mh)==0) #0
sum(sample_sums(BRD_mh)==0) #0, no samples without reads
BRD_mh <- prune_taxa(taxa_sums(BRD_mh)>0,BRD_mh)

#Looking at only arrival samples
arrival_mh <- subset_samples(main_mh, Time=="Arrival"&BRD!="LATE")
sum(taxa_sums(arrival_mh)==0) #0
sum(sample_sums(arrival_mh)==0)

#Looking at only week3 samples
wk3_mh <- subset_samples(main_mh, Time=="Week 3"&BRD!="LATE")
sum(taxa_sums(wk3_mh)==0) #2
wk3_mh <- prune_taxa(taxa_sums(wk3_mh)>0, wk3_mh)
sum(sample_sums(wk3_mh)==0)

str(main_mh.df)
main_mh.df <- as(sample_data(main_mh), "data.frame")

ggplot(main_mh.df, aes(x= Time, y= InputReads, fill = TRTxMETA, alpha= TRTxMETA,color= TRTxMETA)) +
  theme_bw() +
  geom_boxplot()+
  scale_fill_manual(values=metaxbrd_palette)+
  scale_color_manual(values = metaxbrd_palette)+
  scale_alpha_manual(values=c(0.7,0.7,0.7,0.7))

group_by(main_mh.df, Time) %>%
  kruskal_test(InputReads~TRTxMETA) #Week 3 differences
group_by(main_mh.df, Time) %>%
  dunn_test(InputReads~TRTxMETA, p.adjust.method = "BH")#No meta yes lower than all

ggplot(main_mh.df, aes(x=TRTxMETA,y=InputReads, color=Time, fill=Time, alpha=Time))+
  theme_bw()+
  geom_boxplot()+
  scale_color_manual(values = time_palette)+
  scale_fill_manual(values = time_palette)+
  #scale_x_discrete(limits=c("META_YES","NO META_YES","NO META_NO"))+
  scale_alpha_manual(values=c(0.7,0.7))+
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())

group_by(main_mh.df, TRTxMETA) %>%
  wilcox_test(InputReads~Time) #No difference



####ALPHA DIVERSITY####
##16S##
#double check read count
sum(taxa_sums(main)==0) #0
sum(sample_sums(main)==0) #0

sum(taxa_sums(lateBRD)==0) #0
sum(sample_sums(lateBRD)==0) #0

sum(taxa_sums(BRD)==0) #0
sum(sample_sums(BRD)==0) #0

sum(taxa_sums(arrival)==0) #0
sum(sample_sums(arrival)==0) #0

sum(taxa_sums(wk3)==0) #0
sum(sample_sums(wk3)==0) #0

#calculate diversity metrics
alpha_div1 <- estimate_richness(main, measures = c("Observed", "Shannon", "Simpson","InvSimpson")) # richness, div
alpha_div2 <- estimate_pd(main) # faith's pd
alpha_div <- cbind(alpha_div1,alpha_div2)
alpha_div <- alpha_div[,c(1:5)]
metadata.df <- as(sample_data(main),"data.frame")
alpha_div_meta <- cbind(metadata.df, alpha_div)
alpha_div_meta # metadata and div metrics

alpha_div1_lateBRD <- estimate_richness(lateBRD, measures = c("Observed", "Shannon", "Simpson","InvSimpson")) # richness, div
alpha_div2_lateBRD <- estimate_pd(lateBRD) # faith's pd
alpha_div_lateBRD <- cbind(alpha_div1_lateBRD,alpha_div2_lateBRD)
alpha_div_lateBRD <- alpha_div_lateBRD[,c(1:5)]
metadata.df_lateBRD <- as(sample_data(lateBRD),"data.frame")
alpha_div_meta_lateBRD <- cbind(metadata.df_lateBRD, alpha_div_lateBRD)
alpha_div_meta_lateBRD # metadata and div metrics

alpha_div1_BRD <- estimate_richness(BRD, measures = c("Observed", "Shannon", "Simpson","InvSimpson")) # richness, div
alpha_div2_BRD <- estimate_pd(BRD) # faith's pd
alpha_div_BRD <- cbind(alpha_div1_BRD,alpha_div2_BRD)
alpha_div_BRD <- alpha_div_BRD[,c(1:5)]
metadata.df_BRD <- as(sample_data(BRD),"data.frame")
alpha_div_meta_BRD <- cbind(metadata.df_BRD, alpha_div_BRD)
alpha_div_meta_BRD # metadata and div metrics

alpha_div1_arrival <- estimate_richness(arrival, measures = c("Observed", "Shannon", "Simpson","InvSimpson")) # richness, div
alpha_div2_arrival <- estimate_pd(arrival) # faith's pd
alpha_div_arrival <- cbind(alpha_div1_arrival,alpha_div2_arrival)
alpha_div_arrival <- alpha_div_arrival[,c(1:5)]
metadata.df_arrival <- as(sample_data(arrival),"data.frame")
alpha_div_meta_arrival <- cbind(metadata.df_arrival, alpha_div_arrival)
alpha_div_meta_arrival # metadata and div metrics

alpha_div1_wk3 <- estimate_richness(wk3, measures = c("Observed", "Shannon", "Simpson","InvSimpson")) # richness, div
alpha_div2_wk3 <- estimate_pd(wk3) # faith's pd
alpha_div_wk3 <- cbind(alpha_div1_wk3,alpha_div2_wk3)
alpha_div_wk3 <- alpha_div_wk3[,c(1:5)]
metadata.df_wk3 <- as(sample_data(wk3),"data.frame")
alpha_div_meta_wk3 <- cbind(metadata.df_wk3, alpha_div_wk3)
alpha_div_meta_wk3 # metadata and div metrics

##TE##
#double check read count
sum(taxa_sums(main_amr)==0) #0
sum(sample_sums(main_amr)==0) #0

sum(taxa_sums(lateBRD_amr)==0) #0
sum(sample_sums(lateBRD_amr)==0) #0

sum(taxa_sums(BRD_amr)==0) #0
sum(sample_sums(BRD_amr)==0) #0

sum(taxa_sums(arrival_amr)==0) #0
sum(sample_sums(arrival_amr)==0) #0

sum(taxa_sums(wk3_amr)==0) #0
sum(sample_sums(wk3_amr)==0) #0

#calculate diversity metrics
alpha_div_amr <- estimate_richness(main_amr, measures = c("Observed", "Shannon", "Simpson","InvSimpson")) # richness, div
metadata_amr.df <- as(sample_data(main_amr),"data.frame")
alpha_div_meta_amr <- cbind(metadata_amr.df, alpha_div_amr)
alpha_div_meta_amr # metadata and div metrics

alpha_div_lateBRD_amr <- estimate_richness(lateBRD_amr, measures = c("Observed", "Shannon", "Simpson","InvSimpson")) # richness, div
metadata.df_lateBRD_amr <- as(sample_data(lateBRD_amr),"data.frame")
alpha_div_meta_lateBRD_amr <- cbind(metadata.df_lateBRD_amr, alpha_div_lateBRD_amr)
alpha_div_meta_lateBRD_amr # metadata and div metrics

alpha_div_BRD_amr <- estimate_richness(BRD_amr, measures = c("Observed", "Shannon", "Simpson","InvSimpson")) # richness, div
metadata.df_BRD_amr <- as(sample_data(BRD_amr),"data.frame")
alpha_div_meta_BRD_amr <- cbind(metadata.df_BRD_amr, alpha_div_BRD_amr)
alpha_div_meta_BRD_amr # metadata and div metrics

alpha_div_arrival_amr <- estimate_richness(arrival_amr, measures = c("Observed", "Shannon", "Simpson","InvSimpson")) # richness, div
metadata.df_arrival_amr <- as(sample_data(arrival_amr),"data.frame")
alpha_div_meta_arrival_amr <- cbind(metadata.df_arrival_amr, alpha_div_arrival_amr)
alpha_div_meta_arrival_amr # metadata and div metrics

alpha_div_wk3_amr <- estimate_richness(wk3_amr, measures = c("Observed", "Shannon", "Simpson","InvSimpson")) # richness, div
metadata.df_wk3_amr <- as(sample_data(wk3_amr),"data.frame")
alpha_div_meta_wk3_amr <- cbind(metadata.df_wk3_amr, alpha_div_wk3_amr)
alpha_div_meta_wk3_amr # metadata and div metrics

##TE_MH##
#double check read count
sum(taxa_sums(main_mh)==0) #0
sum(sample_sums(main_mh)==0) #0

sum(taxa_sums(lateBRD_mh)==0) #0
sum(sample_sums(lateBRD_mh)==0) #0

sum(taxa_sums(BRD_mh)==0) #0
sum(sample_sums(BRD_mh)==0) #0

sum(taxa_sums(arrival_mh)==0) #0
sum(sample_sums(arrival_mh)==0) #0

sum(taxa_sums(wk3_mh)==0) #0
sum(sample_sums(wk3_mh)==0) #0

#calculate diversity metrics
main_mh_for_alpha <- transform_sample_counts(main_mh, as.integer)

alpha_div_mh <- estimate_richness(main_mh_for_alpha, measures = c("Observed", "Shannon")) # richness, div
metadata_mh.df <- as(sample_data(main_mh_for_alpha),"data.frame")
alpha_div_meta_mh <- cbind(metadata_mh.df, alpha_div_mh)
alpha_div_meta_mh # metadata and div metrics
str(metadata_mh.df)
str(alpha_div_mh)

##Describing MH alignment numbers####

str(alpha_div_meta_mh)
alpha_div_meta_mh %>%
  reframe(median=median(Mhalign))

alpha_div_meta_mh %>%
  reframe(median=median(StrainAlign))

mhaligntable <- alpha_div_meta_mh %>%
  reframe(median=median(Mhalign),mean=mean(Mhalign), sd=sd(Mhalign), n=n())%>%
  mutate(se=sd/sqrt(n), lower_ci=median-qt(1-(0.05/2),n-1)*se,
         upper_ci=median+qt(1-(0.05/2),n-1)*se)

write.csv(mhaligntable, "mhalignment.csv")

alpha_div_meta_mh %>% 
  group_by(Time) %>%
  kruskal_test(Mhalign~TRTxMETA) #difference at week 3

alpha_div_meta_mh %>% 
  group_by(Time) %>%
  dunn_test(Mhalign~TRTxMETA,p.adjust.method = "BH") #difference at week 3

alpha_div_meta_mh %>% 
  group_by(TRTxMETA) %>%
  dunn_test(Mhalign~Time)

mhstrainaligntable <- alpha_div_meta_mh %>%
  reframe(median=median(StrainAlign),mean=mean(StrainAlign), sd=sd(StrainAlign), n=n())%>%
  mutate(se=sd/sqrt(n), lower_ci=median-qt(1-(0.05/2),n-1)*se,
         upper_ci=median+qt(1-(0.05/2),n-1)*se)

write.csv(mhstrainaligntable, "mhstrainalignment.csv")

alpha_div_meta_mh %>% 
  group_by(Time) %>%
  kruskal_test(StrainAlign~TRTxMETA) #NO DIFFERENCE

alpha_div_meta_mh %>% 
  group_by(TRTxMETA) %>%
  wilcox_test(StrainAlign~Time)

alpha_div_lateBRD_mh <- estimate_richness(lateBRD_mh, measures = c("Observed", "Shannon", "Simpson","InvSimpson")) # richness, div
metadata.df_lateBRD_mh <- as(sample_data(lateBRD_mh),"data.frame")
alpha_div_meta_lateBRD_mh <- cbind(metadata.df_lateBRD_mh, alpha_div_lateBRD_mh)
alpha_div_meta_lateBRD_mh # metadata and div metrics

alpha_div_BRD_mh <- estimate_richness(BRD_mh, measures = c("Observed", "Shannon", "Simpson","InvSimpson")) # richness, div
metadata.df_BRD_mh <- as(sample_data(BRD_mh),"data.frame")
alpha_div_meta_BRD_mh <- cbind(metadata.df_BRD_mh, alpha_div_BRD_mh)
alpha_div_meta_BRD_mh # metadata and div metrics

alpha_div_arrival_mh <- estimate_richness(arrival_mh, measures = c("Observed", "Shannon", "Simpson","InvSimpson")) # richness, div
metadata.df_arrival_mh <- as(sample_data(arrival_mh),"data.frame")
alpha_div_meta_arrival_mh <- cbind(metadata.df_arrival_mh, alpha_div_arrival_mh)
alpha_div_meta_arrival_mh # metadata and div metrics

alpha_div_wk3_mh <- estimate_richness(wk3_mh, measures = c("Observed", "Shannon", "Simpson","InvSimpson")) # richness, div
metadata.df_wk3_mh <- as(sample_data(wk3_mh),"data.frame")
alpha_div_meta_wk3_mh <- cbind(metadata.df_wk3_mh, alpha_div_wk3_mh)
alpha_div_meta_wk3_mh # metadata and div metrics

##stats and plots####
####RICHNESS####
##16S
##main##
ggplot(alpha_div_meta, aes(x=Time,y=Observed, color=TRTxMETA, fill=TRTxMETA, alpha=TRTxMETA))+
  labs()+
  theme_bw()+
  geom_boxplot()+
  geom_point(stat = "identity",position = position_dodge(width = 0.75))+
  scale_color_manual(values = metaxbrd_palette)+
  scale_fill_manual(values=  metaxbrd_palette)+
  scale_alpha_manual(values=c(0.7,0.7,0.7,0.7))+
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "none",
        panel.border = element_rect(colour= "black", linewidth = 1),
        title = element_text(size = 28),
        axis.ticks = element_line(colour = "black", linewidth = 0.75),
        axis.text = element_blank(),
        axis.text.x = element_blank(),
        axis.title = element_blank())

group_by(alpha_div_meta,Time)%>%
  kruskal_test(Observed~TRTxMETA) #No difference in richness among groups

group_by(alpha_div_meta,Time)%>%
  dunn_test(Observed~TRTxMETA, p.adjust.method = "BH") #No difference in richness among groups

ggplot(alpha_div_meta, aes(x=Time,y=Shannon, color=TRTxMETA, fill=TRTxMETA, alpha=TRTxMETA))+
  labs()+
  theme_bw()+
  geom_boxplot()+
  geom_point(stat = "identity",position = position_dodge(width = 0.75))+
  scale_color_manual(values = metaxbrd_palette)+
  scale_fill_manual(values=  metaxbrd_palette)+
  scale_alpha_manual(values=c(0.7,0.7,0.7,0.7))+
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "none",
        panel.border = element_rect(colour= "black", linewidth = 1),
        title = element_text(size = 28),
        axis.ticks = element_line(colour = "black", linewidth = 0.75),
        axis.text = element_blank(),
        axis.text.x = element_blank(),
        axis.title = element_blank())

group_by(alpha_div_meta,Time)%>%
  kruskal_test(Shannon~TRTxMETA) #Difference at week 3

group_by(alpha_div_meta,Time)%>%
  dunn_test(Shannon~TRTxMETA, p.adjust.method = "BH") #CT > MN (P=.02); CN > CT

group_by(alpha_div_meta,Time,BRD)%>%
  wilcox_test(Observed~TxGroup) #No difference in richness among groups

group_by(alpha_div_meta,Time,TxGroup)%>%
  wilcox_test(Observed~BRD) #Difference in NO META week 3

ggplot(alpha_div_meta, aes(x=TRTxMETA,y=Observed, color=Time, fill=Time, alpha=Time))+
  theme_bw()+
  geom_boxplot()+
  #facet_wrap(~BRD, ncol = 2)+
  scale_color_manual(values = time_palette)+
  scale_fill_manual(values=  time_palette)+
  scale_alpha_manual(values=c(0.7,0.7,0.7,0.7))+
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())

group_by(alpha_div_meta,TRTxMETA) %>%
  wilcox_test(Observed~Time)

##lateBRD##
ggplot(alpha_div_meta_lateBRD, aes(x=Time, y=Observed, fill=TxGroup, color=TxGroup))+
  theme_bw()+
  geom_boxplot()+
  #facet_wrap(~BRD, ncol = 2)+
  scale_color_manual(values = meta_palette)+
  scale_fill_manual(values=  meta_palette)+
  scale_alpha_manual(values=c(0.7,0.7,0.7,0.7))+
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())
#No stats, 1 pool each

##TE##
ggplot(alpha_div_meta_amr, aes(x=Time,y=Observed, color=TRTxMETA, fill=TRTxMETA, alpha=TRTxMETA))+
  theme_bw()+
  geom_boxplot()+
  #facet_wrap(~BRD, ncol = 2)+
  scale_color_manual(values = metaxbrd_palette)+
  scale_fill_manual(values=  metaxbrd_palette)+
  scale_alpha_manual(values=c(0.7,0.7,0.7,0.7))+
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "none",
        panel.border = element_rect(colour= "black", linewidth = 1),
        title = element_text(size = 28),
        axis.ticks = element_line(colour = "black", linewidth = 0.75),
        axis.text = element_text(colour = "black", size = 12),
        axis.text.x = element_blank(),
        axis.title = element_blank())

group_by(alpha_div_meta_amr,Time)%>%
  kruskal_test(Observed~TRTxMETA) #Difference in Week 3

group_by(alpha_div_meta_amr,Time)%>%
  dunn_test(Observed~TRTxMETA, p.adjust.method = "BH") #Higher number of unique ARGs at week 3 in META_NO compared to NO META_NO

group_by(alpha_div_meta_amr,Time,BRD)%>%
  wilcox_test(Observed~TxGroup) #Higher number of unique ARGs at week 3, not treated, in META_NO compared to NO META_NO

group_by(alpha_div_meta_amr,Time,TxGroup)%>%
  wilcox_test(Observed~BRD) #WHen separated by treatment group and time, no difference in BRD

ggplot(alpha_div_meta_amr, aes(x=TRTxMETA,y=Observed, color=Time, fill=Time, alpha=Time))+
  theme_bw()+
  geom_boxplot()+
  #facet_wrap(~BRD, ncol = 2)+
  scale_color_manual(values = time_palette)+
  scale_fill_manual(values=  time_palette)+
  scale_alpha_manual(values=c(0.7,0.7,0.7,0.7))+
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())

group_by(alpha_div_meta_amr,TRTxMETA) %>%
  wilcox_test(Observed~Time) #In animals that received metaphylaxis, regardless of treatment, increase in number of observed ARGs; Other groups not statistically significant


##lateBRD##
ggplot(alpha_div_meta_lateBRD_amr, aes(x=Time, y=Observed, fill=TxGroup, color=TxGroup))+
  theme_bw()+
  geom_boxplot()+
  #facet_wrap(~BRD, ncol = 2)+
  scale_color_manual(values = meta_palette)+
  scale_fill_manual(values=  meta_palette)+
  scale_alpha_manual(values=c(0.7,0.7,0.7,0.7))+
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())
#No stats, 1 pool each

##TE_MH##
ggplot(alpha_div_meta_mh, aes(x=Time,y=Observed, color=TRTxMETA, fill=TRTxMETA, alpha=TRTxMETA))+
  theme_bw()+
  geom_boxplot()+
  scale_color_manual(values = metaxbrd_palette)+
  scale_y_continuous(limits = c(7,18))+
  scale_fill_manual(values=  metaxbrd_palette)+
  scale_alpha_manual(values=c(0.7,0.7,0.7,0.7))+
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "none",
        panel.border = element_rect(colour= "black", linewidth = 1),
        title = element_text(size = 28),
        axis.ticks = element_line(colour = "black", linewidth = 0.75),
        axis.text = element_text(colour = "black", size = 14),
        axis.text.x = element_blank(),
        axis.title = element_blank())

group_by(alpha_div_meta_mh,Time)%>%
  kruskal_test(Observed~TRTxMETA) #Difference in Week 3

group_by(alpha_div_meta_mh,Time,TRTxMETA)%>%
  reframe(strain=median(Observed)) #Difference in Week 3

group_by(alpha_div_meta_mh,Time)%>%
  dunn_test(Observed~TRTxMETA, p.adjust.method = "BH") # META_NO    higher number of strains than NO META_YES

group_by(alpha_div_meta_mh,TRTxMETA)%>%
  wilcox_test(Observed~Time) #Higher number of unique strains s at week 3, not treated, in META_NO compared to NO META_NO

group_by(alpha_div_meta_mh,Time,TxGroup)%>%
  wilcox_test(Observed~BRD) #WHen separated by treatment group and time, no difference in BRD

ggplot(alpha_div_meta_mh, aes(x=TRTxMETA,y=Observed, color=Time, fill=Time, alpha=Time))+
  theme_bw()+
  geom_boxplot()+
  #facet_wrap(~BRD, ncol = 2)+
  scale_color_manual(values = time_palette)+
  scale_fill_manual(values=  time_palette)+
  scale_alpha_manual(values=c(0.7,0.7,0.7,0.7))+
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())

group_by(alpha_div_meta_mh,TRTxMETA) %>%
  wilcox_test(Observed~Time) #In no meta treat, lower # of strains at week 3 than arrival


##lateBRD##
ggplot(alpha_div_meta_lateBRD_mh, aes(x=Time, y=Observed, fill=TxGroup, color=TxGroup))+
  theme_bw()+
  geom_boxplot()+
  #facet_wrap(~BRD, ncol = 2)+
  scale_color_manual(values = meta_palette)+
  scale_fill_manual(values=  meta_palette)+
  scale_alpha_manual(values=c(0.7,0.7,0.7,0.7))+
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())
#No stats, 1 pool each

####DIVERSITY####
##16S
##main##
ggplot(alpha_div_meta, aes(x=Time,y=Shannon, color=TRTxMETA, fill=TRTxMETA, alpha=TRTxMETA))+
  theme_bw()+
  geom_boxplot()+
  scale_color_manual(values = metaxbrd_palette)+
  scale_y_continuous(limits = c(0,5.2))+
  scale_fill_manual(values=  metaxbrd_palette)+
  scale_alpha_manual(values=c(0.7,0.7,0.7,0.7))+
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "none",
        panel.border = element_rect(colour= "black", linewidth = 1),
        title = element_text(size = 28),
        axis.ticks = element_line(colour = "black", linewidth = 0.75),
        axis.text = element_text(colour = "black", size = 14),
        axis.text.x = element_blank(),
        axis.title = element_blank())

group_by(alpha_div_meta,Time)%>%
  kruskal_test(Shannon~TRTxMETA) #Difference at week 3

group_by(alpha_div_meta,Time)%>%
  dunn_test(Shannon~TRTxMETA, p.adjust.method = "BH") #At week 3, in no meta, Higher diversity in animals not treated

group_by(alpha_div_meta,Time,BRD)%>%
  wilcox_test(Shannon~TxGroup) #No difference in richness among groups

group_by(alpha_div_meta,Time,TxGroup)%>%
  wilcox_test(Shannon~BRD) #same story

ggplot(alpha_div_meta, aes(x=TRTxMETA,y=Shannon, color=Time, fill=Time, alpha=Time))+
  theme_bw()+
  geom_boxplot()+
  #facet_wrap(~BRD, ncol = 2)+
  scale_color_manual(values = time_palette)+
  scale_fill_manual(values=  time_palette)+
  scale_alpha_manual(values=c(0.7,0.7,0.7,0.7))+
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())

group_by(alpha_div_meta,TRTxMETA) %>%
  wilcox_test(Shannon~Time) #In META_NO-TRT, NO META_TREAT, lower diversity at week 3 compared to arrival

##lateBRD##
ggplot(alpha_div_meta_lateBRD, aes(x=Time, y=Shannon, fill=TxGroup, color=TxGroup))+
  theme_bw()+
  geom_boxplot()+
  #facet_wrap(~BRD, ncol = 2)+
  scale_color_manual(values = meta_palette)+
  scale_fill_manual(values=  meta_palette)+
  scale_alpha_manual(values=c(0.7,0.7,0.7,0.7))+
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())
#No stats, 1 pool each

##TE##
ggplot(alpha_div_meta_amr, aes(x=Time,y=Shannon, color=TRTxMETA, fill=TRTxMETA, alpha=TRTxMETA))+
  theme_bw()+
  geom_boxplot()+
  #facet_wrap(~BRD, ncol = 2)+
  scale_color_manual(values = metaxbrd_palette)+
  scale_fill_manual(values=  metaxbrd_palette)+
  scale_y_continuous(limits = c(0,5.2))+
  scale_alpha_manual(values=c(0.7,0.7,0.7,0.7))+
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "none",
        panel.border = element_rect(colour= "black", linewidth = 1),
        title = element_text(size = 28),
        axis.ticks = element_line(colour = "black", linewidth = 0.75),
        axis.text = element_text(colour = "black", size = 14),
        axis.text.x = element_blank(),
        axis.title = element_blank())

group_by(alpha_div_meta_amr,Time)%>%
  kruskal_test(Shannon~TRTxMETA) #Difference in Week 3

group_by(alpha_div_meta_amr,Time)%>%
  dunn_test(Shannon~TRTxMETA, p.adjust.method = "BH") #In animals not treated for BRD, lower diversity of ARGs in NO META compared to META

group_by(alpha_div_meta_amr,Time,BRD)%>%
  wilcox_test(Shannon~TxGroup) #Higher number of unique ARGs at week 3, not treated, in META_NO compared to NO META_NO

group_by(alpha_div_meta_amr,Time,TxGroup)%>%
  wilcox_test(Shannon~BRD) #WHen separated by treatment group and time, no difference in BRD

ggplot(alpha_div_meta_amr, aes(x=TRTxMETA,y=Shannon, color=Time, fill=Time, alpha=Time))+
  theme_bw()+
  geom_boxplot()+
  #facet_wrap(~BRD, ncol = 2)+
  scale_color_manual(values = time_palette)+
  scale_fill_manual(values=  time_palette)+
  scale_alpha_manual(values=c(0.7,0.7,0.7,0.7))+
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())

group_by(alpha_div_meta_amr,TRTxMETA) %>%
  wilcox_test(Shannon~Time) #All but no meta_trt had increase in diversity of ARGs at week 3 compared to


##lateBRD##
ggplot(alpha_div_meta_lateBRD_amr, aes(x=Time, y=Shannon, fill=TxGroup, color=TxGroup, alpha=TxGroup))+
  theme_bw()+
  geom_point(position = position_dodge(width=0.75))+
  #facet_wrap(~BRD, ncol = 2)+
  scale_color_manual(values = meta_palette)+
  scale_fill_manual(values=  meta_palette)+
  scale_alpha_manual(values=c(0.7,0.7,0.7,0.7))+
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())
#No stats, 1 pool each

##TE-MH##
ggplot(alpha_div_meta_mh, aes(x=Time,y=Shannon, color=TRTxMETA, fill=TRTxMETA, alpha=TRTxMETA))+
  theme_bw()+
  geom_boxplot()+
  #facet_wrap(~BRD, ncol = 2)+
  scale_color_manual(values = metaxbrd_palette)+
  scale_fill_manual(values=  metaxbrd_palette)+
  scale_alpha_manual(values=c(0.7,0.7,0.7,0.7))+
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())

group_by(alpha_div_meta_mh,Time)%>%
  kruskal_test(Shannon~TRTxMETA) #Difference in Week 3

group_by(alpha_div_meta_mh,Time)%>%
  dunn_test(Shannon~TRTxMETA, p.adjust.method = "BH") #higher diversity in no meta yes compared to meta no

group_by(alpha_div_meta_mh,Time,BRD)%>%
  wilcox_test(Shannon~TxGroup) #Higher number of unique ARGs at week 3, not treated, in META_NO compared to NO META_NO

group_by(alpha_div_meta_mh,Time,TxGroup)%>%
  wilcox_test(Shannon~BRD) #WHen separated by treatment group and time, no difference in BRD

ggplot(alpha_div_meta_mh, aes(x=TRTxMETA,y=Shannon, color=Time, fill=Time, alpha=Time))+
  theme_bw()+
  geom_boxplot()+
  #facet_wrap(~BRD, ncol = 2)+
  scale_color_manual(values = time_palette)+
  scale_fill_manual(values=  time_palette)+
  scale_alpha_manual(values=c(0.7,0.7,0.7,0.7))+
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())

group_by(alpha_div_meta_mh,TRTxMETA) %>%
  wilcox_test(Shannon~Time) #In meta notrt higher diversithy of strains at arrival compared to 3 weeks


##lateBRD##
ggplot(alpha_div_meta_lateBRD_mh, aes(x=Time, y=Shannon, fill=TxGroup, color=TxGroup, alpha=TxGroup))+
  theme_bw()+
  geom_point(position = position_dodge(width=0.75))+
  #facet_wrap(~BRD, ncol = 2)+
  scale_color_manual(values = meta_palette)+
  scale_fill_manual(values=  meta_palette)+
  scale_alpha_manual(values=c(0.7,0.7,0.7,0.7))+
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())
#No stats, 1 pool each

####BETA-DIVERSITY####
##16S##
#double check read count
sum(taxa_sums(main)==0) #0
sum(sample_sums(main)==0) #0

sum(taxa_sums(lateBRD)==0) #0
sum(sample_sums(lateBRD)==0) #0

sum(taxa_sums(BRD)==0) #0
sum(sample_sums(BRD)==0) #0

sum(taxa_sums(arrival)==0) #0
sum(sample_sums(arrival)==0) #0

sum(taxa_sums(wk3)==0) #0
sum(sample_sums(wk3)==0) #0
##all good

##transform sample counts
main_16S.css <- phyloseq_transform_css(main,log = F)
main_16S.css.df <- as(sample_data(main),"data.frame")

lateBRD_16S.css <- phyloseq_transform_css(lateBRD,log = F)
lateBRD_16S.css.df <- as(sample_data(lateBRD),"data.frame")

BRD_16S.css <- phyloseq_transform_css(BRD,log = F)
BRD_16S.css.df <- as(sample_data(BRD),"data.frame")

arrival_16S.css <- phyloseq_transform_css(arrival, log=F)
arrival_16S.css.df <- as(sample_data(arrival), "data.frame")

wk3_16S.css <- phyloseq_transform_css(wk3, log=F)
wk3_16S.css.df <- as(sample_data(wk3), "data.frame")

##### CALCULATE DISTANCES ####
#generalized UniFrac
main_16S_gunifrac.dist <- gunifrac(main_16S.css)
lateBRD_16S_gunifrac.dist <-gunifrac(lateBRD_16S.css)
BRD_16S_gunifrac.dist <- gunifrac(BRD_16S.css) #need to redo, accidentally overwrote
arrival_16S_gunifrac.dist <-gunifrac(arrival_16S.css) #need to redo, accidentally overwrote
wk3_16S_gunifrac.dist <-gunifrac(wk3_16S.css) #need to redo, accidentally overwrote

#brays
main_16S_bray.dist <- vegdist(t(otu_table(main_16S.css)), method = "bray")
lateBRD_16S_bray.dist <- vegdist(t(otu_table(lateBRD_16S.css)), method = "bray")
BRD_16S_gunifrac.dist <- vegdist(t(otu_table(BRD_16S.css)), method = "bray")
arrival_16S_bray.dist <- vegdist(t(otu_table(arrival_16S.css)), method = "bray")
wk3_16S_bray.dist <- vegdist(t(otu_table(wk3_16S.css)), method = "bray")

##do brays for now, rerun gunifrac later
#### ORDINATE ####
##main##
main_16S_bray.ord <- ordinate(main_16S.css, method="NMDS", distance = main_16S_bray.dist)
main_16S_bray_plot1 <- ordiplot(main_16S_bray.ord$points)
main_16S_bray_siteslong <- sites.long(main_16S_bray_plot1, main_16S.css.df)
main_16S_bray_centroids <- envfit(main_16S_bray.ord~main_16S.css.df$TRTxMETA)
main_16S_bray_centroids
TRTxMETA_col=c("MT","MN","CT","CN")
main_16S_bray_NMDS_col1 <- c(-0.0307,-0.0301,0.2399,-0.1470)
main_16S_bray_NMDS_col2 <- c(0.0874,-0.0364, 0.2063,-0.1633)
main_16S_bray_centroids_df <- data.frame(TRTxMETA_col,main_16S_bray_NMDS_col1, main_16S_bray_NMDS_col2)

arrival_16S_bray.ord <- ordinate(arrival_16S.css, method="NMDS", distance = arrival_16S_bray.dist)
arrival_16S_bray_plot1 <- ordiplot(arrival_16S_bray.ord$points)
arrival_16S_bray_siteslong <- sites.long(arrival_16S_bray_plot1, arrival_16S.css.df)
arrival_16S_bray_centroids <- envfit(arrival_16S_bray.ord~arrival_16S.css.df$TRTxMETA)
arrival_16S_bray_centroids
arrival_16S_bray_NMDS_col1 <- c(-0.0146,-0.0127,0.2342,-0.1568)
arrival_16S_bray_NMDS_col2 <- c(0.2380,0.0430, -0.2246,0.0263)
arrival_16S_bray_centroids_df <- data.frame(TRTxMETA_col,arrival_16S_bray_NMDS_col1, arrival_16S_bray_NMDS_col2)

wk3_16S_bray.ord <- ordinate(wk3_16S.css, method="NMDS", distance = wk3_16S_bray.dist)
wk3_16S_bray_plot1 <- ordiplot(wk3_16S_bray.ord$points)
wk3_16S_bray_siteslong <- sites.long(wk3_16S_bray_plot1, wk3_16S.css.df)
wk3_16S_bray_centroids <- envfit(wk3_16S_bray.ord~wk3_16S.css.df$TRTxMETA)
wk3_16S_bray_centroids
wk3_16S_bray_NMDS_col1 <- c(-0.1880,-0.0776, 0.5686, -0.3179)
wk3_16S_bray_NMDS_col2 <- c(-0.2997, -0.0735, -0.0661, 0.2534)
wk3_16S_bray_centroids_df <- data.frame(TRTxMETA_col,wk3_16S_bray_NMDS_col1, wk3_16S_bray_NMDS_col2)


##plot
ggplot() + theme_bw() +
  labs(x= "NMDS1", y= "NMDS2", title = "Bray's Distance") +
  geom_vline(xintercept = c(0), color = "grey70", linetype = 2) +
  geom_hline(yintercept = c(0), color = "grey70", linetype = 2) +  
  scale_x_continuous(sec.axis = dup_axis(labels=NULL, name=NULL)) +
  scale_y_continuous(sec.axis = dup_axis(labels=NULL, name=NULL)) +
  scale_shape_manual(values = c(19,19,19,19)) +
  geom_point(data = main_16S_bray_siteslong, aes(x=axis1,y=axis2, colour= TRTxMETA, shape = TRTxMETA, alpha = TRTxMETA, size = TRTxMETA)) +
  scale_alpha_manual(values = c(0.5,0.5,0.5,0.5), guide = "none") +
  scale_size_manual(values = c(4,4,4,4)) +
  stat_ellipse(data = main_16S_bray_siteslong, geom = "polygon", aes(x=axis1,y=axis2, colour= TRTxMETA, fill = TRTxMETA), alpha = c(0.06), lty=2, level = 0.90, linewidth = 1) +
  geom_point(data =main_16S_bray_centroids_df, aes(x=main_16S_bray_NMDS_col1, y=main_16S_bray_NMDS_col2), fill = metaxbrd_palette, colour = metaxbrd_palette, size = 10, shape = c(19,19,19,19)) +
  geom_text(data = main_16S_bray_centroids_df, aes(x=main_16S_bray_NMDS_col1, y=main_16S_bray_NMDS_col2, label = TRTxMETA_col), colour = "white", size = 6, fontface = "bold") +
  scale_colour_manual(values =metaxbrd_palette) +
  scale_fill_manual(values = metaxbrd_palette) +
  theme(#legend.position = "none",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(colour = "black", linewidth = 1),
    axis.title = element_text(size = 16),
    axis.text = element_text(size = 12, colour = "black"),
    plot.title=element_blank())

#stats
adonis2(main_16S_bray.dist ~ BRD+Time, main_16S.css.df, nperm = 9999) # Sig: 0.016
adonis2(main_16S_bray.dist~Time, main_16S.css.df, nperm=9999, strata = main_16S.css.df$TRTxMETA)


adonis2(main_16S_bray.dist~TRTxMETA+Time, main_16S.css.df, nperm = 9999) #Sig: P= 0.017
pairwise.adonis2(main_16S_bray.dist ~ BRD+Time, main_16S.css.df, nperm = 9999,  p.adjust.methods="BH")
pairwise.adonis2(main_16S_bray.dist ~ TRTxMETA, main_16S.css.df, nperm = 9999, strata = "Time", p.adjust.methods="BH") #In NO META calves, treated different from not treated (P=0.0014)
pairwise.adonis2(main_16S_bray.dist ~ Time+TRTxMETA, main_16S.css.df, nperm = 9999,  p.adjust.methods="BH") #In all groups, community structure was significantly different at arrival compared to week 3

main_16S_bray.disper <- betadisper(main_16S_bray.dist, main_16S.css.df$Time)
main_16S_bray.perm <- permutest(main_16S_bray.disper, permutations = 9999,pairwise = F)
main_16S_bray.disper <- permutest(main_16S_bray.disper, permutations = 9999,pairwise = T)


##plot-arrival
ggplot() + theme_bw() +
  labs(x= "NMDS1", y= "NMDS2", title = "Bray's Distance") +
  geom_vline(xintercept = c(0), color = "grey70", linetype = 2) +
  geom_hline(yintercept = c(0), color = "grey70", linetype = 2) +  
  scale_x_continuous(sec.axis = dup_axis(labels=NULL, name=NULL)) +
  scale_y_continuous(sec.axis = dup_axis(labels=NULL, name=NULL)) +
  scale_shape_manual(values = c(19,19,19,19)) +
  geom_point(data = arrival_16S_bray_siteslong, aes(x=axis1,y=axis2, colour= TRTxMETA, shape = TRTxMETA, alpha = TRTxMETA, size = TRTxMETA)) +
  scale_alpha_manual(values = c(0.7,0.7,0.7,0.7), guide = "none") +
  scale_size_manual(values = c(4,4,4,4)) +
  stat_ellipse(data = arrival_16S_bray_siteslong, geom = "polygon", aes(x=axis1,y=axis2, colour= TRTxMETA, fill = TRTxMETA), alpha = c(0.06), lty=2, level = 0.95, linewidth = 1) +
  geom_point(data =arrival_16S_bray_centroids_df, aes(x=arrival_16S_bray_NMDS_col1, y=arrival_16S_bray_NMDS_col2), fill = metaxbrd_palette, colour = metaxbrd_palette, size = 8, shape = c(19,19,19,19)) +
  geom_text(data = arrival_16S_bray_centroids_df, aes(x=arrival_16S_bray_NMDS_col1, y=arrival_16S_bray_NMDS_col2, label = TRTxMETA_col), colour = "white", size = 4, fontface = "bold") +
  scale_colour_manual(values =metaxbrd_palette) +
  scale_fill_manual(values = metaxbrd_palette) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "none",
        panel.border = element_rect(colour= "black", linewidth = 1),
        title = element_blank(),
        axis.ticks = element_line(colour = "black", linewidth = 0.75),
        axis.text = element_text(colour = "black", size = 14),
        axis.title = element_blank())

#stats
#structure
adonis2(arrival_16S_bray.dist ~ BRD, arrival_16S.css.df, nperm = 9999, strata=arrival_16S.css.df$TxGroup) #NS
adonis2(arrival_16S_bray.dist ~ TxGroup, arrival_16S.css.df, nperm = 9999) #NS
adonis2(arrival_16S_bray.dist ~ TxGroup+BRD, arrival_16S.css.df,nperm=9999) #NS
adonis2(arrival_16S_bray.dist ~ TRTxMETA, arrival_16S.css.df, nperm=9999) #Sig, p=0.017, R2=0.12
pairwise.adonis2(arrival_16S_bray.dist ~ TRTxMETA, arrival_16S.css.df, nperm = 9999,  p.adjust.methods="BH") #animals that did not receive metaphylaxis, sick different from healthy P=0.001, R2=0.13473
#distribution
arrival_16S_bray.disper <- betadisper(arrival_16S_bray.dist, arrival_16S.css.df$TRTxMETA)
arrival_16S_bray.permdisp <- permutest(arrival_16S_bray.disper, permutations = 9999,pairwise = F)
arrival_16S_bray.pairwise.permdisp <- permutest(arrival_16S_bray.disper, permutations = 9999,pairwise = T)
arrival_16S_bray.pairwise.permdisp ##animals that did not receive metaphylaxis, sick different dispersion from healthy P=0.001, R2=0.13473

##plot-wk3
ggplot() + theme_bw() +
  labs(x= "NMDS1", y= "NMDS2", title = "Bray's Distance") +
  geom_vline(xintercept = c(0), color = "grey70", linetype = 2) +
  geom_hline(yintercept = c(0), color = "grey70", linetype = 2) +  
  scale_x_continuous(sec.axis = dup_axis(labels=NULL, name=NULL)) +
  scale_y_continuous( breaks = c(-1,0,1), sec.axis = dup_axis(labels = NULL, name=NULL)) +
  scale_shape_manual(values = c(19,19,19,19)) +
  geom_point(data = wk3_16S_bray_siteslong, aes(x=axis1,y=axis2, colour= TRTxMETA, shape = TRTxMETA, alpha = TRTxMETA, size = TRTxMETA)) +
  scale_alpha_manual(values = c(0.7,0.7,0.7,0.7), guide = "none") +
  scale_size_manual(values = c(4,4,4,4)) +
  stat_ellipse(data = wk3_16S_bray_siteslong, geom = "polygon", aes(x=axis1,y=axis2, colour= TRTxMETA, fill = TRTxMETA), alpha = c(0.06), lty=2, level = 0.95, linewidth = 1) +
  geom_point(data =wk3_16S_bray_centroids_df, aes(x=wk3_16S_bray_NMDS_col1, y=wk3_16S_bray_NMDS_col2), fill = metaxbrd_palette, colour = metaxbrd_palette, size = 8, shape = c(19,19,19,19)) +
  geom_text(data = wk3_16S_bray_centroids_df, aes(x=wk3_16S_bray_NMDS_col1, y=wk3_16S_bray_NMDS_col2, label = TRTxMETA_col), colour = "white", size = 4, fontface = "bold") +
  scale_colour_manual(values =metaxbrd_palette) +
  scale_fill_manual(values = metaxbrd_palette) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "none",
        panel.border = element_rect(colour= "black", linewidth = 1),
        title = element_blank(),
        axis.ticks = element_line(colour = "black", linewidth = 0.75),
        axis.text = element_text(colour = "black", size = 14),
        axis.title = element_blank())

#stats
#structure
adonis2(wk3_16S_bray.dist ~ BRD, wk3_16S.css.df, nperm = 9999) #NS
adonis2(wk3_16S_bray.dist ~ TxGroup, wk3_16S.css.df, nperm = 9999) #NS
adonis2(wk3_16S_bray.dist ~ TxGroup+BRD, wk3_16S.css.df,nperm=9999) #NS
adonis2(wk3_16S_bray.dist ~ TxGroup*BRD, wk3_16S.css.df,nperm=9999) #NS
adonis2(wk3_16S_bray.dist ~ TRTxMETA, wk3_16S.css.df, nperm=9999) #Sig, p=0.017, R2=0.12
pairwise.adonis2(wk3_16S_bray.dist ~ BRD+TxGroup, wk3_16S.css.df, nperm = 9999,  p.adjust.methods="BH") 
#animals that did not receive metaphylaxis, sick different from healthy P=0.002, R2=0.17; in animals not treated for BRD, Meta different from no meta, P=0.047, R2=0.08
#WHen animals received metaphylaxis, no difference in BRD treatment, P=0.721, R2=0.04; treated animals, No meta and meta close
#distribution
wk3_16S_bray.disper <- betadisper(wk3_16S_bray.dist, wk3_16S.css.df$TRTxMETA)
wk3_16S_bray.permdisp <- permutest(wk3_16S_bray.disper, permutations = 9999, pairwise = F)
wk3_16S_bray.pairwise.permdisp <- permutest(wk3_16S_bray.disper, permutations = 9999,pairwise = T)
wk3_16S_bray.pairwise.permdisp ##animals that did not receive metaphylaxis, sick different dispersion from healthy P=0.0297

##AMR-TE##
#double check read count
sum(taxa_sums(main_amr)==0) #0
sum(sample_sums(main_amr)==0) #0

sum(taxa_sums(lateBRD_amr)==0) #0
sum(sample_sums(lateBRD_amr)==0) #0

sum(taxa_sums(BRD_amr)==0) #0
sum(sample_sums(BRD_amr)==0) #0

sum(taxa_sums(arrival_amr)==0) #0
sum(sample_sums(arrival_amr)==0) #0

sum(taxa_sums(wk3_amr)==0) #0
sum(sample_sums(wk3_amr)==0) #0
##all good

##transform sample counts
main_amr.css <- phyloseq_transform_css(main_amr,log = F)
main_amr.css.df <- as(sample_data(main_amr),"data.frame")

lateBRD_amr.css <- phyloseq_transform_css(lateBRD_amr,log = F)
lateBRD_amr.css.df <- as(sample_data(lateBRD_amr),"data.frame")

BRD_amr.css <- phyloseq_transform_css(BRD_amr,log = F)
BRD_amr.css.df <- as(sample_data(BRD_amr),"data.frame")

arrival_amr.css <- phyloseq_transform_css(arrival_amr, log=F)
arrival_amr.css.df <- as(sample_data(arrival_amr), "data.frame")

wk3_amr.css <- phyloseq_transform_css(wk3_amr, log=F)
wk3_amr.css.df <- as(sample_data(wk3_amr), "data.frame")

##### CALCULATE DISTANCES ####
#brays
main_amr_bray.dist <- vegdist(t(otu_table(main_amr.css)), method = "bray")
lateBRD_amr_bray.dist <- vegdist(t(otu_table(lateBRD_amr.css)), method = "bray")
BRD_amr_bray.dist <- vegdist(t(otu_table(BRD_amr.css)), method = "bray")
arrival_amr_bray.dist <- vegdist(t(otu_table(arrival_amr.css)), method = "bray")
wk3_amr_bray.dist <- vegdist(t(otu_table(wk3_amr.css)), method = "bray")


##ordinate
##main##
main_amr_bray.ord <- ordinate(main_amr.css, method="NMDS", distance = main_amr_bray.dist)
main_amr_bray_plot1 <- ordiplot(main_amr_bray.ord$points)
main_amr_bray_siteslong <- sites.long(main_amr_bray_plot1, main_amr.css.df)
main_amr_bray_centroids <- envfit(main_amr_bray.ord~main_amr.css.df$TRTxMETA)
main_amr_bray_centroids
TRTxMETA_col=c("MT","MN","CT","CN")
main_amr_bray_NMDS_col1 <- c(-0.0087,-0.2254,-0.0765,0.2918)
main_amr_bray_NMDS_col2 <- c(0.0102,-0.0046, 0.1991,-0.1377)
main_amr_bray_centroids_df <- data.frame(TRTxMETA_col,main_amr_bray_NMDS_col1, main_amr_bray_NMDS_col2)

arrival_amr_bray.ord <- ordinate(arrival_amr.css, method="NMDS", distance = arrival_amr_bray.dist)
arrival_amr_bray_plot1 <- ordiplot(arrival_amr_bray.ord$points)
arrival_amr_bray_siteslong <- sites.long(arrival_amr_bray_plot1, arrival_amr.css.df)
arrival_amr_bray_centroids <- envfit(arrival_amr_bray.ord~arrival_amr.css.df$TRTxMETA)
arrival_amr_bray_centroids
arrival_amr_bray_NMDS_col1 <- c(0.3067,-0.1934,-0.1249,0.1902)
arrival_amr_bray_NMDS_col2 <- c(-0.1100,0.0397, 0.0328,-0.0271)
arrival_amr_bray_centroids_df <- data.frame(TRTxMETA_col,arrival_amr_bray_NMDS_col1, arrival_amr_bray_NMDS_col2)

wk3_amr_bray.ord <- ordinate(wk3_amr.css, method="NMDS", distance = wk3_amr_bray.dist)
wk3_amr_bray_plot1 <- ordiplot(wk3_amr_bray.ord$points)
wk3_amr_bray_siteslong <- sites.long(wk3_amr_bray_plot1, wk3_amr.css.df)
wk3_amr_bray_centroids <- envfit(wk3_amr_bray.ord~wk3_amr.css.df$TRTxMETA)
wk3_amr_bray_centroids
wk3_amr_bray_NMDS_col1 <- c(-0.3937,-0.2223, -0.1719, 0.5009)
wk3_amr_bray_NMDS_col2 <- c(0.3803, -0.1785, -0.1344, 0.1097)
wk3_amr_bray_centroids_df <- data.frame(TRTxMETA_col,wk3_amr_bray_NMDS_col1, wk3_amr_bray_NMDS_col2)


##plot
ggplot() + theme_bw() +
  labs(x= "NMDS1", y= "NMDS2", title = "Bray's Distance") +
  geom_vline(xintercept = c(0), color = "grey70", linetype = 2) +
  geom_hline(yintercept = c(0), color = "grey70", linetype = 2) +  
  scale_x_continuous(sec.axis = dup_axis(labels=NULL, name=NULL)) +
  scale_y_continuous(sec.axis = dup_axis(labels=NULL, name=NULL)) +
  scale_shape_manual(values = c(19,19,19,19)) +
  geom_point(data = main_amr_bray_siteslong, aes(x=axis1,y=axis2, colour= TRTxMETA, shape = TRTxMETA, alpha = TRTxMETA, size = TRTxMETA)) +
  scale_alpha_manual(values = c(0.5,0.5,0.5,0.5), guide = "none") +
  scale_size_manual(values = c(4,4,4,4)) +
  stat_ellipse(data = main_amr_bray_siteslong, geom = "polygon", aes(x=axis1,y=axis2, colour= TRTxMETA, fill = TRTxMETA), alpha = c(0.06), lty=2, level = 0.90, linewidth = 1) +
  geom_point(data =main_amr_bray_centroids_df, aes(x=main_amr_bray_NMDS_col1, y=main_amr_bray_NMDS_col2), fill = metaxbrd_palette, colour = metaxbrd_palette, size = 10, shape = c(19,19,19,19)) +
  geom_text(data = main_amr_bray_centroids_df, aes(x=main_amr_bray_NMDS_col1, y=main_amr_bray_NMDS_col2, label = TRTxMETA_col), colour = "white", size = 6, fontface = "bold") +
  scale_colour_manual(values =metaxbrd_palette) +
  scale_fill_manual(values = metaxbrd_palette) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "none",
        panel.border = element_rect(colour= "black", linewidth = 1),
        title = element_blank(),
        axis.ticks = element_line(colour = "black", linewidth = 0.75),
        axis.text = element_text(colour = "black", size = 14),
        axis.title = element_blank())

#stats
adonis2(main_amr_bray.dist ~ BRD+Time, main_amr.css.df, nperm = 9999) # Sig: 0.016
adonis2(main_amr_bray.dist~Time, main_amr.css.df, nperm=9999)
adonis2(main_amr_bray.dist ~ Time, main_amr.css.df, nperm = 9999, strata = main_amr.css.df$TRTxMETA) #NS

adonis2(main_amr_bray.dist~TRTxMETA+Time, main_amr.css.df, nperm = 9999) #Sig: P= 0.017
pairwise.adonis2(main_amr_bray.dist ~ BRD+Time+TxGroup, main_amr.css.df, nperm = 9999,  p.adjust.methods="BH")
pairwise.adonis2(main_amr_bray.dist ~ Time+TRTxMETA, main_amr.css.df, nperm = 9999, , p.adjust.methods="BH") #In NO META calves, treated different from not treated (P=0.0367)
pairwise.adonis2(main_amr_bray.dist ~ Time, main_amr.css.df, nperm = 9999,  p.adjust.methods="BH") #In all groups, community structure was significantly different at arrival compared to week 3 (P=0.001; R2=13.6)


main_amr_bray.disper <- betadisper(main_amr_bray.dist, main_amr.css.df$Time)
main_amr_bray.permdisp <- permutest(main_amr_bray.disper, permutations = 9999,pairwise = F)

##plot-arrival
ggplot() + theme_bw() +
  labs(x= "NMDS1", y= "NMDS2", title = "Bray's Distance") +
  geom_vline(xintercept = c(0), color = "grey70", linetype = 2) +
  geom_hline(yintercept = c(0), color = "grey70", linetype = 2) +  
  scale_x_continuous(sec.axis = dup_axis(labels=NULL, name=NULL)) +
  scale_y_continuous(breaks=c(-1,0,1),sec.axis = dup_axis(labels=NULL, name=NULL)) +
  scale_shape_manual(values = c(19,19,19,19)) +
  geom_point(data = arrival_amr_bray_siteslong, aes(x=axis1,y=axis2, colour= TRTxMETA, shape = TRTxMETA, alpha = TRTxMETA, size = TRTxMETA)) +
  scale_alpha_manual(values = c(0.7,0.7,0.7,0.7), guide = "none") +
  scale_size_manual(values = c(4,4,4,4)) +
  stat_ellipse(data = arrival_amr_bray_siteslong, geom = "polygon", aes(x=axis1,y=axis2, colour= TRTxMETA, fill = TRTxMETA), alpha = c(0.06), lty=2, level = 0.95, linewidth = 1) +
  geom_point(data =arrival_amr_bray_centroids_df, aes(x=arrival_amr_bray_NMDS_col1, y=arrival_amr_bray_NMDS_col2), fill = metaxbrd_palette, colour = metaxbrd_palette, size = 8, shape = c(19,19,19,19)) +
  geom_text(data = arrival_amr_bray_centroids_df, aes(x=arrival_amr_bray_NMDS_col1, y=arrival_amr_bray_NMDS_col2, label = TRTxMETA_col), colour = "white", size = 4, fontface = "bold") +
  scale_colour_manual(values =metaxbrd_palette) +
  scale_fill_manual(values = metaxbrd_palette) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "none",
        panel.border = element_rect(colour= "black", linewidth = 1),
        title = element_blank(),
        axis.ticks = element_line(colour = "black", linewidth = 0.75),
        axis.text = element_text(colour = "black", size = 14),
        axis.title = element_blank())

#stats
#structure
adonis2(arrival_amr_bray.dist ~ BRD, arrival_amr.css.df, nperm = 9999) #NS
adonis2(arrival_amr_bray.dist ~ TxGroup, arrival_amr.css.df, nperm = 9999) #NS
adonis2(arrival_amr_bray.dist ~ TxGroup+BRD, arrival_amr.css.df,nperm=9999) #NS
adonis2(arrival_amr_bray.dist ~ TRTxMETA, arrival_amr.css.df, nperm=9999) #NS, P=0.555, R2=0.08
pairwise.adonis2(arrival_amr_bray.dist ~ TRTxMETA, arrival_amr.css.df, nperm = 9999,  p.adjust.methods="BH") #NS

#distribution
arrival_amr_bray.disper <- betadisper(arrival_amr_bray.dist, arrival_amr.css.df$TRTxMETA)
arrival_amr_bray.pairwise.permdisp <- permutest(arrival_amr_bray.disper, permutations = 9999,pairwise = T)
arrival_amr_bray.pairwise.permdisp ##NS, P=0.225

##plot-wk3
ggplot() + theme_bw() +
  labs(x= "NMDS1", y= "NMDS2", title = "Bray's Distance") +
  geom_vline(xintercept = c(0), color = "grey70", linetype = 2) +
  geom_hline(yintercept = c(0), color = "grey70", linetype = 2) +  
  scale_x_continuous(sec.axis = dup_axis(labels=NULL, name=NULL)) +
  scale_y_continuous(sec.axis = dup_axis(labels=NULL, name=NULL)) +
  scale_shape_manual(values = c(19,19,19,19)) +
  geom_point(data = wk3_amr_bray_siteslong, aes(x=axis1,y=axis2, colour= TRTxMETA, shape = TRTxMETA, alpha = TRTxMETA, size = TRTxMETA)) +
  scale_alpha_manual(values = c(0.7,0.7,0.7,0.7), guide = "none") +
  scale_size_manual(values = c(4,4,4,4)) +
  stat_ellipse(data = wk3_amr_bray_siteslong, geom = "polygon", aes(x=axis1,y=axis2, colour= TRTxMETA, fill = TRTxMETA), alpha = c(0.06), lty=2, level = 0.95, linewidth = 1) +
  geom_point(data =wk3_amr_bray_centroids_df, aes(x=wk3_amr_bray_NMDS_col1, y=wk3_amr_bray_NMDS_col2), fill = metaxbrd_palette, colour = metaxbrd_palette, size = 8, shape = c(19,19,19,19)) +
  geom_text(data = wk3_amr_bray_centroids_df, aes(x=wk3_amr_bray_NMDS_col1, y=wk3_amr_bray_NMDS_col2, label = TRTxMETA_col), colour = "white", size = 4, fontface = "bold") +
  scale_colour_manual(values =metaxbrd_palette) +
  scale_fill_manual(values = metaxbrd_palette) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "none",
        panel.border = element_rect(colour= "black", linewidth = 1),
        title = element_blank(),
        axis.ticks = element_line(colour = "black", linewidth = 0.75),
        axis.text = element_text(colour = "black", size = 14),
        axis.title = element_blank())

#stats
#structure
adonis2(wk3_amr_bray.dist ~ BRD, wk3_amr.css.df, nperm = 9999) #NS
adonis2(wk3_amr_bray.dist ~ TxGroup, wk3_amr.css.df, nperm = 9999) #Sig, P=0.002, R2=0.098
adonis2(wk3_amr_bray.dist ~ TxGroup+BRD, wk3_amr.css.df,nperm=9999) #TxGroup sig, P=0.002, R2=0.098; BRD, NS, P=0.058, R2=0.049
adonis2(wk3_amr_bray.dist ~ TxGroup*BRD, wk3_amr.css.df,nperm=9999) #TxGroup sig, P=0.002, R2=0.098; BRD, NS, P=0.053, R2=0.049; TRTxMETA, Sig, P=0.021, R2=0.064
adonis2(wk3_amr_bray.dist ~ TRTxMETA, wk3_amr.css.df, nperm=9999) #Sig, p=0.001, R2=0.21
pairwise.adonis2(wk3_amr_bray.dist ~ TRTxMETA, wk3_amr.css.df, nperm = 9999,  p.adjust.methods="BH") 
#animals that did not receive metaphylaxis, sick different from healthy P=0.012, R2=0.14; in animals not treated for BRD, Meta different from no meta, P=0.001, R2=0.24
#WHen animals received metaphylaxis, no difference in BRD treatment, P=0.134, R2=0.0989; treated animals, no difference in META P=0.283, R2=0.095
#distribution
wk3_amr_bray.disper <- betadisper(wk3_amr_bray.dist, wk3_amr.css.df$TRTxMETA)
wk3_amr_bray.pairwise.permdisp <- permutest(wk3_amr_bray.disper, permutations = 9999,pairwise = T)
wk3_amr_bray.pairwise.permdisp ##animals that did not receive metaphylaxis, sick different dispersion from healthy P=0.0189; animals not treated: diffrence in metaphylaxis P=0.005

##########################
####Relative Abundance####
##########################
##16S##
##double check
any(sample_sums(main_16S.css)==0)
any(taxa_sums(main_16S.css)==0)
any(sample_sums(BRD_16S.css)==0)
any(taxa_sums(BRD_16S.css)==0)
any(sample_sums(lateBRD_16S.css)==0)
any(taxa_sums(lateBRD_16S.css)==0)
any(sample_sums(arrival_16S.css)==0)
any(taxa_sums(arrival_16S.css)==0)
any(sample_sums(wk3_16S.css)==0)
any(taxa_sums(wk3_16S.css)==0)

#dendrogram
sample_data(main_16S.css)$TRTxMETA <- factor(sample_data(main_16S.css)$TRTxMETA, levels = c("META_YES","META_NO","NO META_YES","NO META_NO"))
main_16S_bray.hclust <- hclust(main_16S_bray.dist, method = "ward.D2")
main_16S_bray.dendro <- as.dendrogram(main_16S_bray.hclust)
main_16S_bray.dendro.data <- dendro_data(main_16S_bray.dendro, type = "rectangle")
main_16S_bray.metadata_for_dendro <- as_tibble(main_16S.css@sam_data)
main_16S_bray.dendro.data$labels <- main_16S_bray.dendro.data$labels %>%
  left_join(main_16S_bray.metadata_for_dendro, by = c("label" = "sample.id"))

main_16S_dendro_bray <- ggplot(main_16S_bray.dendro.data$segments) +
  theme_minimal() +
  labs(y= "Ward's Distance") +
  geom_segment(aes(x=x,y=y,xend=xend,yend=yend)) +
  geom_point(data = main_16S_bray.dendro.data$labels, 
             aes(x=x,y=y, colour = TRTxMETA, fill= TRTxMETA, shape = Time),
             size =2, stroke =1, position = position_nudge(y=-0.1)) +
  #geom_text(data = main_16S_bray.dendro.data$labels, aes(x=x, y=y, label=Pool), position = position_nudge(y=-0.3),size=5, angle=90)+
  #scale_y_continuous(limits = c(-.25,1.27)) +
  scale_x_discrete(expand =  c(0.02,0,0.02,0)) +
  scale_fill_manual(values = metaxbrd_palette) +
  scale_shape_manual(values=c(17,19))+
  scale_colour_manual(values = metaxbrd_palette) +
  theme(legend.position = "top",
        panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank(),
        panel.grid.major.y = element_blank(),
        panel.grid.minor.y = element_blank(),
        axis.line.y = element_line(linewidth = 0.7, colour = "black"),
        axis.ticks.y = element_line(linewidth = 0.75, colour = "black"),
        axis.title.y = element_blank(),
        axis.text.y = element_blank(),
        axis.title.x = element_blank(),
        legend.title = element_text(size=10),
        legend.text = element_text(size = 8),
        axis.text.x = element_blank())

main_16S_bray_dendro_sample_order <- main_16S_bray.dendro.data$labels$ID

##calculate ra
main_16S.ra <- transform_sample_counts(main_16S.css, function(x) {x/sum(x)} * 100)
BRD_16S.ra <- transform_sample_counts(BRD_16S.css, function(x) {x/sum(x)} * 100)
lateBRD_16S.ra <- transform_sample_counts(lateBRD_16S.css, function(x) {x/sum(x)} * 100)
arrival_16S.ra <- transform_sample_counts(arrival_16S.css, function(x) {x/sum(x)} * 100)
wk3_16S.ra <- transform_sample_counts(wk3_16S.css, function(x) {x/sum(x)} * 100)

#Phylum
main_16S_Phylum <- tax_glom(main_16S.ra, taxrank = "Phylum", NArm = F) #54 phyla and 77 samples 
BRD_16S_Phylum <- tax_glom(BRD_16S.ra, taxrank = "Phylum", NArm = F) #51 phyla and 33 samples
lateBRD_16S_Phylum <- tax_glom(lateBRD_16S.ra, taxrank = "Phylum", NArm = F) #36 phyla and 4 samples
arrival_16S_Phylum <- tax_glom(arrival_16S.ra, taxrank = "Phylum", NArm = F) #48 phyla and 38 samples
wk3_16S_Phylum <- tax_glom(wk3_16S.ra, taxrank = "Phylum", NArm = F) #51 phyla and 39 samples

#melt for plotting
main_16S_Phylum_melt <- psmelt(main_16S_Phylum)
BRD_16S_Phylum_melt <- psmelt(BRD_16S_Phylum)
lateBRD_16S_Phylum_melt <- psmelt(lateBRD_16S_Phylum)
arrival_16S_Phylum_melt <- psmelt(arrival_16S_Phylum)
wk3_16S_Phylum_melt <- psmelt(wk3_16S_Phylum)

main_Phylum_palette <- distinctColorPalette(k=54)

#[1] "#A9BDEA" "#E435DC" "#D13D6E" "#8AEF78" "#E4C0CD" "#E73F3E" "#926297" "#67B132" "#F241AF" "#5E7AE1" "#89D2E4" "#D7F1BC" "#6595DB" "#B4EF45" "#5583A2" "#EAC0E7" "#5BE390" "#BBCAA7" "#BB38F0"
#[20] "#AE83DB" "#B5A5EC" "#BD4EDF" "#7654E2" "#E59599" "#9FDF9A" "#A6B0AC" "#D3A677" "#53BCE7" "#9AE5CD" "#AA635A" "#60EB3F" "#E5793E" "#E9DB95" "#5DE5BC" "#CDD4EC" "#689A7D" "#772CF0" "#59E7E5"
#[39] "#DEB84C" "#E572A1" "#EE90E8" "#C946A6" "#EE68E3" "#A271E8" "#D6ED7A" "#E0DD41" "#DF99CE" "#E8E2E0" "#E1B29E" "#EDE4C2" "#BFEBE4" "#A390AB" "#ACBF67" "#893CA0"

ggplot(main_16S_Phylum_melt, aes(x=ID , y= Abundance, fill= Phylum)) +
  theme_minimal() +
  labs(y= "Relative Abundance (%)") +
  geom_bar(stat = "identity", colour = "black") +
  scale_fill_manual(values = main_Phylum_palette) +
  theme(#legend.position = "none",
    panel.grid.major.y = element_blank(),
    panel.grid.minor.y = element_blank(),
    panel.grid.major.x = element_blank(),
    axis.line.y = element_line(linewidth = 0.7, colour = "black"),
    axis.ticks.y = element_line(colour = "black", linewidth = 0.75),
    axis.title.y = element_text(size = 24),
    axis.text.y = element_text(size = 14, colour = "black"),
    axis.title.x = element_blank(),
    axis.text.x = element_text(angle = 90))

#Top10Phyla
main_16S_Phylum_top10 <- merge_less_than_top(main_16S_Phylum, top=10)
main_16S_Phylum_top10_melt <- psmelt(main_16S_Phylum_top10)

length(unique(main_16S_Phylum_top10_melt$Phylum))
#[1] "Firmicutes"              "Proteobacteria"          "Actinobacteriota"        "Bacteroidota"            "unclassified Bacteria"   "unclassified Unassigned" "Verrucomicrobiota"      
#[8] "Fusobacteriota"          "zzzOther"                "Chloroflexi"             "Patescibacteria"

top10_palette <- distinctColorPalette(k=11)

top10_phyla_plot<- ggplot(main_16S_Phylum_top10_melt, aes(x=ID , y= Abundance, fill= Phylum)) +
  theme_minimal() +
  labs(y= "Relative Abundance (%)") +
  geom_bar(stat = "identity", colour = "black") +
  scale_fill_manual(values = top10_palette) +
  scale_x_discrete(limits=main_16S_bray_dendro_sample_order,expand = c(0.03,0,0.03,0))+
  theme(legend.position = "bottom",
        panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank(),
        panel.grid.major.y = element_blank(),
        panel.grid.minor.y = element_blank(),
        axis.line.y = element_line(linewidth = 0.7, colour = "black"),
        axis.ticks.y = element_line(linewidth = 0.75, colour = "black"),
        axis.title.y = element_text(size = 10),
        axis.text.y = element_text(size = 6, colour = "black"),
        axis.title.x = element_blank(),
        legend.title = element_text(size=10),
        legend.text = element_text(size = 8),
        axis.text.x = element_text(angle = 90))

#Stats and plots, RA top 10 Phyla
ggplot(main_16S_Phylum_top10_melt, aes(x= Phylum, y= Abundance, fill= TRTxMETA, color=TRTxMETA, alpha=TRTxMETA)) +
  labs(y= "Relative Abundance (%)", title = "Top 10 Phyla", color="Metaphylaxis x BRD status", fill="Metaphylaxis x BRD status", alpha="Metaphylaxis x BRD status") +
  geom_errorbar(data = main_16S_Phylum_top10_melt, aes(x= Phylum, y= Abundance, color=TRTxMETA), stat = "summary", width = 0.55, position = position_dodge(0.9))+
  geom_bar(stat = "summary", position = "dodge") +
  scale_fill_manual(values =metaxbrd_palette) +
  scale_alpha_manual(values=c(0.7,0.7,0.7,0.7))+
  scale_color_manual(values=metaxbrd_palette)+
  facet_wrap(~Time,scales = "free_x")+
  theme_bw()+
  theme(legend.position = "right",
        panel.grid.major.y = element_blank(),
        panel.grid.minor.y = element_blank(),
        panel.grid.major.x = element_blank(),
        title = element_blank(),
        axis.line.y = element_line(size = 0.7, colour = "black"),
        axis.ticks.y = element_line(colour = "black", size = 0.75),
        axis.title.y = element_text(size = 10),
        axis.text.y = element_text(size = 8, colour = "black"),
        axis.title.x = element_blank(),
        legend.title = element_text(size=10),
        legend.text = element_text(size = 8),
        axis.text.x = element_text(angle=45, vjust = 1, size=8, hjust =1))

ggplot(main_16S_Phylum_top10_melt, aes(x= Phylum, y= Abundance, fill= BRD, color=BRD, alpha=BRD)) +
  labs(y= "Relative Abundance (%)", title = "Top 10 Phyla", color="BRD", fill="BRD", alpha="BRD") +
  geom_errorbar(data = main_16S_Phylum_top10_melt, aes(x= Phylum, y= Abundance, color=BRD), stat = "summary", width = 0.55, position = position_dodge(0.9))+
  geom_bar(stat = "summary", position = "dodge") +
  scale_fill_manual(values =brd_palette) +
  scale_alpha_manual(values=c(0.7,0.7,0.7,0.7))+
  scale_color_manual(values=brd_palette)+
  facet_wrap(~Time,scales = "free_x")+
  theme_bw()+
  theme(legend.position = "right",
        panel.grid.major.y = element_blank(),
        panel.grid.minor.y = element_blank(),
        panel.grid.major.x = element_blank(),
        title = element_blank(),
        axis.line.y = element_line(size = 0.7, colour = "black"),
        axis.ticks.y = element_line(colour = "black", size = 0.75),
        axis.title.y = element_text(size = 10),
        axis.text.y = element_text(size = 8, colour = "black"),
        axis.title.x = element_blank(),
        legend.title = element_text(size=10),
        legend.text = element_text(size = 8),
        axis.text.x = element_text(angle=45, vjust = 1, size=8, hjust =1))

##Stats
#[1] "Firmicutes"              "Proteobacteria"          "Actinobacteriota"        "Bacteroidota"            "unclassified Bacteria"   "unclassified Unassigned" "Verrucomicrobiota"      
#[8] "Fusobacteriota"          "zzzOther"                "Chloroflexi"             "Patescibacteria"

#Firmicutes
main_16S_Phylum_Firmicutes <- subset(main_16S_Phylum_top10_melt, Phylum=="Firmicutes")
main_16S_Phylum_Firmicutes %>%
  group_by(Time)%>%
  kruskal_test(Abundance~TRTxMETA) #In week 3, difference in TRTxMETA groups

main_16S_Phylum_Firmicutes %>%
  group_by(Time,BRD)%>%
  wilcox_test(Abundance~TxGroup) #Effect in not treated group of metaphylaxis

main_16S_Phylum_Firmicutes %>%
  group_by(Time,TxGroup)%>%
  wilcox_test(Abundance~BRD)

main_16S_Phylum_Firmicutes %>%
  group_by(Time)%>%
  dunn_test(Abundance~TRTxMETA, p.adjust.method = "BH") #At week 3, in No meta group, higher relative abundance of Firmicutes (Mycoplasma) in treated animals compared healthy; 
#higher in meta healthy compared to no meta sick as well

main_16S_Phylum_Firmicutes %>%
  group_by(TRTxMETA)%>%
  wilcox_test(Abundance~Time, p.adjust.method = "BH") #in all groups that received an antimicrobial, increase in Firmicutes at week 3 compared to arrival

#Proteobacteria
main_16S_Phylum_Proteobacteria <- subset(main_16S_Phylum_top10_melt, Phylum=="Proteobacteria")
main_16S_Phylum_Proteobacteria %>%
  group_by(Time)%>%
  kruskal_test(Abundance~TRTxMETA) #Difference at arrival and week 3

main_16S_Phylum_Proteobacteria %>%
  group_by(Time)%>%
  dunn_test(Abundance~TRTxMETA, p.adjust.method = "BH") 
#Arrival: Difference in treated animals in. no meta group (higher in not treated)
#WK3: Difference in META_YES and NO META_NO, META_NO and NO META_YES;Higher RA of Proteobacteria in animals not treated for BRD (P=0.000069)

main_16S_Phylum_Proteobacteria %>%
  group_by(TRTxMETA)%>%
  wilcox_test(Abundance~Time, p.adjust.method = "BH") #In meta NO and NO META Yes (received middle amount of antimicrobials); decrease in RA of Proteobactera

#Firmicutes
rl_phylum_filt_Firmicutes <- subset(rl_phylum_filt_melt, Phylum=="Firmicutes")
kruskal_test(rl_phylum_filt_Firmicutes,Abundance~Number.in.Pool) #NS, P=0.676

#Proteobacteria
rl_phylum_filt_Proteobacteria <- subset(rl_phylum_filt_melt, Phylum=="Proteobacteria")
kruskal_test(rl_phylum_filt_Proteobacteria,Abundance~Number.in.Pool) #NS, P=0.755

#unclassified Bacteria
rl_phylum_filt_unclassified<- subset(rl_phylum_filt_melt, Phylum=="unclassified Bacteria")
kruskal_test(rl_phylum_filt_unclassified,Abundance~Number.in.Pool) #NS, P=0.021


#Class
main_16S_Class <- tax_glom(main_16S.ra, taxrank = "Class", NArm = F) #152 classes and 77 samples 
BRD_16S_Class <- tax_glom(BRD_16S.ra, taxrank = "Class", NArm = F) #141 classes and 33 samples
lateBRD_16S_Class <- tax_glom(lateBRD_16S.ra, taxrank = "Class", NArm = F) #89 classes and 4 samples
arrival_16S_Class <- tax_glom(arrival_16S.ra, taxrank = "Class", NArm = F) #118 classes and 38 samples
wk3_16S_Class <- tax_glom(wk3_16S.ra, taxrank = "Class", NArm = F) #145 classes and 39 samples

#Order-run later, less important than family
#main_16S_Order <- tax_glom(main_16S.ra, taxrank = "Order", NArm = F) #54 orders and 77 samples 
#BRD_16S_Order <- tax_glom(BRD_16S.ra, taxrank = "Order", NArm = F) #51 orders and 33 samples
#lateBRD_16S_Order <- tax_glom(lateBRD_16S.ra, taxrank = "Order", NArm = F) #36 orders and 4 samples
#arrival_16S_Order <- tax_glom(arrival_16S.ra, taxrank = "Order", NArm = F) #48 orders and 38 samples
#wk3_16S_Order <- tax_glom(wk3_16S.ra, taxrank = "Order", NArm = F) #51 orders and 39 samples

#Family
main_16S_Family <- tax_glom(main_16S.ra, taxrank = "Family", NArm = F) #712 families and 77 samples 
BRD_16S_Family <- tax_glom(BRD_16S.ra, taxrank = "Family", NArm = F) #632 families and 33 samples
lateBRD_16S_Family <- tax_glom(lateBRD_16S.ra, taxrank = "Family", NArm = F) #362 families and 4 samples
arrival_16S_Family <- tax_glom(arrival_16S.ra, taxrank = "Family", NArm = F) #567 families and 38 samples
wk3_16S_Family <- tax_glom(wk3_16S.ra, taxrank = "Family", NArm = F) #660 families and 39 samples

#Filter family at 0.1 % RA
main_16S_Family_filt_0.1 <- merge_low_abundance(main_16S_Family, threshold = 0.1) #36 phyla (35 over 0.1 %)
BRD_16S_Family_filt_0.1 <- merge_low_abundance(BRD_16S_Family, threshold = 0.1) #32 phyla (31 over 0.1 %)
lateBRD_16S_Family_filt_0.1 <- merge_low_abundance(lateBRD_16S_Family, threshold = 0.1) #24 phyla (23 over 0.1 %)
arrival_16S_Family_filt_0.1 <- merge_low_abundance(arrival_16S_Family, threshold = 0.1) #37 phyla (36 over 0.1 %)
wk3_16S_Family_filt_0.1 <- merge_low_abundance(wk3_16S_Family, threshold = 0.1) #31 phyla (30 over 0.1 %)

#Top 10 families
main_16S_Family_top10 <- merge_less_than_top(main_16S_Family, top=10)
main_16S_Family_top10_melt <- psmelt(main_16S_Family_top10)

#melt for plotting
main_16S_Family_filt0.1_melt <- psmelt(main_16S_Family_filt_0.1)
BRD_16S_Family_filt0.1_melt <- psmelt(BRD_16S_Family_filt_0.1)
lateBRD_16S_Family_filt0.1_melt <- psmelt(lateBRD_16S_Family_filt_0.1)
arrival_16S_Family_filt0.1_melt <- psmelt(arrival_16S_Family_filt_0.1)
wk3_16S_Family_filt0.1_melt <- psmelt(wk3_16S_Family_filt_0.1)

main_16S_Family_filt0.1_palette <- c("#62C7E0","#B6D4E8","#5383D6","#5DE9DD","#9C678B","#DDD27E","#E797C9","#51E495","#E34CC6","#CFB2AC",
                                     "#B0ABD2","#7DD7A2","#85B19F","#A781E0","#E2E4DB","#EAC9E5","#BADB69","#5F7A99","#8E40A1","#E4D644",
                                     "#E7603B","#E9D1A9","#DC8D8D","#B5A3E9","#8868E8","#809654","#B1EEE1","#CFEAB3","#90EC82","#5EE243",
                                     "#E98BE3","#B03BE9","#70B2E6","#B2EF42","#D49764","lightgray")

sort(unique(main_16S_Family_filt0.1_melt$Family))

family_filt0.1_order <- c( "Actinomycetaceae","Bacteroidaceae","Chitinophagaceae","Chlamydiaceae","Christensenellaceae",
                           "Comamonadaceae","Corynebacteriaceae","Entomoplasmataceae","Family_XI","Fusobacteriaceae",
                           "Geodermatophilaceae","Intrasporangiaceae","Lachnospiraceae","Microbacteriaceae","Micrococcaceae",
                           "Moraxellaceae","Mycoplasmataceae","Neisseriaceae","Nocardioidaceae","Oscillospiraceae",
                           "Oxalobacteraceae","Pasteurellaceae","Prevotellaceae","Pseudonocardiaceae","Rikenellaceae",
                           "Ruminococcaceae","Sphingomonadaceae","Staphylococcaceae","Streptococcaceae","Streptomycetaceae",
                           "UCG-010","Weeksellaceae","unclassified Unassigned","unclassified Bacteria","unclassified Lactobacillales",
                           "zzzOther ")

family_filt0.1_labels <- c( "Actinomycetaceae","Bacteroidaceae","Chitinophagaceae","Chlamydiaceae","Christensenellaceae",
                            "Comamonadaceae","Corynebacteriaceae","Entomoplasmataceae","Family_XI","Fusobacteriaceae",
                            "Geodermatophilaceae","Intrasporangiaceae","Lachnospiraceae","Microbacteriaceae","Micrococcaceae",
                            "Moraxellaceae","Mycoplasmataceae","Neisseriaceae","Nocardioidaceae","Oscillospiraceae",
                            "Oxalobacteraceae","Pasteurellaceae","Prevotellaceae","Pseudonocardiaceae","Rikenellaceae",
                            "Ruminococcaceae","Sphingomonadaceae","Staphylococcaceae","Streptococcaceae","Streptomycetaceae",
                            "UCG-010","Weeksellaceae","unclassified Unassigned","unclassified Bacteria","unclassified Lactobacillales",
                            "Families < 0.1 %")

##Plot
top10_Family_palette <- distinctColorPalette(k=11)

#family plot start
ggplot(main_16S_Family_filt0.1_melt, aes(x=ID , y= Abundance, fill= Family)) +
  theme_minimal() +
  labs(y= "Relative Abundance (%)") +
  geom_bar(stat = "identity", colour = "black") +
  scale_fill_manual(values = main_16S_Family_filt0.1_palette) +
  theme(#legend.position = "none",
    panel.grid.major.y = element_blank(),
    panel.grid.minor.y = element_blank(),
    panel.grid.major.x = element_blank(),
    axis.line.y = element_line(linewidth = 0.7, colour = "black"),
    axis.ticks.y = element_line(colour = "black", linewidth = 0.75),
    axis.title.y = element_text(size = 24),
    axis.text.y = element_text(size = 14, colour = "black"),
    axis.title.x = element_blank(),
    axis.text.x = element_text(angle = 90)
  )


main_family_plot_dendroorder <- ggplot(main_16S_Family_filt0.1_melt, aes(x=ID , y= Abundance, fill= Family)) +
  theme_minimal() +
  labs(y= "Relative Abundance (%)") +
  geom_bar(stat = "identity", colour = "black") +
  scale_fill_manual(values = main_16S_Family_filt0.1_palette, guide=guide_legend(nrow=9), limits=family_filt0.1_order) +
  scale_x_discrete(limits=main_16S_bray_dendro_sample_order, expand =  c(0.02,0,0.02,0))+
  theme(legend.position = "bottom",
        panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank(),
        panel.grid.major.y = element_blank(),
        panel.grid.minor.y = element_blank(),
        axis.line.y = element_line(linewidth = 0.7, colour = "black"),
        axis.ticks.y = element_line(linewidth = 0.75, colour = "black"),
        axis.title.y = element_blank(),
        axis.text.y = element_blank(),
        axis.title.x = element_blank(),
        legend.title = element_text(size=10,face = "bold"),
        legend.text = element_text(size = 8, face = "bold"),
        axis.text.x = element_blank())

family_16S_dendro_plot <- ggarrange(main_16S_dendro_bray, main_family_plot_dendroorder, nrow = 2, heights = c(1,2))
ggsave("familyRA_plot.tif",plot=family_16S_dendro_plot, device = "tiff", 
       path = "~/Documents/Research/Projects/USDA_NIFA_AMR/Sequencing/CombinedTE16S/MSUSDA_Sequencing_AMR-16S/Figures", units = "mm", width = 180, dpi = 600, height = 200)

ggarrange(main_16S_dendro_bray, top10_phyla_plot, nrow=2)

unique(main_16S_Family_top10_melt$Family)


main_16S_family_abund_plot <- ggplot(main_16S_Family_top10_melt, aes(x= Family, y= Abundance, fill= TRTxMETA, color=TRTxMETA)) +
  labs(y= "Relative Abundance (%)", title = "Top 10 Families", fill="TxGroup",color="TxGroup") +
  geom_errorbar(data = main_16S_Family_top10_melt, aes(x= Family, y= Abundance), stat="summary", width = 0.55, position = position_dodge(0.9), color="black")+
  geom_bar(stat = "summary", position = "dodge") +
  scale_fill_manual(values =metaxbrd_palette, label=c("META-BRD","META-NO BRD","NO META-BRD","NO META-NO BRD")) +
  scale_color_manual(values=c("black","black","black","black"),label=c("META-BRD","META-NO BRD","NO META-BRD","NO META-NO BRD"))+
  scale_x_discrete(limits=c("Mycoplasmataceae","Moraxellaceae","Pasteurellaceae","Microbacteriaceae","Chitinophagaceae"))+
  scale_y_continuous(limits=c(0,100))+
  facet_wrap(~Time,scales = "free_x")+
  theme_minimal()+
  theme(legend.position = "none",
        strip.text=element_blank(),
        panel.grid.major.y = element_blank(),
        panel.grid.minor.y = element_blank(),
        panel.grid.major.x = element_blank(),
        panel.spacing = unit(5, "mm"),
        title = element_blank(),
        axis.line.y = element_line(size = 0.5, colour = "black"),
        axis.ticks.y = element_line(colour = "black", size = 0.75),
        axis.title.y = element_blank(),
        axis.text.y = element_blank(),
        axis.title.x = element_blank(),
        legend.title = element_text(size=12, face="bold"),
        legend.text = element_text(size = 12),
        axis.text.x = element_blank())

ggsave("16S_relabund_plot_majorfamilies.tif", plot = main_16S_family_abund_plot, device = "tiff", path="Figures",
       units = "mm", width = 170, height=90, dpi = 600)

unique(main_16S_Family_top10_melt$Family)
#[1] "Mycoplasmataceae"        "Pasteurellaceae"         "Moraxellaceae"           "Microbacteriaceae"       "zzzOther"                "Chitinophagaceae"        "Lachnospiraceae"        
#[8] "unclassified Bacteria"   "Oscillospiraceae"        "Streptococcaceae"        "unclassified Unassigned"



#all
main_16S_family_kw_stats <- main_16S_Family_top10_melt %>%
  group_by(Time,Family) %>%
  kruskal_test(Abundance~TRTxMETA)
main_16S_family_abund <- main_16S_Family_top10_melt %>%
  group_by(Family,Time,TRTxMETA) %>%
  reframe(RA=mean(Abundance),SD=sd(Abundance))
main_16S_family_abund_grouped <- main_16S_Family_top10_melt %>%
  group_by(Family,Time,TRTxMETA) %>%
  reframe(RA=mean(Abundance),SD=sd(Abundance))
main_16S_family_dunn_stats <- main_16S_Family_top10_melt %>%
  group_by(Time,Family) %>%
  dunn_test(Abundance~TRTxMETA, p.adjust.method = "BH")
write.csv(main_16S_family_kw_stats, "16S_Family_kw_stats.csv")
write.csv(main_16S_family_dunn_stats, "16S_Family_dunn_stats.csv")
write.csv(main_16S_family_abund, "16S_Family_abundancedata.csv")
write.csv(main_16S_family_abund_grouped, "16S_Family_abundancedata_grouped.csv")

#Time
main_16S_family_wil_stats <-main_16S_Family_top10_melt %>%
  group_by(TRTxMETA,Family) %>%
  wilcox_test(Abundance~Time, paired = T)

write.csv(main_16S_family_wil_stats,"16S_Family_wil_stats.csv")

#Mycoplasmataceae
main_16S_Family_Mycoplasmataceae <- subset(main_16S_Family_top10_melt, Family=="Mycoplasmataceae")

main_16S_Family_Mycoplasmataceae %>%
  group_by(Time)%>%
  kruskal_test(Abundance~TRTxMETA) #In week 3, difference in TRTxMETA groups

main_16S_Family_Mycoplasmataceae %>%
  group_by(Time)%>%
  dunn_test(Abundance~TRTxMETA, p.adjust.method = "BH") #On week3, in animals that did not recieve metaphylaxis higher relative abundance of Mycoplasmataceae in sick vs healthy

main_16S_Family_Mycoplasmataceae %>%
  group_by(TRTxMETA)%>%
  wilcox_test(Abundance~Time) #In all groups, increase in RA of Mycoplasmataceae

#Pasteurellaceae
main_16S_Family_Pasteurellaceae <- subset(main_16S_Family_top10_melt, Family=="Pasteurellaceae")
main_16S_Family_Pasteurellaceae %>%
  group_by(Time)%>%
  kruskal_test(Abundance~TRTxMETA) #In week 3, difference in TRTxMETA groups

main_16S_Family_Pasteurellaceae %>%
  group_by(Time)%>%
  dunn_test(Abundance~TRTxMETA, p.adjust.method = "BH") #On week3, in animals that did not recieve metaphylaxis lower relative abundance of Pasteurellaceae in sick vs healthy

main_16S_Family_Pasteurellaceae %>%
  group_by(TRTxMETA)%>%
  wilcox_test(Abundance~Time) #In animals that did not receive metaphylaxis but ended up being treateed for respiratory disease, decrease in Pasteurellaceae at WK3 compared to arrival

#Moraxellaceae
main_16S_Family_Moraxellaceae <- subset(main_16S_Family_top10_melt, Family=="Moraxellaceae")
main_16S_Family_Moraxellaceae %>%
  group_by(Time)%>%
  kruskal_test(Abundance~TRTxMETA) #In week 3, difference in TRTxMETA groups

main_16S_Family_Moraxellaceae %>%
  group_by(Time)%>%
  dunn_test(Abundance~TRTxMETA, p.adjust.method = "BH") 
#On week3, in animals that did not recieve metaphylaxis lower relative abundance of Moraxellaceae in sick vs healthy
#and in animals that were not treated for respiratory disease, higher relative abundance in no meta than meta; also higher in no meta no treat than meta treat

main_16S_Family_Moraxellaceae %>%
  group_by(TRTxMETA)%>%
  wilcox_test(Abundance~Time) #In all groups, besides no meta no treat, higher at arrival than 3 weeks later

#Microbacteriaceae
main_16S_Family_Microbacteriaceae <- subset(main_16S_Family_top10_melt, Family=="Microbacteriaceae")
main_16S_Family_Microbacteriaceae %>%
  group_by(Time)%>%
  kruskal_test(Abundance~TRTxMETA) #At arrival and In week 3, difference in TRTxMETA groups

main_16S_Family_Microbacteriaceae %>%
  group_by(Time)%>%
  wilcox_test(Abundance~BRD) #At arrival no difference due between brd and healthy

main_16S_Family_Microbacteriaceae %>%
  group_by(Time)%>%
  dunn_test(Abundance~TRTxMETA, p.adjust.method = "BH") #On week3, in animals that did not recieve metaphylaxis lower relative abundance of Microbacteriaceae in sick vs healthy

main_16S_Family_Microbacteriaceae %>%
  group_by(TRTxMETA)%>%
  wilcox_test(Abundance~Time) #In animals that did not receive metaphylaxis but ended up being treateed for respiratory disease, decrease in Microbacteriaceae at WK3 compared to arrival

##TE##
##double check
any(sample_sums(main_amr.css)==0)
any(taxa_sums(main_amr.css)==0)
any(sample_sums(BRD_amr.css)==0)
any(taxa_sums(BRD_amr.css)==0)
any(sample_sums(lateBRD_amr.css)==0)
any(taxa_sums(lateBRD_amr.css)==0)
any(sample_sums(arrival_amr.css)==0)
any(taxa_sums(arrival_amr.css)==0)
any(sample_sums(wk3_amr.css)==0)
any(taxa_sums(wk3_amr.css)==0)

##calculate ra
main_amr.ra <- transform_sample_counts(main_amr.css, function(x) {x/sum(x)} * 100)
BRD_amr.ra <- transform_sample_counts(BRD_amr.css, function(x) {x/sum(x)} * 100)
lateBRD_amr.ra <- transform_sample_counts(lateBRD_amr.css, function(x) {x/sum(x)} * 100)
arrival_amr.ra <- transform_sample_counts(arrival_amr.css, function(x) {x/sum(x)} * 100)
wk3_amr.ra <- transform_sample_counts(wk3_amr.css, function(x) {x/sum(x)} * 100)

head(tax_table(main_amr.ra))
#Type
main_amr_Type <- tax_glom(main_amr.ra, taxrank = "Type", NArm = F) #4 types and 72 samples 
BRD_amr_Type <- tax_glom(BRD_amr.ra, taxrank = "Type", NArm = F) #2 tyes and 28 samples
lateBRD_amr_Type <- tax_glom(lateBRD_amr.ra, taxrank = "Type", NArm = F) #1 type and 3 samples
arrival_amr_Type <- tax_glom(arrival_amr.ra, taxrank = "Type", NArm = F) #2 types and 35 samples
wk3_amr_Type <- tax_glom(wk3_amr.ra, taxrank = "Type", NArm = F) #4 types and 37 samples

#Class
main_amr_Class <- tax_glom(main_amr.ra, taxrank = "Class", NArm = F) #12 classes and 72 samples 
BRD_amr_Class <- tax_glom(BRD_amr.ra, taxrank = "Class", NArm = F) #9 classes and 28 samples
lateBRD_amr_Class <- tax_glom(lateBRD_amr.ra, taxrank = "Class", NArm = F) #8 classes and 3 samples
arrival_amr_Class <- tax_glom(arrival_amr.ra, taxrank = "Class", NArm = F) #8 classes and 35 samples
wk3_amr_Class <- tax_glom(wk3_amr.ra, taxrank = "Class", NArm = F) #12 classes and 37 samples

#Group
main_amr_Group <- tax_glom(main_amr.ra, taxrank="Group", NArm = F) 
main_amr_MLS23S <- subset_taxa(main_amr.css, Group=="MLS23S")
main_amr_MLS23S_ra <- transform_sample_counts(main_amr_MLS23S, function(x) {x/sum(x)}*100)
main_amr_MLS23S_ra_gene <- tax_glom(main_amr_MLS23S_ra, taxrank = "Gene", NArm = F)
main_amr_MLS23S_gene_melt <- psmelt(main_amr_MLS23S_ra_gene)

#melt for plotting
main_amr_Class_melt <- psmelt(main_amr_Class)
main_amr_Group_melt <- psmelt(main_amr_Group)

class_group_abundance <- main_amr_Group_melt %>%
  group_by(Class,Group)%>%
  reframe(mean=mean(Abundance))

write.csv(class_group_abundance, "amrGroups.csv")


#palettes
amr_class_palette <- viridis_pal(option = "H", direction = -1)(12)

ggplot(main_amr_Class_melt, aes(x=ID , y= Abundance, fill= Class),color="gray") +
  theme_minimal() +
  labs(y= "Relative Abundance (%)") +
  geom_bar(stat = "identity", colour = "black") +
  scale_fill_manual(values = amr_class_palette) +
  #scale_x_discrete(limits=main_16S_bray_dendro_sample_order, expand = c(0.03,0,0.03,0))+
  theme(legend.position = "bottom",
        panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank(),
        panel.grid.major.y = element_blank(),
        panel.grid.minor.y = element_blank(),
        axis.line.y = element_line(linewidth = 0.7, colour = "black"),
        axis.ticks.y = element_line(linewidth = 0.75, colour = "black"),
        axis.title.y = element_text(size = 10),
        axis.text.y = element_text(size = 8, colour = "black"),
        axis.title.x = element_blank(),
        legend.title = element_text(size=10),
        legend.text = element_text(size = 8),
        axis.text.x = element_blank())

amr_group_palette <- c("#cb3f54","#df6f70","#8c282f","#d94d4d","#90281f","#d0735a",
                       "#633c7c","#420e66","#2c0845","#3e1957","#c076db","#a068b1","#52115d","#de9be3","#792b7c","#df73d1","#a73a9a","#8a3577",
                       "#b84828","#e08053",
                       "#c5c575","#b6c142","#828f29",
                       "#ace268","#a1dd8a","#65b652","#296021","#569c56","#5bd581","#399f69","#6fdfa2","#48f2a7","#37a886","#55e5c1","#3be6ea","#5999e0",
                       "#cf6c2f",
                       "#a27521","#dcab56",
                       "#7d3f13","#d38725","#ca9457",
                       "#4663ab","#5b7fee","#8587de","#373e89","#182465","#9778e2","#1c0b53","#311c66","#240568","#ceaa34","#c1d168")


amr_group_order <- c("MLS23S","MSRE","MPHE","ERM42","LNUC","MPHG",
                     "TETH","TETR","TETM","TETO","TET44","TETW","TET40","TETQ","TET39","TETY","TETX","TETL",
                     "SULII","SULI",
                     "ROB","OXA","TEM",
                     "RRS","APH3-DPRIME","APH6","ANT3-DPRIME","A16S","ANT2-DPRIME","APH3-PRIME","ANT6","ANT9","APH2-DPRIME","RRSC","RRSA","RRSH",
                     "TUFAB",
                     "FLOR","CMX",
                     "QACEDELTA1","MEXR","BCRCM","QACE","ARMR","FEXA","SAT","CFRA","LSAB","HDEA","MERP")

main_amr_Group_melt$Group <-factor(main_amr_Group_melt$Group, levels=amr_group_order)

write.csv(main_amr_Group_melt, "AMR_legend.csv")

amr_group_plot <- ggplot(main_amr_Group_melt, aes(x=ID , y= Abundance, fill= Group),color="gray") +
  theme_minimal() +
  labs(y= "Relative Abundance (%)") +
  geom_bar(stat = "identity", colour = "black") +
  scale_fill_manual(values = amr_group_palette)+
  #scale_x_discrete(limits=main_16S_bray_dendro_sample_order, expand = c(0.03,0,0.03,0))+
  theme(legend.position = "bottom",
        panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank(),
        panel.grid.major.y = element_blank(),
        panel.grid.minor.y = element_blank(),
        axis.line.y = element_line(linewidth = 0.7, colour = "black"),
        axis.ticks.y = element_line(linewidth = 0.75, colour = "black"),
        axis.title.y = element_text(size = 10),
        axis.text.y = element_text(size = 8, colour = "black"),
        axis.title.x = element_blank(),
        legend.title = element_text(size=10),
        legend.text = element_text(size = 8),
        axis.text.x = element_blank())

main_amr_MLS_group <- subset_taxa(main_amr_Group, Class=="MLS")
main_amr_MLS_group_melt <- psmelt(main_amr_MLS_group)

main_amr_MLS_group_melt %>%
  group_by(Time,Group) %>%
  kruskal_test(Abundance~TRTxMETA)

not_all_na <- function(x) any(!is.na(x))
not_any_na <- function(x) all(!is.na(x))


main_amr_MLS_group_abund <- main_amr_MLS_group_melt %>%
  group_by(Group) %>%
  reframe(RA=mean(Abundance),SD=sd(Abundance))

main_amr_MLS_group_abund_txgroup <- main_amr_MLS_group_melt %>%
  group_by(Time,Group,TRTxMETA) %>%
  reframe(RA=mean(Abundance),SD=sd(Abundance))

View(main_amr_MLS_group_abund_txgroup)

main_amr_MLS_group_melt_stats <- main_amr_MLS_group_melt %>%
  select_if(not_all_na)
main_amr_MLS_group_melt_stats <- remove.NA.rows(main_amr_MLS_group_melt_stats)

dunnstats_amr_MLS <- main_amr_MLS_group_melt_stats %>%
  group_by(Group,Time) %>%
  dunn_test(Abundance~TRTxMETA, p.adjust.method = "BH")



View(dunnstats_amr_MLS)
  

ggplot(main_amr_MLS_group_melt, aes(x=ID , y= Abundance, fill= Group),color="gray") +
  theme_minimal() +
  labs(y= "Relative Abundance (%)") +
  geom_bar(stat = "identity", colour = "black") +
  #scale_fill_manual(values = amr_class_palette) +
  scale_x_discrete(limits=main_16S_bray_dendro_sample_order, expand = c(0.03,0,0.03,0))+
  theme(legend.position = "bottom",
        panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank(),
        panel.grid.major.y = element_blank(),
        panel.grid.minor.y = element_blank(),
        axis.line.y = element_line(linewidth = 0.7, colour = "black"),
        axis.ticks.y = element_line(linewidth = 0.75, colour = "black"),
        axis.title.y = element_blank(),
        axis.text.y = element_blank(),
        axis.title.x = element_blank(),
        legend.title = element_text(size=10,face = "bold"),
        legend.text = element_text(size = 8, face = "bold"),
        axis.text.x = element_blank())

ggplot(main_amr_MLS_group_melt, aes(x=Group, y= Abundance, fill= TRTxMETA, color=TRTxMETA)) +
  labs(y= "Relative Abundance (%)", title = "MLS Resistance Classes", fill="TxGroup",color="TxGroup") +
  geom_errorbar(data = main_amr_MLS_group_melt, aes(x=Group, y= Abundance), stat="summary", width = 0.55, position = position_dodge(0.9), color="black")+
  geom_bar(stat = "summary", position = "dodge") +
  scale_fill_manual(values =metaxbrd_palette, label=c("META-BRD","META-NO BRD","NO META-BRD","NO META-NO BRD")) +
  scale_color_manual(values=c("black","black","black","black"),label=c("META-BRD","META-NO BRD","NO META-BRD","NO META-NO BRD"))+
  scale_x_discrete()+
  scale_y_continuous(breaks = c(0,25,50,75), limits = c(0,100))+
  facet_wrap(~Time, shrink = T,scales = "free_x")+
  theme_minimal()+
  facet_wrap(~Time,scales = "free_x")+
  theme_minimal()+
  theme(legend.position = "none",
        strip.text=element_blank(),
        panel.grid.major.y = element_blank(),
        panel.grid.minor.y = element_blank(),
        panel.grid.major.x = element_blank(),
        panel.spacing = unit(5, "mm"),
        title = element_blank(),
        axis.line.y = element_line(size = 0.5, colour = "black"),
        axis.ticks.y = element_line(colour = "black", size = 0.75),
        axis.title.y = element_blank(),
        axis.text.y = element_blank(),
        #axis.title.x = element_blank(),
        legend.title = element_text(size=12, face="bold"),
        legend.text = element_text(size = 12),
        axis.text.x = element_text(size = 12, angle=90))

ggplot(main_amr_MLS23S_gene_melt, aes(x=ID , y= Abundance, fill= Gene),color="gray") +
  theme_minimal() +
  labs(y= "Relative Abundance (%)") +
  geom_bar(stat = "identity", colour = "black") +
  #scale_fill_manual(values = amr_class_palette) +
  #scale_x_discrete(limits=main_16S_bray_dendro_sample_order, expand = c(0.03,0,0.03,0))+
  theme(legend.position = "right",
        panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank(),
        panel.grid.major.y = element_blank(),
        panel.grid.minor.y = element_blank(),
        axis.line.y = element_line(linewidth = 0.7, colour = "black"),
        axis.ticks.y = element_line(linewidth = 0.75, colour = "black"),
        axis.title.y = element_text(size = 10),
        axis.text.y = element_text(size = 8, colour = "black"),
        axis.title.x = element_blank(),
        legend.title = element_text(size=10),
        legend.text = element_text(size = 8),
        axis.text.x = element_blank())


#dendrogram
main_amr_bray.hclust <- hclust(main_amr_bray.dist, method = "ward.D2")
main_amr_bray.dendro <- as.dendrogram(main_amr_bray.hclust)
main_amr_bray.dendro.data <- dendro_data(main_amr_bray.dendro, type = "rectangle")
main_amr_bray.metadata_for_dendro <- as_tibble(main_amr.css@sam_data)
main_amr_bray.dendro.data$labels <- main_amr_bray.dendro.data$labels %>%
  left_join(main_amr_bray.metadata_for_dendro, by = c("label" = "sample.id"))

amr_dendro_plot <-ggplot(main_amr_bray.dendro.data$segments) +
  theme_minimal() +
  labs(y= "Ward's Distance") +
  geom_segment(aes(x=x,y=y,xend=xend,yend=yend)) +
  geom_point(data = main_amr_bray.dendro.data$labels, 
             aes(x=x,y=y, colour = TRTxMETA, fill= TRTxMETA, shape = Time),
             size = 2, stroke =1, position = position_nudge(y=-0.1)) +
  scale_y_continuous(limits = c(-0.25,3.1)) +
  scale_x_discrete(expand = c(0.02,0,0.02,0)) +
  scale_fill_manual(values = metaxbrd_palette) +
  scale_colour_manual(values = metaxbrd_palette) +
  scale_shape_manual(values=c(17,19))+
  theme(legend.position = "none",
        panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank(),
        panel.grid.major.y = element_blank(),
        panel.grid.minor.y = element_blank(),
        axis.line.y = element_line(linewidth = 0.7, colour = "black"),
        axis.ticks.y = element_line(linewidth = 0.75, colour = "black"),
        axis.title.y = element_blank(),
        axis.text.y = element_blank(),
        axis.title.x = element_blank(),
        legend.title = element_text(size=10),
        legend.text = element_text(size = 8),
        axis.text.x = element_blank())

main_amr_bray_dendro_sample_order <- main_amr_bray.dendro.data$labels$ID

amr_group_plot <- ggplot(main_amr_Group_melt, aes(x=ID , y= Abundance, fill= Group),color="gray") +
  theme_minimal() +
  labs(y= "Relative Abundance (%)") +
  geom_bar(stat = "identity", colour = "black") +
  scale_fill_manual(values = amr_group_palette)+
  scale_x_discrete(main_amr_bray_dendro_sample_order, expand = c(0.02,0,0.02,0))+
  theme(legend.position = "none",
        panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank(),
        panel.grid.major.y = element_blank(),
        panel.grid.minor.y = element_blank(),
        axis.line.y = element_line(linewidth = 0.7, colour = "black"),
        axis.ticks.y = element_line(linewidth = 0.75, colour = "black"),
        axis.title.y = element_blank(),
        axis.text.y = element_blank(),
        axis.title.x = element_blank(),
        legend.title = element_text(size=10),
        legend.text = element_text(size = 8),
        axis.text.x = element_blank())

main_amr_class_plot <- ggplot(main_amr_Class_melt, aes(x=ID , y= Abundance, fill= Class),color="gray") +
  theme_minimal() +
  labs(y= "Relative Abundance (%)") +
  geom_bar(stat = "identity", colour = "black") +
  scale_fill_manual(values = amr_class_palette) +
  scale_x_discrete(limits=main_amr_bray_dendro_sample_order, expand = c(0.02,0,0.02,0))+
  theme(legend.position = "bottom",
        panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank(),
        panel.grid.major.y = element_blank(),
        panel.grid.minor.y = element_blank(),
        axis.line.y = element_line(linewidth = 0.7, colour = "black"),
        axis.ticks.y = element_line(linewidth = 0.75, colour = "black"),
        axis.title.y = element_blank(),
        axis.text.y = element_blank(),
        axis.title.x = element_blank(),
        legend.title = element_text(size=10),
        legend.text = element_text(size = 8),
        axis.text.x = element_blank())

group_amr_dendro_plot <- ggarrange(amr_dendro_plot, amr_group_plot, nrow = 2, heights = c(1,2))
ggsave("amrgroupRA_plot.tif",plot=group_amr_dendro_plot, device = "tiff", 
       path = "~/Documents/Research/Projects/USDA_NIFA_AMR/Sequencing/CombinedTE16S/MSUSDA_Sequencing_AMR-16S/Figures", units = "mm", width = 180, dpi = 600, height = 180)


main_amr_Class_top <- subset(main_amr_Class_melt, Class=="MLS" | Class=="Tetracyclines" | Class=="Sulfonamides" | Class=="betalactams" | Class=="Aminoglycosides" | Class=="Elfamycins" | Class=="Phenicol")

main_amr_Class_top %>%
  group_by(Time,Class) %>%
  kruskal_test(Abundance~TRTxMETA)

main_amr_Class_top %>%
  group_by(Time,Class) %>%
  dunn_test(Abundance~TRTxMETA, p.adjust.method = "BH")

amrabund <- main_amr_Class_top %>%
  group_by(Time,Class, TRTxMETA) %>%
  reframe(Abun=mean(Abundance), sd=sd(Abundance))

write.csv(amrabund, "amr_class_abundance.csv")


kw_amr_group_stats <- main_amr_Group_melt %>%
  group_by(Time,Group) %>%
  kruskal_test(Abundance~TRTxMETA)
View(kw_amr_group_stats)

write.csv(kw_amr_group_stats, "amr_group_kw_stats.csv")

APH3DPRIME_wk3 <- subset(main_amr_Group_melt, Time=="Week 3" & Group=="APH3-DPRIME")
MLS23S <- subset(main_amr_Group_melt, Group=="MLS23S")
MLS23S %>%
  group_by(TRTxMETA)%>%
  wilcox_test(Abundance~Time)

MSRE <- subset(main_amr_Group_melt, Group=="MSRE")
MSRE %>%
  group_by(TRTxMETA)%>%
  wilcox_test(Abundance~Time)

MSRE_wk3 <- subset(main_amr_Group_melt, Time=="Week 3" & Group=="MSRE")

amr_group_arrival<- subset(main_amr_Group_melt, Time=="Arrival")
amr_group_wk3 <- subset(main_amr_Group_melt, Time=="Week 3")

APH3DPRIME_wk3 %>%
  dunn_test(Abundance~TRTxMETA, p.adjust.method = "BH")

MLS23S_wk3 %>%
  dunn_test(Abundance~TRTxMETA, p.adjust.method = "BH")

MSRE_wk3 %>%
  dunn_test(Abundance~TRTxMETA, p.adjust.method = "BH")

View(main_amr_Class_top %>%
       group_by(Time,Class, TRTxMETA) %>%
       reframe(Abun=mean(Abundance), sd=sd(Abundance)))

###STATS####
##all
#all
main_amr_Class_kw_stats <- main_amr_Class_top %>%
  group_by(Time,Class) %>%
  kruskal_test(Abundance~TRTxMETA)
main_amr_Class_abund <- main_amr_Class_top %>%
  group_by(Time, TRTxMETA, Class) %>%
  reframe(RA=mean(Abundance),SD=sd(Abundance))
main_amr_Class_dunn_stats <- main_amr_Class_top %>%
  group_by(Time,Class) %>%
  dunn_test(Abundance~TRTxMETA, p.adjust.method = "BH")
write.csv(main_amr_Class_kw_stats, "AMR_Class_kw_stats.csv")
write.csv(main_amr_Class_dunn_stats, "AMR_Class_dunn_stats.csv")
write.csv(main_amr_Class_abund, "AMR_Class_abundancedata.csv")

#Time
main_amr_Class_wil_stats <-main_amr_Class_top %>%
  group_by(TRTxMETA,Class) %>%
  wilcox_test(Abundance~Time)

write.csv(main_amr_Class_wil_stats,"main_amr_Class_wil_stats.csv")

unique(main_amr_Class_melt$Class)

main_amr_class_abund_plot <- ggplot(main_amr_Class_top, aes(x=Class, y= Abundance, fill= TRTxMETA, color=TRTxMETA)) +
  labs(y= "Relative Abundance (%)", title = "Major Antimicrobial Classes", fill="TxGroup",color="TxGroup") +
  geom_errorbar(data = main_amr_Class_top, aes(x= Class, y= Abundance), stat="summary", width = 0.55, position = position_dodge(0.9), color="black")+
  geom_bar(stat = "summary", position = "dodge") +
  scale_fill_manual(values =metaxbrd_palette, label=c("META-BRD","META-NO BRD","NO META-BRD","NO META-NO BRD")) +
  scale_color_manual(values=c("black","black","black","black"),label=c("META-BRD","META-NO BRD","NO META-BRD","NO META-NO BRD"))+
  scale_x_discrete(limits=c("MLS","Tetracyclines","Sulfonamides","betalactams","Aminoglycosides","Phenicol"), labels=c("MLS","Tetracyclines","Sulfonamides","Beta-Lactams","Aminoglycosides","Phenicols"))+
  scale_y_continuous(breaks = c(0,25,50,75), limits = c(0,100))+
  facet_wrap(~Time, shrink = T,scales = "free_x")+
  theme_minimal()+
  facet_wrap(~Time,scales = "free_x")+
  theme_minimal()+
  theme(legend.position = "none",
        strip.text=element_blank(),
        panel.grid.major.y = element_blank(),
        panel.grid.minor.y = element_blank(),
        panel.grid.major.x = element_blank(),
        panel.spacing = unit(5, "mm"),
        title = element_blank(),
        axis.line.y = element_line(size = 0.5, colour = "black"),
        axis.ticks.y = element_line(colour = "black", size = 0.75),
        axis.title.y = element_blank(),
        axis.text.y = element_blank(),
        axis.title.x = element_blank(),
        legend.title = element_text(size=12, face="bold"),
        legend.text = element_text(size = 12),
        axis.text.x = element_blank())


ggsave("amr_relabund_plot_majorclasses.tif", plot = main_amr_class_abund_plot, device = "tiff", path="Figures",
       units = "mm", width = 170, height=90, dpi = 600)

####RelativeAbundanceMH####

##Changing this to heat map info
data_mh
data_mh_strain
tax_table(data_mh_strain)
mh_strain <- subset_taxa(main_mh, Strain!="unclassified")

mh_strain_ra <- transform_sample_counts(mh_strain, function(x) {x/sum(x)}*100)
mh_strain_ra_melt <- psmelt(mh_strain_ra)

IDtable <- mh_strain_ra_melt %>%
  group_by(Time,TRTxMETA) %>%
  reframe(name=ID)

unique(IDtable$name)

MHID_ORDER <- c("F20-MT-D0-P2","F20-MT-D0-P1","F19-MT-D0-P2","S21-MT-D0-P1","F19-MT-D0-P1","F19-MN-D0-P3","S21-MN-D0-P2","S21-MN-D0-P1", 
                "F20-MN-D0-P3","S21-MN-D0-P3","F21-MN-D0-P2","F19-MN-D0-P1","F21-MN-D0-P3","F21-MN-D0-P1","F19-MN-D0-P2","F20-MN-D0-P2", 
                "F20-MN-D0-P1","F20-CT-D0-P2","S21-CT-D0-P3","F19-CT-D0-P1","F21-CT-D0-P2","F19-CT-D0-P2","F20-CT-D0-P1","S21-CT-D0-P1", 
                "S21-CT-D0-P2","F21-CT-D0-P3","F21-CT-D0-P1","S21-CN-D0-P3","F20-CN-D0-P1","F19-CN-D0-P3","F19-CN-D0-P1","F19-CN-D0-P2", 
                "S21-CN-D0-P1","S21-CN-D0-P2","F20-CN-D0-P2","F21-CN-D0-P2","F21-CN-D0-P1","F20-CN-D0-P3","F21-CN-D0-P3","F19-MT-D20-P1",
                "F19-MT-D20-P2","F20-MT-D21-P2","F20-MT-D21-P1","S21-MT-D20-P1","F19-MN-D20-P2","F19-MN-D20-P1","F21-MN-D21-P1","S21-MN-D20-P2",
                "S21-MN-D20-P1","F19-MN-D20-P3","F20-MN-D21-P2","F20-MN-D21-P3","F21-MN-D21-P2","F21-MN-D21-P3","S21-MN-D20-P3","F20-MN-D21-P1",
                "F19-CT-D20-P1","F20-CT-D21-P2","F19-CT-D20-P2","S21-CT-D20-P2","F21-CT-D21-P3","S21-CT-D20-P3","F20-CT-D21-P1","S21-CT-D20-P1",
                "F21-CT-D21-P1","F21-CT-D21-P2","F19-CN-D20-P1","F20-CN-D21-P1","S21-CN-D20-P3","S21-CN-D20-P2","F21-CN-D21-P3","F21-CN-D21-P1",
                "S21-CN-D20-P1","F21-CN-D21-P2","F20-CN-D21-P2","F20-CN-D21-P3","F19-CN-D20-P3","F19-CN-D20-P2")

mh_label_plot <-ggplot(mh_strain_ra_melt) +
  theme_minimal() +
  geom_point(aes(x=ID,y=-1, colour = TRTxMETA, fill= TRTxMETA, shape = Time),
             size = 2, stroke =1, position = position_nudge(y=-0.1)) +
  #scale_y_continuous(limits = c(-0.25,3.1)) +
  scale_x_discrete(limits=MHID_ORDER,expand = c(0.02,0,0.02,0)) +
  scale_fill_manual(values = metaxbrd_palette) +
  scale_colour_manual(values = metaxbrd_palette) +
  scale_shape_manual(values=c(17,19))+
  theme(legend.position = "none",
        panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank(),
        panel.grid.major.y = element_blank(),
        panel.grid.minor.y = element_blank(),
        axis.line.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.title.y = element_blank(),
        axis.text.y = element_blank(),
        axis.title.x = element_blank(),
        legend.title = element_text(size=10),
        legend.text = element_text(size = 8),
        axis.text.x = element_blank())

mhstrain_palette <- distinctColorPalette(k=17)


mh_strain_plot <- ggplot(mh_strain_ra_melt, aes(x=ID , y= Abundance, fill= Strain),color="gray") +
  theme_minimal() +
  labs(y= "Relative Abundance (%)") +
  geom_bar(stat = "identity", colour = "black") +
  scale_fill_manual(values = mhstrain_palette )+
  scale_x_discrete()+
  theme(#legend.position = "none",
        panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank(),
        panel.grid.major.y = element_blank(),
        panel.grid.minor.y = element_blank(),
        axis.line.y = element_line(linewidth = 0.7, colour = "black"),
        axis.ticks.y = element_line(linewidth = 0.75, colour = "black"),
        axis.title.y = element_blank(),
        axis.text.y = element_blank(),
        axis.title.x = element_blank(),
        legend.title = element_text(size=10),
        legend.text = element_text(size = 8),
        axis.text.x = element_blank())

mh_strain_wlabelplot <- ggarrange(mh_label_plot, mh_strain_plot, nrow = 2,heights = c(0.1,2))

ggsave("Mhstrain_plot.tif",plot=mh_strain_wlabelplot, device = "tiff", 
       path = "~/Documents/Research/Projects/USDA_NIFA_AMR/Sequencing/CombinedTE16S/MSUSDA_Sequencing_AMR-16S/Figures", units = "mm", width = 180, dpi = 600, height = 180)


main_mh_kw_stats <- mh_strain_ra_melt %>%
  group_by(Time,Strain) %>%
  kruskal_test(Abundance~TRTxMETA)

write.csv(main_mh_kw_stats, "mhstrain_kw_stats.csv")

main_mh_dunn_stats <- mh_strain_ra_melt %>%
  group_by(Time,Strain) %>%
  dunn_test(Abundance~TRTxMETA, p.adjust.method = "BH")

write.csv(main_mh_dunn_stats, "mhstrain_dunn_stats.csv")

main_mh_wil_stats <- mh_strain_ra_melt %>%
  group_by(TRTxMETA,Strain) %>%
  wilcox_test(Abundance~Time, p.adjust.method = "BH")

write.csv(main_mh_wil_stats, "mhstrain_wil_stats.csv")


main_mh_abund <- mh_strain_ra_melt %>%
  group_by(Strain,Time,TRTxMETA) %>%
  reframe(abun=mean(Abundance),SD=sd(Abundance))

write.csv(main_mh_abund, "mhstrain_abund.csv")

mh_strain_ra_arrival <- subset(mh_strain_ra_melt, Time=="Arrival")

arrival_mh_strains <- ggplot(mh_strain_ra_arrival, aes(x=Strain, y= Abundance, fill= TRTxMETA, color=TRTxMETA)) +
  labs(y= "Relative Abundance (%)", fill="TxGroup",color="TxGroup") +
  geom_errorbar(data = mh_strain_ra_arrival, aes(x= Strain, y= Abundance), stat="summary", width = 0.55, position = position_dodge(0.9), color="black")+
  geom_bar(stat = "summary", position = "dodge") +
  scale_fill_manual(values =metaxbrd_palette, label=c("META-BRD","META-NO BRD","NO META-BRD","NO META-NO BRD")) +
  scale_color_manual(values=c("black","black","black","black"),label=c("META-BRD","META-NO BRD","NO META-BRD","NO META-NO BRD"))+
  #scale_x_discrete(limits=c("D38","USDA-ARS-USMARC-184","USDA-ARS-USMARC-185","USMARC_2286","serotype A2 str. BOVINE"),
                   #labels=c("D38","USDA-ARS-USMARC-184","USDA-ARS-USMARC-185","USMARC_2286","A2-Bovine"))+
  scale_y_continuous(breaks = c(0,25,50,75))+
  #facet_wrap(~Time, shrink = T,scales = "free_x")+
  theme_minimal()+
  theme(legend.position = "none",
        strip.text=element_blank(),
        panel.grid.major.y = element_blank(),
        panel.grid.minor.y = element_blank(),
        panel.grid.major.x = element_blank(),
        panel.spacing = unit(5, "mm"),
        title = element_blank(),
        axis.line.y = element_line(size = 0.5, colour = "black"),
        axis.ticks.y = element_line(colour = "black", size = 0.75),
        axis.title.y = element_blank(),
        axis.text.y = element_blank(),
        #axis.title.x = element_blank(),
        legend.title = element_text(size=12, face="bold"),
        legend.text = element_text(size = 12),
        axis.text.x = element_text(angle=90))

ggsave("mh_relabund_arrival.tif", plot = arrival_mh_strains, device = "tiff", path="Figures",
       units = "mm", width = 200, height=85, dpi = 600)

mh_strain_ra_WK3 <- subset(mh_strain_ra_melt, Time=="Week 3")

WK3_mh_strains <- ggplot(mh_strain_ra_WK3, aes(x=Strain, y= Abundance, fill= TRTxMETA, color=TRTxMETA)) +
  labs(y= "Relative Abundance (%)", fill="TxGroup",color="TxGroup") +
  geom_errorbar(data = mh_strain_ra_WK3, aes(x= Strain, y= Abundance), stat="summary", width = 0.55, position = position_dodge(0.9), color="black")+
  geom_bar(stat = "summary", position = "dodge") +
  scale_fill_manual(values =metaxbrd_palette, label=c("META-BRD","META-NO BRD","NO META-BRD","NO META-NO BRD")) +
  scale_color_manual(values=c("black","black","black","black"),label=c("META-BRD","META-NO BRD","NO META-BRD","NO META-NO BRD"))+
  #scale_x_discrete(limits=c("D38","USDA-ARS-USMARC-184","USDA-ARS-USMARC-185","USMARC_2286","serotype A2 str. BOVINE"),
  #labels=c("D38","USDA-ARS-USMARC-184","USDA-ARS-USMARC-185","USMARC_2286","A2-Bovine"))+
  scale_y_continuous(breaks = c(0,25,50,75))+
  #facet_wrap(~Time, shrink = T,scales = "free_x")+
  theme_minimal()+
  theme(legend.position = "none",
        strip.text=element_blank(),
        panel.grid.major.y = element_blank(),
        panel.grid.minor.y = element_blank(),
        panel.grid.major.x = element_blank(),
        panel.spacing = unit(5, "mm"),
        title = element_blank(),
        axis.line.y = element_line(size = 0.5, colour = "black"),
        axis.ticks.y = element_line(colour = "black", size = 0.75),
        axis.title.y = element_blank(),
        axis.text.y = element_blank(),
        #axis.title.x = element_blank(),
        legend.title = element_text(size=12, face="bold"),
        legend.text = element_text(size = 12)#,
        #axis.text.x = element_blank()
        )

ggsave("mh_relabund_WK3.tif", plot = WK3_mh_strains, device = "tiff", path="Figures",
       units = "mm", width = 200, height=85, dpi = 600)


###qPCR####
metadata_qpcr <- read_csv("~/Documents/Research/Projects/USDA_NIFA_AMR/Sequencing/16S/metadata_16S.csv", 
                         col_types = cols(MH_PCR = col_factor(levels = c("Y", 
                                                                         "N"))))
View(metadata_qpcr)

metadata_qpcr$BRD <-  factor(metadata_qpcr$BRD, levels = c("YES","NO","LATE"))
metadata_qpcr$Trial <- factor(metadata_qpcr$Trial, levels = c("Fall 2019","Fall 2020","Spring 2021","Fall 2021"))
metadata_qpcr$TRTxMETA <- factor(metadata_qpcr$TRTxMETA, levels = c("META_YES","META_NO","NO META_YES","NO META_NO"))
metadata_qpcr$Time <- factor(metadata_qpcr$Time, levels=c("Arrival","Week 3"))

qpcrdata <- remove.NA.rows(metadata_qpcr)
qpcrdata

arrival_qpcr <- subset(qpcrdata, Time=="Arrival")
wk3_qpcr <- subset(qpcrdata, Time=="Week 3")

arrival_tab <- xtabs(~MH_PCR+TRTxMETA, arrival_qpcr )
wk3_tab <- xtabs(~MH_PCR+TRTxMETA, wk3_qpcr )

fisher_test(arrival_tab, detailed = T)
fisher_test(wk3_tab)

pairwise_fisher_test(wk3_tab,p.adjust.method = "BH",detailed = T)

qpcrdata %>% 
  group_by(TRTxMETA) %>% 
  summarise( mcnemar.test(MH_PCR, Time)$p.value)



