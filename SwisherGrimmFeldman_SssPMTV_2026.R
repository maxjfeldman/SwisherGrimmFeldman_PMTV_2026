
## Load libraries
library(ggplot2)
library(plyr)
library(reshape2)
library(agricolae)
library(emmeans)
library(multcomp)
library(ordinal)
library(dunn.test)
library(rcompanion)
library(FSA)


setwd("/Users/max.feldman/OneDrive - USDA/Backup/data/2025/PMTVScreen")

## Read in metadata for accessions
meta<-read.csv('Feldman_wild_tps_diploid_2021-10-27.csv')
colnames(meta)[2]<-c('Accession')

setwd("/Users/max.feldman/OneDrive - USDA/Backup/data/2026/PMTVScreen")
pmtv1<-read.csv("PMTV_primary_screen_2024.csv")
colnames(pmtv1)[6]<-c("Gall")

pmtv2<-read.csv("PMTV_secondary_screen_2025.csv")

pmtv3<-read.csv("PMTV_secondary_screen_2026.csv")

acc1<-pmtv1$Accession
acc2<-pmtv2$Accession
acc3<-pmtv3$Accession

acc<-c(acc1, acc2, acc3)
acc<-acc[!is.na(acc)]
length(unique(acc))

## Read in breeding line data
pmtvBL<-read.csv("BreedingLineData_2026-08-27.csv")
pmtvBL$Tuber<-gsub(" \\(.*", "", pmtvBL$Tuber)

## Read in data from S. Table 1 from Kylie
TableS1<-read.csv("TableS1.csv")

#####################################################
## Lets do some data reformatting to get ready for plotting in R
#####################################################

## Lets break out accession total from each screen
pmtv2_acc<-pmtv2[!is.na(pmtv2$Accession),]
pmtv2_acc<-pmtv2_acc[,c(1,2,3,7)]
pmtv2_acc$Ratio<-rep(NA, nrow(pmtv2_acc))
pmtv2_acc$Ratio<-gsub(" \\(.*", "", pmtv2_acc$AccLvl)
pmtv2_acc$Ratio<-gsub("\\(.*", "", pmtv2_acc$AccLvl)
pmtv2_acc$PMTV_cnt<-rep(NA, nrow(pmtv2_acc))
pmtv2_acc$Plant_cnt<-rep(NA, nrow(pmtv2_acc))
pmtv2_acc$PMTV_pct<-rep(NA, nrow(pmtv2_acc))

for(i in 1:nrow(pmtv2_acc)){
  rat<-pmtv2_acc[i,"Ratio"]
  val<-strsplit(rat, "/")[[1]][1]
  plt<-strsplit(rat, "/")[[1]][2]
  pmtv2_acc[i,"PMTV_cnt"]<-val
  pmtv2_acc[i,"Plant_cnt"]<-plt
}


pmtv2_acc$Plant_cnt<-as.numeric(pmtv2_acc$Plant_cnt)
pmtv2_acc$PMTV_cnt<-as.numeric(pmtv2_acc$PMTV_cnt)

pmtv2_acc$PMTV_pct<-(pmtv2_acc$PMTV_cnt/pmtv2_acc$Plant_cnt)*100
pmtv2_acc<-pmtv2_acc[,c(1,2,4,6,7,8)]

write.csv(pmtv2_acc, file="PMTV_TuberScreen_2026-03-05_accession.csv", quote=F, row.names=F)

## Lets now get the individual plants from each accession
previous_acc<-c("498266")
prevous_tax<-c("Solanum multiinterruptum")
for(i in 1:nrow(pmtv2)){
  test<-pmtv2[i,"Accession"]
  if (is.na(pmtv2[i, "Accession"])) {
    pmtv2[i, "Accession"]<-previous_acc
    pmtv2[i, "Taxon"]<-previous_tax
  } else
  {previous_acc<-pmtv2[i, "Accession"]
  previous_tax<-pmtv2[i, "Taxon"]
  }
}

pmtv2$PMTVRatio<-gsub(" PMTV \\+", "", pmtv2$PMTV)
pmtv2$PMTVRatio<-gsub("vf", "", pmtv2$PMTVRatio)
pmtv2$PMTVRatio<-gsub("\\?", "", pmtv2$PMTVRatio)
pmtv2$PMTVRatio<-gsub(" ", "", pmtv2$PMTVRatio)


pmtv2$SSSRatio<-gsub(" Sss \\+", "", pmtv2$Sss)
pmtv2$SSSRatio<-gsub("vf", "", pmtv2$SSSRatio)
pmtv2$SSSRatio<-gsub("?", "", pmtv2$SSSRatio)
pmtv2$SSSRatio<-gsub("Sss", "", pmtv2$SSSRatio)
pmtv2$SSSRatio<-gsub("\\+", "", pmtv2$SSSRatio)
pmtv2$SSSRatio<-gsub(" ", "", pmtv2$SSSRatio)

pmtv2$PMTV_cnt<-rep(NA, nrow(pmtv2))
pmtv2$Sss_cnt<-rep(NA, nrow(pmtv2))
pmtv2$Plant_cnt<-rep(NA, nrow(pmtv2))


for(i in 1:nrow(pmtv2)){
  PMTVrat<-pmtv2[i,"PMTVRatio"]
  PMTVval<-strsplit(PMTVrat, "/")[[1]][1]
  plt<-strsplit(PMTVrat, "/")[[1]][2]
  SSSVal<-strsplit(pmtv2[i,"SSSRatio"], "/")[[1]][1]
  pmtv2[i,"PMTV_cnt"]<-PMTVval
  pmtv2[i,"Sss_cnt"]<-SSSVal
  pmtv2[i,"Plant_cnt"]<-plt
}


pmtv2$Plant_cnt<-as.numeric(pmtv2$Plant_cnt)
pmtv2$PMTV_cnt<-as.numeric(pmtv2$PMTV_cnt)
pmtv2$Sss_cnt<-as.numeric(pmtv2$Sss_cnt)

pmtv2$PMTV_pct<-(pmtv2$PMTV_cnt/pmtv2$Plant_cnt)*100
pmtv2$Sss_pct<-(pmtv2$Sss_cnt/pmtv2$Plant_cnt)*100

pmtv2<-pmtv2[,c(1,2,4,10:14, 7)]

write.csv(pmtv2, file="PMTV_TuberScreen_2026-03-05_NAX.csv", quote=F, row.names=F)



#####################################################
## Lets do some stats testing on Sss galling and lesion
#####################################################

## Here we are collapsing some of the pathology notes into 3 categories

pmtv1[grep('some', pmtv1$Lesion, ignore.case=T), "Lesion"]<-c("Some")
pmtv1[grep('little', pmtv1$Lesion, ignore.case=T), "Lesion"]<-c("Some")
pmtv1[grep('Few', pmtv1$Lesion, ignore.case=T), "Lesion"]<-c("Some")
pmtv1[grep('Yes', pmtv1$Lesion, ignore.case=T), "Lesion"]<-c("Yes")
pmtv1[grep('No', pmtv1$Lesion, ignore.case=T), "Lesion"]<-c("None")
pmtv1[pmtv1$Lesion == "", "Lesion"]<-c("Unknown")

pmtv1[grep('some', pmtv1$Gall, ignore.case=T), "Lesion"]<-c("Some")
pmtv1[grep('little', pmtv1$Gall, ignore.case=T), "Gall"]<-c("Some")
pmtv1[grep('Some', pmtv1$Gall, ignore.case=T), "Gall"]<-c("Some")
pmtv1[grep('Yes', pmtv1$Gall, ignore.case=T), "Gall"]<-c("Yes")
pmtv1[grep('No', pmtv1$Gall, ignore.case=T), "Gall"]<-c("None")
pmtv1[pmtv1$Gall == "", "Gall"]<-c("Unknown")


## Define the species that are in each EBN crossabilty group

EBN1<-c('Solanum ehrenbergii', 'Solanum commersonii', 'Solanum dolichocremastrum', 'Solanum immite', 'Solanum lesteri', 'Solanum jamesii', 'Solanum morelliforme', 'Solanum malmeanum', 'Solanum neocardenasii', 'Solanum polyadenium', 'Solanum pinnatisectum', 'Solanum stipuloideum',  'Solanum cardiophyllum', 'Solanum medians' ,'Solanum trifidum' ,'Solanum stipuloideum')
EBN2<-c('Solanum andreanum', 'Solanum berthaultii', 'Solanum stoloniferum', 'Solanum multiinterruptum', 'Solanum okadae', 'Solanum sogarandinum', 'Solanum microdontum', 'Solanum tuberosum subsp. andigenum', 'Solanum infundibuliforme', 'Solanum boliviense', 'Solanum verrucosum', 'Solanum vernei', 'Solanum raphanifolium', 'Solanum kurtzianum','Solanum albornozii','Solanum chomatophilum', 'Solanum brevicaule', 'Solanum chacoense', 'Solanum candolleanum','Solanum laxissimum')
EBN4<-c('Solanum acaule', 'Solanum demissum','Solanum tuberosum')
Unknown<-c('Solanum spp.', 'Solanum longiconicum')


## Add in EBN and fix errors and edge cases
pmtv1$EBN<-rep(NA, nrow(pmtv1))
pmtv1[pmtv1$Taxon %in% EBN1, "EBN"]<-c(1)
pmtv1[pmtv1$Taxon %in% EBN2, "EBN"]<-c(2)
pmtv1[pmtv1$Taxon %in% EBN4, "EBN"]<-c(4)
pmtv1[pmtv1$Taxon %in% Unknown, "EBN"]<-c("Unknown")
pmtv1[pmtv1$Accession == '472884', "EBN"]<-c(2)
pmtv1[pmtv1$Accession == '195198', "Taxon"]<-c('Solanum tuberosum subsp. andigenum')
pmtv1[pmtv1$Accession == '195198', "EBN"]<-c(2)
pmtv1[pmtv1$Accession == '255703', 'Accession']<-c('225703')
pmtv1[pmtv1$Accession == '225703', 'Taxon']<-c('Solanum tuberosum subsp. andigenum')
pmtv1[pmtv1$Accession == '225703', "EBN"]<-c(2)

pmtv1<-pmtv1[!is.na(pmtv1$EBN),]


table(pmtv1$EBN)

## Simply description of tubers
pmtv1[grep("Yes", pmtv1$Tuber, ignore.case=TRUE),'Tuber']<-c("Yes")
pmtv1[grep("few", pmtv1$Tuber, ignore.case=TRUE),'Tuber']<-c("Yes")
pmtv1[grep("Some", pmtv1$Tuber, ignore.case=TRUE),'Tuber']<-c("Yes")
pmtv1[grep("No", pmtv1$Tuber, ignore.case=TRUE),'Tuber']<-c("No")




#####################################################
## Lets do some stats testing on Sss galling and lesion
#####################################################

### Convert qualitative scores to ordinal
pmtv1[1:5,]
pmtv1$GallScore<-rep(NA, nrow(pmtv1))
pmtv1[pmtv1$Gall == 'Yes', 'GallScore']<-c(2)
pmtv1[pmtv1$Gall == 'Some', 'GallScore']<-c(1)
pmtv1[pmtv1$Gall == 'None', 'GallScore']<-c(0)
pmtv1[pmtv1$Gall == 'None', 'GallScore']<-c(NA)

pmtv1$LesionScore<-rep(NA, nrow(pmtv1))
pmtv1[pmtv1$Lesion == 'Yes', 'LesionScore']<-c(2)
pmtv1[pmtv1$Lesion == 'Some', 'LesionScore']<-c(1)
pmtv1[pmtv1$Lesion == 'None', 'LesionScore']<-c(0)
pmtv1[pmtv1$Lesion == 'Unknown', 'LesionScore']<-c(NA)

## We really can only believe results where we have 5 or more plant sampled
pmtv1_5plus<-pmtv1[pmtv1$Plant_cnt >=5,]
dim(pmtv1)
dim(pmtv1_5plus)



## Lets try root galls 
## Test significance of EBN 
kruskal.test(GallScore ~ EBN, data=pmtv1_5plus[pmtv1_5plus$EBN %in% c(1,2),])
dim(pmtv1_5plus[pmtv1_5plus$EBN %in% c(1,2) & !is.na(pmtv1_5plus$GallScore),])


## Not significant

## Now test EBN1
EBN1<-pmtv1_5plus[pmtv1_5plus$EBN == 1,]
EBN1<-EBN1[!is.na(EBN1$Accession),]

kruskal.test(GallScore ~ Taxon, data=EBN1)
dim(EBN1[!is.na(EBN1$GallScore),])
## Not significant

## Now test EBN2
EBN2<-pmtv1_5plus[pmtv1_5plus$EBN == 2,]
EBN2<-EBN2[!is.na(EBN2$Accession),]

kruskal.test(GallScore ~ Taxon, data=EBN2)
dim(EBN2[!is.na(EBN2$GallScore),])
## Not significant

## Now lets look at lesions

## Test significance of EBN 
kruskal.test(LesionScore ~ EBN, data=pmtv1_5plus[pmtv1_5plus$EBN %in% c(1,2),])
dim(pmtv1_5plus[pmtv1_5plus$EBN %in% c(1,2) & !is.na(pmtv1_5plus$LesionScore),])


## Not significant

## Now test EBN1
EBN1<-pmtv1_5plus[pmtv1_5plus$EBN == 1,]
EBN1<-EBN1[!is.na(EBN1$Accession),]

kruskal.test(LesionScore ~ Taxon, data=EBN1)
dim(EBN1[!is.na(EBN1$LesionScore),])


## Now test EBN2

EBN2<-pmtv1_5plus[pmtv1_5plus$EBN == 2,]
EBN2<-EBN2[!is.na(EBN2$Accession),]

kruskal.test(LesionScore ~ Taxon, data=EBN2)
dim(EBN2[!is.na(EBN2$LesionScore),])


EBN2$LesionScore <- as.numeric(EBN2$LesionScore, ordered = TRUE)
EBN2$Taxon <- factor(EBN2$Taxon)

EBN2.LesionScore.dunn.output <- dunnTest(LesionScore ~ Taxon, data = EBN2, method = "holm")
EBN2.LesionScore.dunn.results <- EBN2.LesionScore.dunn.output$res

EBN2.LesionScore.letter_table <- cldList(P.adj ~ Comparison, 
                        data = EBN2.LesionScore.dunn.results, 
                        threshold = 0.05)

print(EBN2.LesionScore.letter_table)
## No significant pairwise differences after mutliple hypothesis testing correction


#####################################################
## Lets now analyze the same data from Table S1
#####################################################

TableS1[TableS1$Lesion == "n.d.", "Lesion"]<-c(NA)
TableS1[TableS1$Galls == "n.d.", "Galls"]<-c(NA)
TableS1[TableS1$Tubers == "n.d.", "Tubers"]<-c(NA)
TableS1[TableS1$Sss == "n.d.", "Sss"]<-c(NA)
TableS1[TableS1$PMTV == "n.d.", "PMTV"]<-c(NA)


TableS1$Lesion<-gsub(" \\(.*", "", TableS1$Lesion)
TableS1$Galls<-gsub(" \\(.*", "", TableS1$Galls)
TableS1$Tubers<-gsub(" \\(.*", "", TableS1$Tubers)
TableS1$Sss<-gsub(" \\(.*", "", TableS1$Sss)
TableS1$PMTV<-gsub(" \\(.*", "", TableS1$PMTV)

TableS1<-merge(pmtv1[,c(1,2,12)], TableS1, by="Accession")
TableS1$Lesion_pct<-as.numeric(TableS1$Lesion)/TableS1$Plant_cnt
TableS1$Gall_pct<-as.numeric(TableS1$Galls)/TableS1$Plant_cnt

TableS1_5plus<-TableS1[TableS1$Plant_cnt >= 5,]

## Start with lesion
kruskal.test(Lesion_pct ~ EBN, data=TableS1_5plus[TableS1_5plus$EBN %in% c(1,2),])
dim(TableS1_5plus[TableS1_5plus$EBN %in% c(1,2) & !is.na(TableS1_5plus$Lesion_pct),])
## Significant
TableS1_EBN1<-TableS1_5plus[TableS1_5plus$EBN == 1,]
TableS1_EBN2<-TableS1_5plus[TableS1_5plus$EBN == 2,]


mean(TableS1_EBN2$Lesion_pct, na.rm=T)
mean(TableS1_EBN1$Lesion_pct, na.rm=T)


TableS1_EBN1<-TableS1_5plus[TableS1_5plus$EBN == 1,]
kruskal.test(Lesion_pct ~ Taxon, data=TableS1_EBN1)
dim(TableS1_EBN1[!is.na(TableS1_EBN1$Lesion),])
## Not significant

TableS1_EBN2<-TableS1_5plus[TableS1_5plus$EBN == 2,]
kruskal.test(Lesion_pct ~ Taxon, data=TableS1_EBN2)
dim(TableS1_EBN2[!is.na(TableS1_EBN2$Lesion),])
## Significant

## Evaluate taxa
EBN2.Lesion_pct.model <- glm(TableS1_EBN2$Lesion_pct ~ Taxon, data = TableS1_EBN2, family = quasibinomial, weights=Plant_cnt)
anova(EBN2.Lesion_pct.model, test = "Chisq") # This acts as your ANOVA equivalent
emm_Lesion_pct.EBN2 <- emmeans(EBN2.Lesion_pct.model, ~ Taxon)
pairs(emm_Lesion_pct.EBN2 , adjust ="tukey") 

emm_Lesion_pct.EBN2.cld<-cld(emm_Lesion_pct.EBN2 , adjust="tukey", p.adjust = "tukey", Letters=letters, decreasing=TRUE, level=0.05)
emm_Lesion_pct.EBN2.cld

## Now do galls
kruskal.test(Gall_pct ~ EBN, data=TableS1_5plus[TableS1_5plus$EBN %in% c(1,2),])
dim(TableS1_5plus[TableS1_5plus$EBN %in% c(1,2) & !is.na(TableS1_5plus$Gall_pct),])
## Not significant

TableS1_EBN1<-TableS1_5plus[TableS1_5plus$EBN == 1,]
kruskal.test(Gall_pct ~ Taxon, data=TableS1_EBN1)
dim(TableS1_EBN1[!is.na(TableS1_EBN1$Galls),])
## Significant

## Evaluate taxa
EBN1.Gall_pct.model <- glm(TableS1_EBN1$Gall_pct ~ Taxon, data = TableS1_EBN1, family = quasibinomial, weights=Plant_cnt)
anova(EBN1.Gall_pct.model, test = "Chisq") # This acts as your ANOVA equivalent
emm_Gall_pct.EBN1 <- emmeans(EBN1.Gall_pct.model, ~ Taxon)
pairs(emm_Gall_pct.EBN1 , adjust ="tukey") 

emm_Gall_pct.EBN1.cld<-cld(emm_Gall_pct.EBN1 , adjust="tukey", p.adjust = "tukey", Letters=letters, decreasing=TRUE, level=0.05)

emm_Gall_pct.EBN1.cld



TableS1_EBN2<-TableS1_5plus[TableS1_5plus$EBN == 2,]
kruskal.test(Gall_pct ~ Taxon, data=TableS1_EBN2)
dim(TableS1_EBN2[!is.na(TableS1_EBN2$Galls),])

## Significant

## Evaluate taxa
EBN2.Gall_pct.model <- glm(TableS1_EBN2$Gall_pct ~ Taxon, data = TableS1_EBN2, family = quasibinomial, weights=Plant_cnt)
anova(EBN2.Gall_pct.model, test = "Chisq") # This acts as your ANOVA equivalent
emm_Gall_pct.EBN2 <- emmeans(EBN2.Gall_pct.model, ~ Taxon)
pairs(emm_Gall_pct.EBN2 , adjust ="tukey") 

emm_Gall_pct.EBN2.cld<-cld(emm_Gall_pct.EBN2 , adjust="tukey", p.adjust = "tukey", Letters=letters, decreasing=TRUE, level=0.05)
emm_Gall_pct.EBN2.cld


#####################################################
## Lets do some stats testing on Sss molecular detections
#####################################################

## Lets look at Spongospora infection
kruskal.test(Sss_pct ~ EBN, data=pmtv1_5plus[pmtv1_5plus$EBN %in% c(1,2),])
dim(pmtv1_5plus[pmtv1_5plus$EBN %in% c(1,2) & !is.na(pmtv1_5plus$Sss_pct),])

## EBN1
kruskal.test(Sss_pct ~ Taxon, data=EBN1)
dim(EBN1[!is.na(EBN1$Sss_pct),])

## EBN2
kruskal.test(Sss_pct ~ Taxon, data=EBN2)
dim(EBN2[!is.na(EBN2$Sss_pct),])

## Lets model these and group them

## EBN1
EBN1$Sss_inc<-EBN1$Sss_pct/100

EBN1.Sss_pct.model <- glm(EBN1$Sss_inc ~ Taxon, data = EBN1, family = quasibinomial, weights=Plant_cnt)
anova(EBN1.Sss_pct.model, test = "Chisq") # This acts as your ANOVA equivalent
emm_Sss_pct.EBN1 <- emmeans(EBN1.Sss_pct.model, ~ Taxon)
pairs(emm_Sss_pct.EBN1 , adjust ="tukey") 

emm_Sss_pct.EBN1.cld<-cld(emm_Sss_pct.EBN1 , adjust="tukey", p.adjust = "tukey", Letters=letters, decreasing=TRUE, level=0.05)

## EBN2
EBN2$Sss_inc<-EBN2$Sss_pct/100

EBN2.Sss_pct.model <- glm(EBN2$Sss_inc ~ Taxon, data = EBN2, family = quasibinomial, weights=Plant_cnt)
anova(EBN2.Sss_pct.model, test = "Chisq") # This acts as your ANOVA equivalent
emm_Sss_pct.EBN2 <- emmeans(EBN2.Sss_pct.model, ~ Taxon)
pairs(emm_Sss_pct.EBN2 , adjust ="tukey") 

emm_Sss_pct.EBN2.cld<-cld(emm_Sss_pct.EBN2 , adjust="tukey", p.adjust = "tukey", Letters=letters, decreasing=TRUE, level=0.05)


#####################################################
## Finally stats testing on PMTV infection
#####################################################

## Start with EBN 1 vs 2 comparison
kruskal.test(PMTV_pct ~ EBN, data=pmtv1_5plus[pmtv1_5plus$EBN %in% c(1,2),])
dim(pmtv1_5plus[pmtv1_5plus$EBN %in% c(1,2) & !is.na(pmtv1_5plus$PMTV_pct),])

p<-ggplot(pmtv1_5plus[pmtv1_5plus$EBN %in% c(1,2),], aes(x=EBN, y=PMTV_pct)) + geom_boxplot()

mean(EBN1$PMTV_pct)
mean(EBN2$PMTV_pct)

kruskal.test(PMTV_pct ~ Taxon, data=EBN1)
dim(EBN1[!is.na(EBN1$PMTV_pct),])

kruskal.test(PMTV_pct ~ Taxon, data=EBN2)
dim(EBN2[!is.na(EBN2$PMTV_pct),])

## Lets model EBN2 and get significant differences between taxa

EBN2$PMTV_inc<-EBN2$PMTV_pct/100

EBN2.PMTV_pct.model <- glm(EBN2$PMTV_inc ~ Taxon, data = EBN2, family = quasibinomial, weights=Plant_cnt)
anova(EBN2.PMTV_pct.model, test = "Chisq") # This acts as your ANOVA equivalent
emm_PMTV.EBN2 <- emmeans(EBN2.PMTV_pct.model, ~ Taxon)
pairs(emm_PMTV.EBN2 , adjust ="tukey") 

emm_PMTV_pct.EBN2.cld<-cld(emm_PMTV.EBN2 , adjust="tukey", p.adjust = "tukey", Letters=letters, decreasing=TRUE, level=0.05)

EBN1$PMTV_inc<-EBN1$PMTV_pct/100

EBN1.PMTV_pct.model <- glm(EBN1$PMTV_inc ~ Taxon, data = EBN1, family = quasibinomial, weights=Plant_cnt)
anova(EBN1.PMTV_pct.model, test = "Chisq") # This acts as your ANOVA equivalent
emm_PMTV.EBN1 <- emmeans(EBN1.PMTV_pct.model, ~ Taxon)
pairs(emm_PMTV.EBN1 , adjust ="tukey") 

emm_PMTV_pct.EBN1.cld<-cld(emm_PMTV.EBN1 , adjust="tukey", p.adjust = "tukey", Letters=letters, decreasing=TRUE, level=0.05)


#####################################################
## Lets make some other charts of that illustrate some points
#####################################################

############################
## Lets make a pie chart of wild germplasm evaluated

#E<-c(38, 116, 13, 4, 4)
pct <- round(table(pmtv1$EBN)/sum(table(pmtv1$EBN))*100)
lbls <- paste(c("EBN1", "EBN2", "EBN4", "Unknown"), pct, sep=" (")
# add percents to labels
lbls <- paste(lbls,"%)",sep="") # ad % to labels


pdf("EBN_accessions_PMTV_2026-03-06.pdf", height=8, width=8)
pie(table(pmtv1$EBN), lbls, main="Breakdown of germplasm by EBN", col=c("orange","green","blue", "red"))
dev.off()

png("EBN_accessions_PMTV_2026-03-06.png", height = 8, width=8, units="in",res=300)
pie(table(pmtv1$EBN), lbls, main="Breakdown of germplasm by EBN", col=c("orange","green","blue", "red"))
dev.off()





## Lets make a plot of the species breakdown for EBN2

test<-pmtv1[pmtv1$EBN == 2,]

TaxonCount<-as.numeric(table(test$Taxon))
TaxonName<-names(table(test$Taxon))

EBN2Tab<-as.data.frame(cbind(TaxonName, TaxonCount))


EBN2Tab$TaxonCount<-as.numeric(EBN2Tab$TaxonCount)
EBN2Tab$TaxonName<-reorder(EBN2Tab$TaxonName, EBN2Tab$TaxonCount, FUN=mean,  decreasing = TRUE)

p<-ggplot(EBN2Tab, aes(x=TaxonName, y=TaxonCount)) + geom_bar(stat='identity',fill="green") + theme_bw()
q<-p + theme(text = element_text(size=15),axis.text.x = element_text(angle = 75, hjust = 1, size=15)) + ylab("Accessions tested") + xlab("")

pdf("EBN2SpeciesCount_2026-03-06.pdf", height=7, width=11)
print(q)
dev.off()

png("EBN2SpeciesCount_2026-03-06.png", height = 7, width=11, units="in",res=300)
print(q)
dev.off()


### EBN1

test<-pmtv1[pmtv1$EBN == 1,]

TaxonCount<-as.numeric(table(test$Taxon))
TaxonName<-names(table(test$Taxon))

EBN1Tab<-as.data.frame(cbind(TaxonName, TaxonCount))


EBN1Tab$TaxonCount<-as.numeric(EBN1Tab$TaxonCount)
EBN1Tab$TaxonName<-reorder(EBN1Tab$TaxonName, EBN1Tab$TaxonCount, FUN=mean,  decreasing = TRUE)

p<-ggplot(EBN1Tab, aes(x=TaxonName, y=TaxonCount)) + geom_bar(stat='identity',fill="orange") + theme_bw()
q<-p + theme(text = element_text(size=15),axis.text.x = element_text(angle = 75, hjust = 1, size=15)) + ylab("Accessions tested") + xlab("")

pdf("EBN1SpeciesCount_2026-03-06.pdf", height=7, width=11)
print(q)
dev.off()

png("EBN1SpeciesCount_2026-03-06.png", height = 7, width=11, units="in",res=300)
print(q)
dev.off()


## Lets look more at EBN2

EBN2<-pmtv1[pmtv1$EBN == 2,]
EBN2<-EBN2[!is.na(EBN2$Accession),]

EBN2<-EBN2[!is.na(EBN2$PMTV_cnt),]
## Sss
EBN2$Taxon<-reorder(EBN2$Taxon, EBN2$Sss_pct, FUN=median,  decreasing = TRUE)

p<-ggplot(EBN2, aes(x=Taxon, y=Sss_pct)) + geom_boxplot(fill="green") + theme_bw() + ylim(0, 100)
q<-p + theme(text = element_text(size=15),axis.text.x = element_text(angle = 75, hjust = 1, size=15)) + ylab("Postive for Sss (%)") + xlab("") 

pdf("EBN2_Sss.pdf", height=7, width=9)
print(q)
dev.off()

png("EBN2_Sss_2025-03-25.png", height = 7, width=9, units="in",res=300)
print(q)
dev.off()

## PMTV
EBN2$Taxon<-reorder(EBN2$Taxon, EBN2$PMTV_pct, FUN=median,  decreasing = TRUE)

p<-ggplot(EBN2, aes(x=Taxon, y=PMTV_pct)) + geom_boxplot(fill='darkgreen') + theme_bw() + ylim(0, 100)
q<-p + theme(text = element_text(size=15),axis.text.x = element_text(angle = 75, hjust = 1, size=15)) + ylab("Postive for PMTV (%)") + xlab("") 

pdf("EBN2_PMTV.pdf", height=7, width=9)
print(q)
dev.off()


png("EBN2_PMTV_2025-03-25.png", height = 7, width=9, units="in",res=300)
print(q)
dev.off()


p<-ggplot(EBN2, aes(x=Taxon, y=PMTV_pct, size=Plant_cnt)) + geom_jitter(width = 0.25) + theme_bw() + ylim(0, 100)
q<-p + theme(text = element_text(size=15),axis.text.x = element_text(angle = 90, hjust = 1, vjust=0.5, size=15)) + ylab("Postive for PMTV (%)") + xlab("") + guides(size=guide_legend(title="Plants evaluated"))



## Lets look at all EBN combined

## Sss
pmtv1$Taxon<-reorder(pmtv1$Taxon, pmtv1$Sss_pct, FUN=median,  decreasing = TRUE)

taxonNameOrder<-levels(pmtv1$Taxon)
taxonKey<-unique(pmtv1[,c(1,12)])
taxonKeySorted <- taxonKey[match(taxonNameOrder, taxonKey$Taxon), ]

taxonKeySorted$Color<-rep("black", nrow(taxonKeySorted))
taxonKeySorted[taxonKeySorted$EBN == 1, "Color"]<-c("orange")
taxonKeySorted[taxonKeySorted$EBN == 2, "Color"]<-c("green")
taxonKeySorted[taxonKeySorted$EBN == 4, "Color"]<-c("blue")
taxonKeySorted[taxonKeySorted$EBN == "Unknown", "Color"]<-c("red")




labelColors <- taxonKeySorted$Color

p<-ggplot(pmtv1, aes(x=Taxon, y=Sss_pct, fill=EBN)) + geom_boxplot() + theme_bw() + ylim(0, 100) + scale_fill_manual(values = c("orange", "green","blue", "red"))
q<-p + theme(text = element_text(size=15), axis.text.x = element_text(colour = labelColors, angle = 75, hjust = 1, size=15)) + ylab("Postive for Sss (%)") + xlab("") 

pdf("AllTaxon_Sss_2026-03-06.pdf", height=7, width=9)
print(q)
dev.off()

png("AllTaxon_Sss_2026-03-06.png", height = 7, width=9, units="in",res=300)
print(q)
dev.off()


### Now PMTV
pmtv1$Taxon<-reorder(pmtv1$Taxon, pmtv1$PMTV_pct, FUN=median, decreasing = T)

taxonNameOrder<-levels(pmtv1$Taxon)
taxonKey<-unique(pmtv1[,c(1,12)])
taxonKeySorted <- taxonKey[match(taxonNameOrder, taxonKey$Taxon), ]

taxonKeySorted$Color<-rep("black", nrow(taxonKeySorted))
taxonKeySorted[taxonKeySorted$EBN == 1, "Color"]<-c("orange")
taxonKeySorted[taxonKeySorted$EBN == 2, "Color"]<-c("green")
taxonKeySorted[taxonKeySorted$EBN == 4, "Color"]<-c("blue")
taxonKeySorted[taxonKeySorted$EBN == "Unknown", "Color"]<-c("red")




labelColors <- taxonKeySorted$Color

p<-ggplot(pmtv1, aes(x=Taxon, y=PMTV_pct, fill=EBN)) + geom_boxplot() + theme_bw() + ylim(0, 100) + scale_fill_manual(values = c("orange", "green","blue", "red"))
q<-p + theme(text = element_text(size=15), axis.text.x = element_text(colour = labelColors, angle = 75, hjust = 1, size=15)) + ylab("Postive for PMTV (%)") + xlab("") 

pdf("AllTaxon_PMTV_2026-03-06.pdf", height=7, width=9)
print(q)
dev.off()

png("AllTaxon_PMTV_2026-03-06.png", height = 7, width=9, units="in",res=300)
print(q)
dev.off()

## Make figures with Lesion and Gall %
LG_pct<-merge(pmtv1, TableS1[,c(1,10,11)], by="Accession")
LG_pct$Gall_pct<-LG_pct$Gall_pct * 100
LG_pct$Lesion_pct<-LG_pct$Lesion_pct * 100


bertaultii<-LG_pct[LG_pct$Taxon == "Solanum berthaultii",]

bertaultii$Accession<-reorder(bertaultii$Accession, bertaultii$PMTV_pct, FUN=median,  decreasing = TRUE)
p<-ggplot(bertaultii, aes(x=Accession, y=PMTV_pct, size=Plant_cnt, color=Gall)) + geom_point() + theme_bw() + ylim(0, 100) + ggtitle("Solanum berthaultii")
q<-p + theme(text = element_text(size=15),axis.text.x = element_text(angle = 45, hjust = 1, size=15)) + ylab("Postive for PMTV (%)") + xlab("") + guides(size=guide_legend(title="Plants evaluated"))

pdf("Berthaultii_PMTV_2026-03-06.pdf", height=7, width=9)
print(q)
dev.off()

png("Berthaultii_PMTV_2026-03-06.png", height = 7, width=9, units="in",res=300)
print(q)
dev.off()

bertaultii$Accession<-reorder(bertaultii$Accession, bertaultii$PMTV_pct, FUN=median,  decreasing = TRUE)
p<-ggplot(bertaultii, aes(x=Accession, y=PMTV_pct, size=Plant_cnt, color=Gall_pct)) + geom_point() + theme_bw() + ylim(0, 100) + ggtitle("Solanum berthaultii")
q<-p + theme(text = element_text(size=15),axis.text.x = element_text(angle = 45, hjust = 1, size=15)) + ylab("Postive for PMTV (%)") + xlab("") + guides(size=guide_legend(title="Plants evaluated")) + labs(color="Gall %") + scale_color_gradient(low = "darkgreen", high = "lightgreen")

pdf("Berthaultii_PMTV_Gall_2026-09-04.pdf", height=7, width=9)
print(q)
dev.off()

png("Berthaultii_PMTV_Gall_2026-09-04.png", height = 7, width=9, units="in",res=300)
print(q)
dev.off()


bertaultii$Accession<-reorder(bertaultii$Accession, bertaultii$PMTV_pct, FUN=median,  decreasing = TRUE)
p<-ggplot(bertaultii, aes(x=Accession, y=PMTV_pct, size=Plant_cnt, color=Lesion_pct)) + geom_point() + theme_bw() + ylim(0, 100) + ggtitle("Solanum berthaultii")
q<-p + theme(text = element_text(size=15),axis.text.x = element_text(angle = 45, hjust = 1, size=15)) + ylab("Postive for PMTV (%)") + xlab("") + guides(size=guide_legend(title="Plants evaluated")) + labs(color="Lesion %")

pdf("Berthaultii_PMTV_Lesion_2026-09-04.pdf", height=7, width=9)
print(q)
dev.off()

png("Berthaultii_PMTV_Lesion_2026-09-04.png", height = 7, width=9, units="in",res=300)
print(q)
dev.off()




brevicaule<-LG_pct[LG_pct$Taxon == "Solanum brevicaule",]

brevicaule$Accession<-reorder(brevicaule$Accession, brevicaule$PMTV_pct, FUN=median,  decreasing = TRUE)
p<-ggplot(brevicaule, aes(x=Accession, y=PMTV_pct, size=Plant_cnt, color=Gall)) + geom_point() + theme_bw() + ylim(0, 100) + ggtitle("Solanum brevicaule")
q<-p + theme(text = element_text(size=15),axis.text.x = element_text(angle = 45, hjust = 1, vjust=0.5, size=15)) + ylab("Postive for PMTV (%)") + xlab("") + guides(size=guide_legend(title="Plants evaluated"))

pdf("Brevicaule_PMTV_2026-03-06.pdf", height=7, width=9)
print(q)
dev.off()

png("Brevicaule_PMTV_2025-03-06.png", height = 7, width=9, units="in",res=300)
print(q)
dev.off()

brevicaule<-LG_pct[LG_pct$Taxon == "Solanum brevicaule",]

brevicaule$Accession<-reorder(brevicaule$Accession, brevicaule$PMTV_pct, FUN=median,  decreasing = TRUE)
p<-ggplot(brevicaule, aes(x=Accession, y=PMTV_pct, size=Plant_cnt, color=Gall_pct)) + geom_point() + theme_bw() + ylim(0, 100) + ggtitle("Solanum brevicaule")
q<-p + theme(text = element_text(size=15),axis.text.x = element_text(angle = 45, hjust = 1, vjust=0.5, size=15)) + ylab("Postive for PMTV (%)") + xlab("") + guides(size=guide_legend(title="Plants evaluated")) + labs(color="Gall %") + scale_color_gradient(low = "darkgreen", high = "lightgreen")

pdf("Brevicaule_PMTV_Gall_2026-09-04.pdf", height=7, width=9)
print(q)
dev.off()

png("Brevicaule_PMTV_Gall_2025-09-04.png", height = 7, width=9, units="in",res=300)
print(q)
dev.off()

brevicaule$Accession<-reorder(brevicaule$Accession, brevicaule$PMTV_pct, FUN=median,  decreasing = TRUE)
p<-ggplot(brevicaule, aes(x=Accession, y=PMTV_pct, size=Plant_cnt, color=Lesion_pct)) + geom_point() + theme_bw() + ylim(0, 100) + ggtitle("Solanum brevicaule")
q<-p + theme(text = element_text(size=15),axis.text.x = element_text(angle = 45, hjust = 1, vjust=0.5, size=15)) + ylab("Postive for PMTV (%)") + xlab("") + guides(size=guide_legend(title="Plants evaluated")) + labs(color="Lesion %")

pdf("Brevicaule_PMTV_Lesion_2026-09-04.pdf", height=7, width=9)
print(q)
dev.off()

png("Brevicaule_PMTV_Lesion_2025-09-04.png", height = 7, width=9, units="in",res=300)
print(q)
dev.off()




chacoense<-LG_pct[LG_pct$Taxon == "Solanum chacoense",]

chacoense$Accession<-reorder(chacoense$Accession, chacoense$PMTV_pct, FUN=median,  decreasing = TRUE)
p<-ggplot(chacoense, aes(x=Accession, y=PMTV_pct, size=Plant_cnt, color=Gall)) + geom_point() + theme_bw() + ylim(0, 100) + ggtitle("Solanum chacoense")
q<-p + theme(text = element_text(size=15),axis.text.x = element_text(angle = 45, hjust = 1, vjust=0.5, size=15)) + ylab("Postive for PMTV (%)") + xlab("") + guides(size=guide_legend(title="Plants evaluated"))

pdf("Chacoense_PMTV_2026-03-06.pdf", height=7, width=9)
print(q)
dev.off()

png("Chacoense_PMTV_2026-03-06.png", height = 7, width=9, units="in",res=300)
print(q)
dev.off()

chacoense$Accession<-reorder(chacoense$Accession, chacoense$PMTV_pct, FUN=median,  decreasing = TRUE)
p<-ggplot(chacoense, aes(x=Accession, y=PMTV_pct, size=Plant_cnt, color=Gall_pct)) + geom_point() + theme_bw() + ylim(0, 100) + ggtitle("Solanum chacoense")
q<-p + theme(text = element_text(size=15),axis.text.x = element_text(angle = 45, hjust = 1, vjust=0.5, size=15)) + ylab("Postive for PMTV (%)") + xlab("") + guides(size=guide_legend(title="Plants evaluated")) + labs(color="Gall %") + scale_color_gradient(low = "darkgreen", high = "lightgreen")

pdf("Chacoense_PMTV_Gall_2026-09-04.pdf", height=7, width=9)
print(q)
dev.off()

png("Chacoense_PMTV_Gall_2026-09-04.png", height = 7, width=9, units="in",res=300)
print(q)
dev.off()

chacoense$Accession<-reorder(chacoense$Accession, chacoense$PMTV_pct, FUN=median,  decreasing = TRUE)
p<-ggplot(chacoense, aes(x=Accession, y=PMTV_pct, size=Plant_cnt, color=Lesion_pct)) + geom_point() + theme_bw() + ylim(0, 100) + ggtitle("Solanum chacoense")
q<-p + theme(text = element_text(size=15),axis.text.x = element_text(angle = 45, hjust = 1, vjust=0.5, size=15)) + ylab("Postive for PMTV (%)") + xlab("") + guides(size=guide_legend(title="Plants evaluated")) + labs(color="Lesion %")

pdf("Chacoense_PMTV_Lesion_2026-09-04.pdf", height=7, width=9)
print(q)
dev.off()

png("Chacoense_PMTV_Lesion_2026-09-04.png", height = 7, width=9, units="in",res=300)
print(q)
dev.off()



boliviense<-LG_pct[LG_pct$Taxon == "Solanum boliviense",]

boliviense$Accession<-reorder(boliviense$Accession, boliviense$PMTV_pct, FUN=median,  decreasing = TRUE)
p<-ggplot(boliviense, aes(x=Accession, y=PMTV_pct, size=Plant_cnt, color=Gall)) + geom_point() + theme_bw() + ylim(0, 100) + ggtitle("Solanum boliviense")
q<-p + theme(text = element_text(size=15),axis.text.x = element_text(angle = 45, hjust = 1, vjust=0.5, size=15)) + ylab("Postive for PMTV (%)") + xlab("") + guides(size=guide_legend(title="Plants evaluated"))

pdf("Boliviense_PMTV_2026-03-06.pdf", height=7, width=9)
print(q)
dev.off()

png("Boliviense_PMTV_2026-03-06.png", height = 7, width=9, units="in",res=300)
print(q)
dev.off()


boliviense$Accession<-reorder(boliviense$Accession, boliviense$PMTV_pct, FUN=median,  decreasing = TRUE)
p<-ggplot(boliviense, aes(x=Accession, y=PMTV_pct, size=Plant_cnt, color=Gall_pct)) + geom_point() + theme_bw() + ylim(0, 100) + ggtitle("Solanum boliviense")
q<-p + theme(text = element_text(size=15),axis.text.x = element_text(angle = 45, hjust = 1, vjust=0.5, size=15)) + ylab("Postive for PMTV (%)") + xlab("") + guides(size=guide_legend(title="Plants evaluated")) + labs(color="Gall %") + scale_color_gradient(low = "darkgreen", high = "lightgreen")

pdf("Boliviense_PMTV_Gall_2026-09-04.pdf", height=7, width=9)
print(q)
dev.off()

png("Boliviense_PMTV_Gall_2026-09-04.png", height = 7, width=9, units="in",res=300)
print(q)
dev.off()


boliviense$Accession<-reorder(boliviense$Accession, boliviense$PMTV_pct, FUN=median,  decreasing = TRUE)
p<-ggplot(boliviense, aes(x=Accession, y=PMTV_pct, size=Plant_cnt, color=Lesion_pct)) + geom_point() + theme_bw() + ylim(0, 100) + ggtitle("Solanum boliviense")
q<-p + theme(text = element_text(size=15),axis.text.x = element_text(angle = 45, hjust = 1, vjust=0.5, size=15)) + ylab("Postive for PMTV (%)") + xlab("") + guides(size=guide_legend(title="Plants evaluated")) + labs(color="Lesion %")

pdf("Boliviense_PMTV_Lesion_2026-09-04.pdf", height=7, width=9)
print(q)
dev.off()

png("Boliviense_PMTV_Lesion_2026-09-04.png", height = 7, width=9, units="in",res=300)
print(q)
dev.off()

########################################


pmtv2_acc_2<-pmtv2_acc[pmtv2_acc$Screen == 2,]

pmtv2_acc_2$Accession<-reorder(pmtv2_acc_2$Accession, pmtv2_acc_2$PMTV_pct, FUN=median,  decreasing = TRUE)
p<-ggplot(pmtv2_acc_2, aes(x=Accession, y=PMTV_pct, size=Plant_cnt, color=Taxon)) + geom_point() + theme_bw() + ylim(0, 100) + ggtitle("Tuber screen (#1)")
q<-p + theme(text = element_text(size=15),axis.text.x = element_text(angle = 45, hjust = 1, vjust=0.5, size=15)) + ylab("Postive for PMTV (%)") + xlab("") + guides(size=guide_legend(title="Plants evaluated"))

pdf("TuberScreen1_PMTV_2026-03-06.pdf", height=7, width=9)
print(q)
dev.off()

png("TuberScreen1_PMTV_2026-03-06.png", height = 7, width=9, units="in",res=300)
print(q)
dev.off()





pmtv2_acc_3<-pmtv2_acc[pmtv2_acc$Screen == 3,]

pmtv2_acc_3$Accession<-reorder(pmtv2_acc_3$Accession, pmtv2_acc_3$PMTV_pct, FUN=median,  decreasing = TRUE)
p<-ggplot(pmtv2_acc_3, aes(x=Accession, y=PMTV_pct, size=Plant_cnt, color=Taxon)) + geom_point() + theme_bw() + ylim(0, 100) + ggtitle("Tuber screen (#2)")
q<-p + theme(text = element_text(size=15),axis.text.x = element_text(angle = 45, hjust = 1, vjust=0.5, size=15)) + ylab("Postive for PMTV (%)") + xlab("") + guides(size=guide_legend(title="Plants evaluated"))

pdf("TuberScreen2_PMTV_2026-03-06.pdf", height=7, width=9)
print(q)
dev.off()

png("TuberScreen2_PMTV_2026-03-06.png", height = 7, width=9, units="in",res=300)
print(q)
dev.off()

#####
## Now lets make some plots of the new seed packet screen

colnames(pmtv3)[10]<-c("PMTV_pct")


pmtv3$Accession<-reorder(pmtv3$Accession, pmtv3$PMTV_pct, FUN=median,  decreasing = TRUE)
p<-ggplot(pmtv3, aes(x=Accession, y=PMTV_pct, size=Plant_cnt, color=Taxon)) + geom_point() + theme_bw() + ylim(0, 100) + ggtitle("Re-screen TPS")
q<-p + theme(text = element_text(size=15),axis.text.x = element_text(angle = 45, hjust = 1, vjust=0.5, size=15)) + ylab("Postive for PMTV (%)") + xlab("") + guides(size=guide_legend(title="Plants evaluated"))

pdf("RescreenSeeds_PMTV_2026-03-06.pdf", height=7, width=9)
print(q)
dev.off()

png("RescreenSeeds_PMTV_2025-03-06.png", height = 7, width=9, units="in",res=300)
print(q)
dev.off()

