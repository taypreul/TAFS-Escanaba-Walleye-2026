#Walleye Recovery in Escanaba Lake 
# TPS 3/17/2025

rm(list=ls())
setwd("~/Projects/WAE Refuge Project 24/Manuscript/CJFAS Submission 3_13_25/Data for Dryad")

library(halk)
library(tidyverse)
library(plyr)
library(lme4)
library(car)   
library(glmmTMB)
library(ggpubr)
library(lmerTest)
library(buildmer)
library(piecewiseSEM)
library(readr)
library(multcomp)
library(segmented)

install.packages("breakpoint")
library(breakpoint)

###########################################
#######    TOTAL AND DIRECTED EFFORT 

#manually read in nabacreel1982_2023 because it is too big
angler<-read.csv("NabaCreel1982_2023.csv")

NabaCreel1982_2023$Date<-as.Date(NabaCreel1982_2023$Date, format = "%m/%d/%Y")

NabaCreel1982_2023$Year<-format(NabaCreel1982_2023$Date, format="%Y")

angler<-subset(NabaCreel1982_2023, Year > "1981" &Year< "2024")

anglerSum <- angler %>%
  group_by(Year) %>%
  dplyr::summarize(anglers = n(),
                   time=sum(FishingTime,na.rm=TRUE)/10,
                   Group="Total")

# Compare total anglers and total time between pre-reg period and post-reg period
anglerSum$Treatment<-NA
anglerSum$Treatment[anglerSum$Year<= "2003"]<- "Harvest"
anglerSum$Treatment[anglerSum$Year>=2004]<- "Recovery"
anglerSum<-subset(anglerSum, Year != "1986")
anglerSum$Treatment<-as.factor(anglerSum$Treatment)

# ANOVA for total number of anglers and time
res_aov <- lm(anglers~ Treatment,
              data = anglerSum
)

summary(res_aov)

res_aov <- lm(time~ Treatment,
              data = anglerSum
)

summary(res_aov)

#Total angler stats for reporting in paper
# 
anglerStats <- anglerSum %>%
  group_by(Treatment) %>%
  dplyr::summarize(meanNumber=mean(anglers),
                   sdNumber=sd(anglers),
                   meanHours=mean(time),
                   sdHours=sd(time))

######
## Walleye anglers and hours per year
WAEangler<-subset(angler, select=c(1,4,9,10,16,17,25,26),)

WAEangler<-subset(WAEangler, WalleyeTime >0)

WAESum <- WAEangler %>%
  group_by(Year) %>%
  dplyr::summarize(anglers = n(),
                   time=sum(WalleyeTime,na.rm=TRUE)/10,
                  Group="Walleye")

##1982-1986 missing directed effort; use info from c&r sheet

WAESum$Treatment<-NA
WAESum$Treatment[WAESum$Year<= "2003"]<- "Harvest"
WAESum$Treatment[WAESum$Year>=2004]<- "Recovery"

# statistical test for anglers and time
WAESum$Treatment<-as.factor(WAESum$Treatment)

res_aov <- lm(anglers~ Treatment,
              data = WAESum
)

summary(res_aov)

res_aov <- lm(time~ Treatment,
              data = WAESum
)

summary(res_aov)

### Walleye angler stats for paper
WaeStats <- WAESum %>%
  group_by(Treatment) %>%
  dplyr::summarize(meanNumber=mean(anglers),
                   sdNumber=sd(anglers),
                   meanHours=mean(time),
                   sdHours=sd(time))


#####################################
# proportion of walleye anglers to the total
allanglerSum<-rbind(WAESum, anglerSum)

allanglerSum$Year<-as.numeric(allanglerSum$Year)

WaeProp<-allanglerSum %>% 
  group_by(Treatment) %>%
  dplyr::summarize(propWae = mean(anglers[Group == "Walleye"] / anglers[Group == "Total"]*100),
                   sdWae = sd(anglers[Group == "Walleye"] / anglers[Group == "Total"]*100))

###########################################
#######    DEMOGRAPHICS

distSum <- angler %>%
  group_by(Year,DistanceTraveled) %>%
  dplyr::summarize(count = n())

distSum1 <- distSum %>%
  group_by(Year) %>%
  dplyr::summarize(totalCount = sum(count))


distSum1<-list(distSum,distSum1) %>% reduce(full_join, by = c("Year"))

distSum1$count<-as.numeric(distSum1$count)
distSum1$DistanceTraveled<-as.factor(distSum1$DistanceTraveled)

distSum1<-distSum1 %>% drop_na(DistanceTraveled)

distSum1$Treatment<-NA
distSum1$Treatment[distSum1$Year<= "2003"]<- "Harvest"
distSum1$Treatment[distSum1$Year>=2004]<- "Recovery"
distSum1<-subset(distSum1, Year != "1986")

distStats <- distSum1 %>%
  group_by(Treatment, DistanceTraveled) %>%
  dplyr::summarize(meanNumber=mean(count),
                   sdNumber=sd(count))

res_aov <- lm(count ~ Treatment*DistanceTraveled,
              data = distSum1
)

summary(res_aov)

####################################################
##############
## Catchability and harvest rate

###
cpue<-read.csv("WalleyeCatchHarvest1982_2023.csv")
cpue$CP<-cpue$TotalCatch/cpue$Total.WAE.Hours
cpue$CPHarvest<-cpue$harvestWAE/cpue$Total.WAE.Hours
cpue$CP<-as.numeric(cpue$CP)
#
cpue$Treatment<-NA
cpue$Treatment[cpue$Year<= "2003"]<- "Harvest"
cpue$Treatment[cpue$Year>=2004]<- "Recovery"

cpueStats <- cpue %>%
  group_by(Treatment) %>%
  dplyr::summarize(meanCR=mean(crWAE,na.rm=TRUE),
                   sdCR=sd(crWAE,na.rm=TRUE),
                   meanHarvest=mean(harvestWAE,na.rm=TRUE),
                   sdHarvest=sd(harvestWAE,na.rm=TRUE),
                   meanTotal=mean(TotalCatch,na.rm=TRUE),
                   sdTotal=sd(TotalCatch,na.rm=TRUE),
                   meanCP=mean(CP,na.rm=TRUE),
                   sdCP=sd(CP,na.rm=TRUE),
                   meanCPharvest=mean(CPHarvest,na.rm=TRUE),
                   sdCPharvet=sd(CPHarvest,na.rm=TRUE))

res_aov <- aov(CP ~ Treatment,
              data = cpue
)

summary(res_aov)

post_test <- glht(res_aov,
                  linfct = mcp(Treatment = "Tukey")
)
summary(post_test)

########################
##   Fisheries Independent Data
#############################
fishy <- read_csv("Fish1982_2005.csv")

fishy<-subset(fishy, Waters == "2339900")
fishy<-subset(fishy, Species == "252")

fishy$Date<-as.Date(fishy$Date, format = "%m/%d/%Y")

fishy$Year<-format(fishy$Date, format="%Y")

fishy <- fishy[!is.na(fishy$Year),]

fishy<-subset(fishy, GearType == "2" | GearType == "1")

fishy<-subset(fishy, select=-c(1,2,4,7,10,24:31),)

aged <- fishy[!is.na(fishy$Age),]
notAged<-fishy[is.na(fishy$Age),]

aged<-aged %>% 
  dplyr::rename(
    length = TotalLength,
    age = Age,
  )

notAged<-notAged %>% 
  dplyr::rename(
    length = TotalLength,
    age = Age,
  )

predAge <- make_halk(
  aged, 
  levels = c("Sex", "Year")
)
head(predAge)

est_ages <- assign_ages(notAged, predAge)
head(est_ages)

est_ages<-subset(est_ages, select=-c(6,20,21),)

est_ages<-est_ages %>% 
  dplyr::rename(
    age = est.age)

finalFish<-rbind(est_ages, aged)

###################
########################################3
## Population estimates and exploitation
######################
### EXPLOITATION 
## Use the marks from the fyke (jaw tags and some fin clips but not all fish were fin clipped); 
# then use the harvested fish that received a mark from the fyke (LP,RP,LV,RV, BT, jaw tag)

# summarize marks from fyke by age
fyke<-subset(finalFish, GearType == "2")
fyke1995<-subset(fyke, Year < "2004")

fyke1995$LengthBin<-NA

fyke1995$LengthBin[fyke1995$length >= 12]<- "Over12"
fyke1995$LengthBin[fyke1995$length < 12]<- "Under12"

fyke1995stat <- fyke1995 %>%
  group_by(Year,LengthBin) %>%
  dplyr::summarize(Marks = n())

###############
# Fish harvested thru creel
angler<-subset(finalFish, GearType == "1")

recap1995<-subset(angler, Year  < "2004")
recap1995$Month<-format(recap1995$Date, format="%m")
recap1995$Month<-as.numeric(recap1995$Month)

recap1995$trYear<-substr(recap1995$Year,3, 4)
recap1995$trYear[recap1995$trYear=="00"] <- 0
recap1995$trYear[recap1995$trYear=="01"] <- 1
recap1995$trYear[recap1995$trYear=="02"] <- 2
recap1995$trYear[recap1995$trYear=="03"] <- 3
recap1995$trYear[recap1995$trYear=="04"] <- 4

recap1995$tagreturn<-NA
recap1995$tagreturn[recap1995$trYear==recap1995$'Tag Date'] <- 1

recap1995<-recap1995 %>%
  rowwise() %>%
  mutate(recap1 = sum(RV,LV,RP,LP,BT,tagreturn, na.rm = T))

recap1995$recap<-NA
recap1995$recap[recap1995$recap1 > 0]<- 1

#used angler caught data as gear prior to 1995
recap1995$LengthBin<-NA
recap1995$LengthBin[recap1995$length >= 12]<- "Over12"
recap1995$LengthBin[recap1995$length < 12]<- "Under12"

recap1995stat <- recap1995 %>%
  group_by(Year,LengthBin) %>%
  dplyr::summarize(Capture = n(),
                   Recaps = sum(recap>0, na.rm=TRUE))

pe1995final<- fyke1995stat %>% inner_join(recap1995stat,by=c("Year","LengthBin"))
pe1995final$Year<-as.numeric(pe1995final$Year)

pe1995finalstat<-pe1995final %>%
  group_by(Year,LengthBin) %>%
  dplyr::summarize(PE= ((Marks+1)*(Capture+1)/(Recaps+1)),
                   exploit= (Recaps/Marks))

pe1995finalstat<-subset(pe1995finalstat, LengthBin == "Over12")

mean(pe1995finalstat$exploit)
sd(pe1995finalstat$exploit)

plot(pe1995finalstat$exploit~pe1995finalstat$Year)
pe1995finalstat<-subset(pe1995finalstat, Year < 2003)

##########
# calculate sex specific exploitation prior to 2004
sexMarks <- fyke1995 %>%
  group_by(Year,Sex,LengthBin) %>%
  dplyr::summarize(Marks = n())

sexRecaps <- recap1995 %>%
  group_by(Year,Sex,LengthBin) %>%
  dplyr::summarize(Capture = n(),
                   Recaps = sum(recap>0, na.rm=TRUE))

sexSpec<- sexMarks %>% inner_join(sexRecaps,by=c("Year","Sex","LengthBin"))
sexSpec$Year<-as.numeric(sexSpec$Year)

sexSpecStat<-sexSpec %>%
  group_by(Year,Sex,LengthBin) %>%
  dplyr::summarize(PE= ((Marks+1)*(Capture+1)/(Recaps+1)),
                   exploit= (Recaps/Marks))

sexSpecStat1<-subset(sexSpecStat, LengthBin != "Under12")
sexSpecStat1<-subset(sexSpecStat1, Sex != "3")

sexSpecStat1$Year<-as.numeric(sexSpecStat1$Year)
sexSpecStat1$Sex<-as.factor(sexSpecStat1$Sex)

######
sexSpecStat2<-sexSpecStat1 %>%
  group_by(Sex) %>%
  dplyr::summarize(Mean= mean(exploit),
                   sd=sd(exploit))

###############################
##################
#  Compare the length distribution of harvest vs fyke

fykeLength<-subset(fyke1995, select=c(1,3,4))
harvestLength<-subset(recap1995, select=c(1,3,4))

ks.test(fykeLength$length, harvestLength$length)
#do not have the same distribution

finalFish$GearType<-as.factor(finalFish$GearType)

ggplot(finalFish, aes(x = length, fill=GearType)) +
  theme_classic()+
  geom_histogram(aes(color=GearType), position="identity", alpha=0.6)

harvestComp <- finalFish %>%
  group_by(GearType,Sex) %>%
  dplyr::summarize(mean=mean(length,na.rm=TRUE),
                   sd = sd(length,na.rm=TRUE))

#################
fykeLength82<-subset(fyke2004, Year < "1997")
fykeLength97<-subset(fyke2004, Year > "1997")

ks.test(fykeLength82$length, fykeLength97$length)

hist(fykeLength82$length)
hist(fykeLength97$length)

##################
harvest82<-subset(recap2004, Year < "1997")
harvest97<-subset(recap2004, Year > "1997")

ks.test(harvest82$length, harvest97$length)

hist(harvest82$length)
hist(harvest97$length)

sizePlot<-subset(finalFish, GearType == "2" | GearType == "1")
sizePlot<-subset(sizePlot, Year <2004)

harvest2002<-subset(angler, Year == "2002")
mean(harvest2002$length)

#################################
# PRoduction and PE
PE_PB<-read.csv("NAB_PEforR.csv")

#breakpoint of biomass
p<-plot(data=PE_PB, B~year)

my.lm <- lm(B~year, data = PE_PB)
summary(my.lm)

my.seg <- segmented(my.lm, 
                    seg.Z = ~ year, 
                    psi = list(year = c(1995, 2004,2019)))

summary(my.seg)
my.seg$psi

slope(my.seg)

#final plots and stats made in excel by SS

#breakpoint of production
p<-plot(data=PE_PB, P~year)

my.lm <- lm(P~year, data = PE_PB)
summary(my.lm)

my.seg <- segmented(my.lm, 
                    seg.Z = ~ year, 
                    psi = list(year = c(1995,2003,2008,2020)))

summary(my.seg)
my.seg$psi

slope(my.seg)

# get the fitted data
my.fitted <- fitted(my.seg)
my.model <- data.frame(year = PE_PB$year, Production = my.fitted)

# plot the fitted model
ggplot(my.model, aes(x = year, y = Production)) + geom_line()

ggplot(PE_PB, aes(x = year, y = TOTAL.P))+
  geom_point()+
  geom_line(data = my.model, aes(x = year, y = Production), colour = "tomato")


#breakpoint of abundance
p<-plot(data=PE_PB, PE~year)

my.lm <- lm(PE~year, data = PE_PB)
summary(my.lm)

my.seg <- segmented(my.lm, 
                    seg.Z = ~ year, 
                    psi = list(year = c(2004, 2008,2021)))

summary(my.seg)
my.seg$psi

slope(my.seg)

# get the fitted data
my.fitted <- fitted(my.seg)
my.model <- data.frame(year = PE_PB$year, PE = my.fitted)

# plot the fitted model
ggplot(my.model, aes(x = year, y = PE)) + geom_line()

ggplot(PE_PB, aes(x = year, y = PE))+
  geom_point()+
  geom_line(data = my.model, aes(x = year, y = PE), colour = "tomato")


## YOY Recruitment
r <- read.csv("YOY-recruit.csv")

# Basic plot to visualize data

plot(r$year, r$r.dense)

plot(r$year, log(r$r.dense))

# Run initial linear model for input into Segmented function

summary(r.lm<-lm(r.dense~year, data=r))

# Segmented function to check for linear trends in data set over time

# this detects a breakpoint at 2009 but not significant (Adj R-squared 0.086)

segments<-segmented(r.lm)

summary(segments)

# Following null result in linear trend analysis. Ran a post-hoc evaluation for

#    breaks in mean and variance over the time series.

# Detects three breaks at 1988, 2010 and 2019.

r.density<-as.data.frame(r$r.dense)

breaks<-CE.Normal.MeanVar(r.density)

profilePlot(breaks,r.density)

#################
# 2/13/25 calculating residual variance for breakpoints
break1<-read.csv("NAB_P_B_1982_2024.csv")

exploit<-subset(break1, year < "2004")
recovery<-subset(break1, year >"2003"&year<"2009")
unstable<-subset(break1, year >"2009"&year<"2020")
stable<-subset(break1, year >"2020")

# exploitation period
model<-lm(TPS.Density~year, data=exploit)
summary(model)

model<-lm(P.kg.ha~year, data=exploit)
summary(model)

model<-lm(B.kg.ha~year, data=exploit)
summary(model)

#recovery
model<-lm(TPS.Density~year, data=recovery)
summary(model)

model<-lm(P.kg.ha~year, data=recovery)
summary(model)

model<-lm(B.kg.ha~year, data=recovery)
summary(model)

#unstable
model<-lm(TPS.Density~year, data=unstable)
summary(model)

model<-lm(P.kg.ha~year, data=unstable)
summary(model)

model<-lm(B.kg.ha~year, data=unstable)
summary(model)

#unstable
model<-lm(TPS.Density~year, data=stable)
summary(model)

model<-lm(P.kg.ha~year, data=stable)
summary(model)

model<-lm(B.kg.ha~year, data=stable)
summary(model)
plot(B.kg.ha~year, data=stable)

        