### Submission
# November 20, 2026

library(tidyr)
library(vegan)
library(nlme)
library(plyr)
library(ggplot2)
library(AICcmodavg)
library(dplyr)
library(lmerTest)

setwd("../Data")

######################################################
##### Data prep ######################################
######################################################

#upload all dates cover data
allyears<-read.csv("percent.cover.alldates.combined.csv")
allyears$Abreviated <- ifelse(allyears$Abreviated == "2022-October", "2022-Oct", allyears$Abreviated)
allyears$Plot<-as.factor(allyears$Plot)#ensure plot is factor
allyears$Quadrat<-as.factor(allyears$Quadrat) #ensure quadrat is factor

ID<-read.csv("speciesIdentifier_all_years.csv") #read in ID data

##################aggreagate means for each plot (averaging quadrats)
org.plot<- gather(allyears, species, value, -Plot, -Quadrat, -DateFull,-Abreviated, -Month, -Year, -Treatment, -Block, -Drought, -Invasion)
org.plot2<-aggregate(value~Plot+DateFull+Abreviated+Month+Year+Treatment+Block+Drought+Invasion+species,org.plot, FUN=mean)
org.plot2$DateFull <- as.Date(org.plot2$DateFull, format= '%m/%d/%Y')

#Setting intervention categories
org.plot2$Time <- as.numeric(org.plot2$DateFull - min(org.plot2$DateFull))
org.plot2$Intervention <- ifelse(org.plot2$Time < 1361, 0, 1)  #April 5, 2018
org.plot2$Intervention.2 <- ifelse(org.plot2$Time < 2450, 0, 1) #March 29, 2021
org.plot2$Post.intervention.time <- org.plot2$Time - 1361
org.plot2$Post.intervention.time <- ifelse(org.plot2$Post.intervention.time < 0, 0, org.plot2$Post.intervention.time)
org.plot2$Post.intervention.2.time <- org.plot2$Time - 2450
org.plot2$Post.intervention.2.time <- ifelse(org.plot2$Post.intervention.2.time < 0, 0, org.plot2$Post.intervention.2.time)

org.plot3<-spread(org.plot2, species, value)
#View(org.plot3)

org.plot3$Drought <- as.factor(org.plot3$Drought)
org.plot3$Invasion <- as.factor(org.plot3$Invasion)
org.plot3$Treatment <- as.factor(org.plot3$Treatment)

##############calculate number of species per plot, added to new line->SR (species richness)
plot.sp<-org.plot3[,15:(ncol(org.plot3))] #exclude first 9 rows that are identifier columnes, not plant data
org.plot3$SR<-specnumber(plot.sp)

################Calculate Total cover, diversity etc###
#org.plot3[is.na(org.plot3)] <- 0
org.plot3$HP<-vegan::diversity(plot.sp)
org.plot3$HE<-exp(vegan::diversity(plot.sp))
org.plot3$even <- org.plot3$HP/log(specnumber(plot.sp))

org.plot3$total.cover<-rowSums(plot.sp) ##only species rows
org.plot3$native.cover<-org.plot3$total.cover - (org.plot3$ALCI3 + org.plot3$ALOV + org.plot3$ANAR + org.plot3$BAHA + org.plot3$COAE + org.plot3$PHUR +org.plot3$CRLA7 + org.plot3$DAAE + org.plot3$DIBI + org.plot3$DEHE80 + org.plot3$ELIN3 + org.plot3$ACAR + org.plot3$AMVI
                                                 + org.plot3$IMCY + org.plot3$INHI + org.plot3$LECU + org.plot3$MUNU + org.plot3$MOCH + org.plot3$OLCO + org.plot3$PASE5 + org.plot3$PANO2 + org.plot3$URRA + org.plot3$URMA + org.plot3$BOPE2 + org.plot3$VISA + org.plot3$MOCA 
                                                 + org.plot3$POAM13 + org.plot3$SIRH + org.plot3$VEBR2 + org.plot3$CODI) - org.plot3$RUBU
org.plot3$native.cover2<-org.plot3$total.cover- org.plot3$IMCY 
org.plot3$native.cover3<-org.plot3$total.cover- org.plot3$IMCY- org.plot3$BOPE2 

org.plot3$invasive.cover<-org.plot3$total.cover - org.plot3$native.cover - org.plot3$RUBU
org.plot3$invasive.cover2 <- org.plot3$IMCY

org.plot3$native.cover.perc <- org.plot3$native.cover/org.plot3$total.cover

org.plot3$Date <- as.factor(org.plot3$DateFull)

#Sorting by native or introduced
plant.info <- read.csv("speciesidentifier_all_years.csv")
native.list <- plant.info$species[which(plant.info$provenance == "Native")]
introduced.list <- plant.info$species[which(plant.info$provenance == "Introduced")]
annual.list <- plant.info$species[which(plant.info$lifespan == "Annual")]
not_annual.list <- plant.info$species[which(plant.info$lifespan != "Annual")]
not_annual.list <- not_annual.list[!not_annual.list %in% c("sedge", "IPOM")]

native.sp <- org.plot3[,c(which(colnames(org.plot3) %in% native.list))]
introduced.sp <- org.plot3[,c(which(colnames(org.plot3) %in% introduced.list))]
annual.sp <- org.plot3[,c(which(colnames(org.plot3) %in% annual.list))]
nonannual.sp <- org.plot3[,c(which(colnames(org.plot3) %in% not_annual.list))]

native.annual.list <- intersect(native.list, annual.list)
native.nonannual.list <- intersect(native.list, not_annual.list)
introduced.annual.list <- intersect(introduced.list , annual.list)
introduced.nonannual.list <- intersect(introduced.list, not_annual.list)

native.annual.sp <- org.plot3[,c(which(colnames(org.plot3) %in% native.annual.list))]
native.nonannual.sp <- org.plot3[,c(which(colnames(org.plot3) %in% native.nonannual.list))]
introduced.annual.sp <- org.plot3[,c(which(colnames(org.plot3) %in% introduced.annual.list))]
introduced.nonannual.sp <- org.plot3[,c(which(colnames(org.plot3) %in% introduced.nonannual.list))]

org.plot3$SR_native <- specnumber(native.sp)
org.plot3$SR_introduced <- specnumber(introduced.sp)
org.plot3$SR_annual <- specnumber(annual.sp)
org.plot3$SR_nonannual <- specnumber(nonannual.sp)
org.plot3$SR_native_annual <- specnumber(native.annual.list)
org.plot3$SR_native_nonannual <- specnumber(native.nonannual.list)
org.plot3$SR_introduced_annual <- specnumber(introduced.annual.list)
org.plot3$SR_introduced_nonannual <- specnumber(introduced.nonannual.list)

org.plot3$native.cover <- rowSums(native.sp)
org.plot3$introduced.cover <- rowSums(introduced.sp)
org.plot3$annual.cover <- rowSums(annual.sp)
org.plot3$nonannual.cover <- rowSums(nonannual.sp)
org.plot3$annual.native.cover <- rowSums(native.annual.sp)
org.plot3$annual.nonnative.cover <- rowSums(introduced.annual.sp)
org.plot3$nonannual.native.cover <- rowSums(native.nonannual.sp)
org.plot3$nonannual.nonnative.cover <- rowSums(introduced.nonannual.sp)

org.plot3$native.cover.perc <- org.plot3$native.cover/org.plot3$total.cover
org.plot3$introduced.cover.perc <- org.plot3$introduced.cover/org.plot3$total.cover
org.plot3$ANC_perc <- org.plot3$annual.native.cover/org.plot3$total.cover
org.plot3$AIC_perc <- org.plot3$annual.nonnative.cover/org.plot3$total.cover
org.plot3$NNC_perc <- org.plot3$nonannual.native.cover/org.plot3$total.cover
org.plot3$NIC_perc <- org.plot3$nonannual.nonnative.cover/org.plot3$total.cover
org.plot3$imcy.perc <- org.plot3$IMCY/org.plot3$total.cover
org.plot3$bope.perc <- org.plot3$BOPE2/org.plot3$total.cover

### Question 1: Do invasions and droughts reduce native plant cover and richness? #############

## Final pre fire values only ###
org.plot3_event1 <- org.plot3[which(org.plot3$Time < 1361),]
org.plot3_event2 <- org.plot3[which(org.plot3$Time > 1360 & org.plot3$Time < 2450),]
org.plot3_event3 <- org.plot3[which(org.plot3$Time > 2449),]

amam <- org.plot3_event1[which(org.plot3_event1$Treatment == "AMAM"),]
dram <- org.plot3_event1[which(org.plot3_event1$Treatment == "DRAM"),]
amin <- org.plot3_event1[which(org.plot3_event1$Treatment == "AMIN"),]
drin <- org.plot3_event1[which(org.plot3_event1$Treatment == "DRIN"),]

am1 <- org.plot3_event1[which(org.plot3_event1$Drought == "Ambient"),]
dr <- org.plot3_event1[which(org.plot3_event1$Drought == "Drought"),]
res <- org.plot3_event1[which(org.plot3_event1$Invasion == "Resident"),]
inv <- org.plot3_event1[which(org.plot3_event1$Invasion == "Invaded"),]

########### Supplemental figure 1 #######
## native plant dominance ### (Substitute org.plot3_event1 with org.plot3_event2 or org.plot3_event3 for other time periods)
org.plot3_event1 <- org.plot3_event1[which(org.plot3_event1$Month == "July" | org.plot3_event1$Month== "October"),]

shapiro.test(org.plot3_event1$native.cover.perc) # Not normal. Non-parametric

kruskal.test(native.cover.perc ~ Treatment, data = org.plot3_event1) # native plant dominance: χ2 = 184.79, df = 3, p < 0.001

library(PMCMRplus)
posthocs2<-dscfAllPairsTest(native.cover.perc ~ Treatment, data = org.plot3_event1)
print(posthocs2) 

org.plot3_event1$Treatment_plot <- factor(org.plot3_event1$Treatment, levels = c("AMAM", "DRAM", "AMIN", "DRIN"))

library(ggplot2)
ggplot(org.plot3_event1, aes(x = Treatment_plot, y = native.cover.perc)) +
  geom_boxplot() +
  geom_jitter(width = 0.2, alpha = 0.5)+ 
  theme_minimal() + 
  scale_y_continuous(labels = scales::label_percent(scale = 100),
                     limits = c(0, 1)) +
  theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5)) +
  ylab("Native cover dominance") + 
  xlab("Treatment") 

## Species richness ### 
shapiro.test(org.plot3_event1$SR) 
library(car)
qqPlot(org.plot3_event1$SR) #Pretty close, but sticking with nonparametric methods

kruskal.test(SR ~ Treatment, data = org.plot3_event1) # species richness: χ2 = 107.07, df = 3, p < 0.001

org.plot3_event3$Treatment_plot <- factor(org.plot3_event3$Treatment, levels = c("AMAM", "DRAM", "AMIN", "DRIN"))

library(PMCMRplus)
posthocs2<-dscfAllPairsTest(SR ~ Treatment, data = org.plot3_event1)
print(posthocs2) ## No effect of drought for plots with IMCY

ggplot(org.plot3_event1, aes(x = Treatment_plot, y = SR)) +
  geom_boxplot() +
  geom_jitter(width = 0.2, alpha = 0.5)+ 
  theme_minimal() + 
  theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5)) +
  ylim(0, 20)+
  ylab("Species richness") + 
  xlab("Treatment") 

a <- mean(org.plot3_event1$native.cover.perc[which(org.plot3_event1$Treatment == "AMIN")])
b <- mean(org.plot3_event1$native.cover.perc[which(org.plot3_event1$Treatment == "AMAM")])

(b-a)/b # Of the two treatments, Imperata had a stronger effect, leading to 60% lower native plant dominance 

c <- mean(org.plot3_event1$SR[which(org.plot3_event1$Treatment == "AMIN")])
d <- mean(org.plot3_event1$SR[which(org.plot3_event1$Treatment == "AMAM")])

(d-c)/d # and 50% less species richness than in control plots. 

e <- mean(org.plot3_event1$native.cover.perc[which(org.plot3_event1$Treatment == "DRAM")])
f <- mean(org.plot3_event1$native.cover.perc[which(org.plot3_event1$Treatment == "AMAM")])

(f-e)/f #In comparison, simulated drought reduced native plant dominance by 14%

g <- mean(org.plot3_event1$SR[which(org.plot3_event1$Treatment == "DRAM")])
h <- mean(org.plot3_event1$SR[which(org.plot3_event1$Treatment == "AMAM")])

(h-g)/h # and species richness by 21% 

### Question 2: Do multiple fire events interact with drought to facilitate further invasions and declines in native plant cover? ###########
### Set up ####
org.plot4 <- org.plot3[which(org.plot3$Month == "July" | org.plot3$Month == "October"),]

# If treatments are significantly different, use these separated dataframes
amam <- org.plot4[which(org.plot4$Treatment == "AMAM"),]
dram <- org.plot4[which(org.plot4$Treatment == "DRAM"),]
amin <- org.plot4[which(org.plot4$Treatment == "AMIN"),]
drin <- org.plot4[which(org.plot4$Treatment == "DRIN"),]

am1 <- org.plot4[which(org.plot4$Drought == "Ambient"),]
dr <- org.plot4[which(org.plot4$Drought == "Drought"),]

res <- org.plot3[which(org.plot3$Invasion == "Resident"),]
inv <- org.plot3[which(org.plot3$Invasion == "Invaded"),]

org.plot4$invasive.cover.perc <- org.plot4$invasive.cover / org.plot4$total.cover
org.plot4b <- org.plot4[which(org.plot4$invasive.cover.perc > -1),] ## Need to remove one NA value.
amam <- org.plot4b[which(org.plot4b$Treatment == "AMAM"),]
amam <- amam[which(amam$native.cover.perc > -1),]
dram <- org.plot4b[which(org.plot4b$Treatment == "DRAM"),]
dram <- dram[which(dram$native.cover.perc > -1),]
res <- org.plot4b[which(org.plot4b$Invasion == "Resident"),]
res <- res[which(res$native.cover.perc > -1),]
inv <- org.plot4b[which(org.plot4b$Invasion == "Invaded"),]
inv <- inv[which(inv$native.cover.perc > -1),]

#### Supplemental figure 2. Trends in native/invader dominance #####
plot_dat <- drin ## use amam, dram, amin, and drin for all treatment panels

model1 <- gls(native.cover.perc ~ Time + Intervention + Post.intervention.time + Intervention.2 + Post.intervention.2.time,
              data = plot_dat,
              correlation = corAR1(form = ~Time|Block/Plot))

native <- ddply(plot_dat, c( "Treatment", "Abreviated", "Month","Year", "Time", "Drought", "Invasion", "Intervention", "Post.intervention.time", "Intervention.2", "Post.intervention.2.time"), summarize,
                N = length(native.cover.perc),
                mean = mean(native.cover.perc),
                sd = sd(native.cover.perc),
                se = sd / sqrt(N))
limits2 <- aes(ymax = mean + se, ymin = mean - se)#defines how to calculate SE or SD intervals on graphs
limits1 <- aes(ymax = mean + sd, ymin = mean - sd)
date_lab1 <- c(unique(native$Abreviated))

native<-native %>% mutate(
  predictions = predictSE.gls (model1, native, se.fit=T)$fit,
  se = predictSE.gls (model1, native, se.fit=T)$se
)

model2<- gls(introduced.cover.perc ~ Time + Intervention + Post.intervention.time + Intervention.2 + Post.intervention.2.time,
             data = plot_dat,
             correlation = corAR1(form = ~Time|Block/Plot))

invasive <- ddply(plot_dat, c( "Treatment", "Abreviated", "Month","Year", "Time", "Drought", "Invasion", "Intervention", "Post.intervention.time", "Intervention.2", "Post.intervention.2.time"), summarize,
                  N = length(introduced.cover.perc),
                  mean = mean(introduced.cover.perc),
                  sd = sd(introduced.cover.perc),
                  se = sd / sqrt(N))
limits2 <- aes(ymax = mean + se, ymin = mean - se)#defines how to calculate SE or SD intervals on graphs
limits1 <- aes(ymax = mean + sd, ymin = mean - sd)
date_lab2 <- c(unique(invasive$Abreviated))

invasive<-invasive %>% mutate(
  predictions = predictSE.gls (model2, invasive, se.fit=T)$fit,
  se = predictSE.gls (model2, invasive, se.fit=T)$se
)

invasive$status <- "Invaded"
native$status <- "Native"
new <- rbind(invasive, native)

treatment_colors <- c("AMAM" = "#97D0E4","DRAM" = "#2C7BB6","AMIN" = "#fcae91","DRIN" = "#cb181d")
treatment_labels <- c("AMAM" = "_","DRAM" = "_","AMIN" = "_","DRIN" = "_")

supp_fig2 <- ggplot(new, aes(x= Time, y=mean, group=Treatment, color=Treatment)) + 
  theme_bw() +
  geom_rect(aes(xmin = 1290, xmax = 1430, ymin = -Inf, ymax = Inf),
            fill = "#fcae91", alpha = 0.01,
            color = NA)+
  geom_rect(aes(xmin = 2379, xmax = 2519, ymin = -Inf, ymax = Inf),
            fill = "#fcae91", alpha = 0.01,
            color = NA)+
  geom_ribbon(data = subset(new, status == "Native"),
              aes(ymin = predictions - (1.96*se), ymax = predictions + (1.96*se)), fill = "#ADADAD", color= "black", alpha = 0.5)+
  geom_ribbon(data = subset(new, status == "Invaded"),
              aes(ymin = predictions - (1.96*se), ymax = predictions + (1.96*se)), fill = "#C25C27", color= "black", alpha = 0.5)+
  geom_line(data = subset(new ,status == "Native") ,
            aes(Time, mean), color= "black")+
  geom_line(data = subset(new ,status == "Invaded") ,
            aes(Time, mean), color= "black")+
  geom_line(data = subset(new, status == "Native"),
            aes(Time, predictions), color= "black", lty=2)+
  geom_line(data = subset(new, status == "Invaded"),
            aes(Time, predictions), color= "black", lty=2)+
  theme(legend.position = "none") +
  geom_errorbar(limits2,width=.1) + 
  geom_point(data = subset(new, status == "Native"),
             aes(Time, mean),
             shape = 21,
             fill = "#ADADAD",
             color = "black",
             size = 3)+
  geom_point(data = subset(new, status == "Invaded"),
             aes(Time, mean),
             shape = 21,
             fill = "#C25C27",
             color = "black",
             size = 3)+
  scale_x_continuous(limits = c(-179, 3104),
                     breaks = c(-179, 184, 549, 914, 1279, 1644, 2009, 2374, 2739, 3104),
                     labels=c(2014:2023)) +
  theme(axis.title.y = element_text(size = 21)) +
  theme(axis.title.x = element_text(size = 21)) +
  theme(axis.text.x  = element_text(size=22, colour="#000000", angle=90), 
        axis.text.y  = element_text(size=22, colour="#000000") ) +
  ylab("Cover dominance (%)") + 
  xlab("Date") + 
  scale_y_continuous(breaks = c(0, .25, .50, .75, 1.00),
                     labels=c(0, 25, 50, 75, 100)) +
  expand_limits(y=c(-0.1,1.1))+
  scale_color_manual( values = c(treatment_colors),
                      name=NULL,
                      labels=NULL)+
  theme(panel.grid.minor=element_blank(), panel.grid.major=element_blank(), legend.position = "none", axis.ticks.length = unit(0.25, "cm"))
supp_fig2

1-mean(res$native.cover.perc[which(res$Time == 3018)])/mean(res$native.cover.perc[which(res$Time == 0)]) #corresponding to a 68% decline in native plant dominance 
1-mean(res$SR[which(res$Time == 3018)])/mean(res$SR[which(res$Time == 0)]) #Meanwhile, there was a 56% reduction in species richness within the same time period within resident plots 
1-mean(dram$SR[which(dram$Time == 0)])/mean(amam$SR[which(amam$Time == 0)]) #while simulated drought reduced species richness by approximately 8% (10 to 9.2 at the start of data collection), overall temporal patterns remained consistent

#### Supplemental figure 3. Trends in Total cover ########
model1 <- gls(total.cover ~ Drought*Invasion + Time + Intervention + Post.intervention.time + Intervention.2 + Post.intervention.2.time,
              data = org.plot4,
              correlation = corAR1(form = ~Time|Block/Plot))
summary(model1) #Significant effect of drought. Each fire events cause levels to temporarily reach levels above those at the start of the experiment.

model1 <- gls(total.cover ~ Time + Intervention + Post.intervention.time + Intervention.2 + Post.intervention.2.time,
              data = org.plot4,
              correlation = corAR1(form = ~Time|Block/Plot))
summary(model1) 

model1 <- gls(total.cover ~ Time + Intervention + Post.intervention.time + Intervention.2 + Post.intervention.2.time,
              data = dr,
              correlation = corAR1(form = ~Time|Block/Plot))
summary(model1) # declining 13% under simulated drought (value = -4.12% per year, t= -3.37, df = 360, p < 0.001)

model1 <- gls(total.cover ~ Time + Intervention + Post.intervention.time + Intervention.2 + Post.intervention.2.time,
              data = am1,
              correlation = corAR1(form = ~Time|Block/Plot))
summary(model1) # Following the first prescribed fire (July 2018 – October 2020), the rate of total cover decline was notably higher across both ambient (value = -20.66% per year, t=-8.98, df = 360, p < 0.001) 
# and drought treatments (value = -26.49% per year, t = -11.61, df = 360, p < 0.001)

plot_dat <- dr ## Change to dr for drought am1 for ambient

model1 <- gls(total.cover ~ Time + Intervention + Post.intervention.time + Intervention.2 + Post.intervention.2.time,
              data = am1,
              correlation = corAR1(form = ~Time|Block/Plot))
summary(model1)

total <- ddply(plot_dat, c( "Treatment", "Abreviated", "Month","Year", "Time", "Drought", "Invasion", "Intervention", "Post.intervention.time", "Intervention.2", "Post.intervention.2.time"), summarize,
                N = length(total.cover),
                mean = mean(total.cover),
                sd = sd(total.cover),
                se = sd / sqrt(N))
limits2 <- aes(ymax = mean + se, ymin = mean - se)#defines how to calculate SE or SD intervals on graphs
limits1 <- aes(ymax = mean + sd, ymin = mean - sd)
date_lab1 <- c(2014:2023)

total<-total %>% mutate(
  predictions = predictSE.gls (model1, total, se.fit=T)$fit,
  se = predictSE.gls (model1, total, se.fit=T)$se
)

treatment_colors <- c("AMAM" = "#97D0E4","DRAM" = "#2C7BB6","AMIN" = "#fcae91","DRIN" = "#cb181d")
treatment_labels <- c("AMAM" = "_","DRAM" = "_","AMIN" = "_","DRIN" = "_")

supp_fig3 <- ggplot(total, aes(x= Time, y=mean, group=Treatment, color=Treatment)) + 
  theme_bw() +
  geom_ribbon(aes(ymin = predictions - (1.96*se), ymax = predictions + (1.96*se)), fill = "lightgrey")+
  geom_point(aes(color=Treatment),size=3) + 
  geom_line(aes(color=Treatment), size=1)+
  geom_line(aes(Time,predictions),color="black",lty=1)+
  scale_color_manual( values = c(treatment_colors),
                      name="Treatment",
                      labels=treatment_labels)+
  geom_rect(aes(xmin = 1290, xmax = 1430, ymin = -Inf, ymax = Inf),
            fill = "#fcae91", alpha = 0.01,
            color = NA)+
  geom_rect(aes(xmin = 2379, xmax = 2519, ymin = -Inf, ymax = Inf),
            fill = "#fcae91", alpha = 0.01,
            color = NA)+
  geom_errorbar(limits2,width=.1) + 
  scale_color_manual( values = c(treatment_colors),
                      name="Treatment",
                      labels=treatment_labels)+
  scale_x_continuous(limits = c(-179, 3104),
                     breaks = c(-179, 184, 549, 914, 1279, 1644, 2009, 2374, 2739, 3104),
                     labels=date_lab1) +
  theme(axis.title.y = element_text(size = 21)) +
  theme(axis.title.x = element_text(size = 21)) +
  theme(axis.text.x  = element_text(size=22, colour="#000000", angle=90), 
        axis.text.y  = element_text(size=22, colour="#000000") ) +
  ylab("Total cover (%)") + 
  xlab("Year") + 
  ylim(0,130) +
  scale_y_continuous( limits = c(0, 130), breaks = c(0, 25, 50, 75, 100), labels = c(0, 25, 50, 75, 100))+
  theme(panel.grid.minor=element_blank(), panel.grid.major=element_blank(), legend.position = "none")
supp_fig3

##### Figure 2 ##### Trends in species richness ########
model_pre <- gls(SR_native ~ Time + Intervention + Post.intervention.time + Intervention.2 + Post.intervention.2.time,
              data = org.plot4,
              correlation = corAR1(form = ~Time|Block/Plot))
summary(model_pre)

### Combining ambient and drought
plot_dat1 <- amam ## Change amam with amin, dram, or drin for all four panels
plot_dat2 <- dram

model1 <- gls(SR_native ~ Time + Intervention + Post.intervention.time + Intervention.2 + Post.intervention.2.time,
              data = plot_dat1,
              correlation = corAR1(form = ~Time|Block/Plot))

ambient <- ddply(plot_dat1, c( "Treatment", "Abreviated", "Month","Year", "Time", "Drought", "Invasion", "Intervention", "Post.intervention.time", "Intervention.2", "Post.intervention.2.time"), summarize,
                N = length(SR_native),
                mean = mean(SR_native),
                sd = sd(SR_native),
                se = sd / sqrt(N))
limits2 <- aes(ymax = mean + se, ymin = mean - se)#defines how to calculate SE or SD intervals on graphs
limits1 <- aes(ymax = mean + sd, ymin = mean - sd)
date_lab1 <- c(2014:2023)

ambient<-ambient %>% mutate(
  predictions = predictSE.gls (model1, ambient, se.fit=T)$fit,
  se = predictSE.gls (model1, ambient, se.fit=T)$se
)

model2<- gls(SR_native ~ Time + Intervention + Post.intervention.time + Intervention.2 + Post.intervention.2.time,
             data = plot_dat2,
             correlation = corAR1(form = ~Time|Block/Plot))

drought <- ddply(plot_dat2, c( "Treatment", "Abreviated", "Month","Year", "Time", "Drought", "Invasion", "Intervention", "Post.intervention.time", "Intervention.2", "Post.intervention.2.time"), summarize,
                  N = length(SR_native),
                  mean = mean(SR_native),
                  sd = sd(SR_native),
                  se = sd / sqrt(N))
limits2 <- aes(ymax = mean + se, ymin = mean - se)#defines how to calculate SE or SD intervals on graphs
limits1 <- aes(ymax = mean + sd, ymin = mean - sd)
date_lab2 <- c(2014:2023)

drought<-drought %>% mutate(
  predictions = predictSE.gls (model2, drought, se.fit=T)$fit,
  se = predictSE.gls (model2, drought, se.fit=T)$se
)

drought$status <- "Drought"
ambient$status <- "Ambient"
new <- rbind(drought, ambient)

treatment_colors <- c("AMAM" = "#97D0E4","DRAM" = "#2C7BB6","AMIN" = "#fcae91","DRIN" = "#cb181d")
treatment_labels <- c("AMAM" = "_","DRAM" = "_","AMIN" = "_","DRIN" = "_")

fig2 <- ggplot(new, aes(x= Time, y=mean, group=Treatment, color=Treatment)) + 
  theme_bw() +
  geom_rect(aes(xmin = 1290, xmax = 1430, ymin = -Inf, ymax = Inf),
            fill = "#fcae91", alpha = 0.01,
            color = NA)+
  geom_rect(aes(xmin = 2379, xmax = 2519, ymin = -Inf, ymax = Inf),
            fill = "#fcae91", alpha = 0.01,
            color = NA)+
  geom_ribbon(data = subset(new, status == "Ambient"),
              aes(ymin = predictions - (1.96*se), ymax = predictions + (1.96*se)), fill = "#4EB3D3", color= "black", alpha = 0.5)+
  geom_ribbon(data = subset(new, status == "Drought"),
              aes(ymin = predictions - (1.96*se), ymax = predictions + (1.96*se)), fill = "white", color= "black", alpha = 0.5)+
  geom_line(data = subset(new ,status == "Ambient") ,
            aes(Time, mean), color= "black")+
  geom_line(data = subset(new ,status == "Drought") ,
            aes(Time, mean), color= "black")+
  geom_line(data = subset(new, status == "Ambient"),
            aes(Time, predictions), color= "black", lty=2)+
  geom_line(data = subset(new, status == "Drought"),
            aes(Time, predictions), color= "black", lty=2)+
  geom_errorbar(limits2,width=.1, color = "black") + 
  geom_point(data = subset(new, status == "Ambient"),
             aes(Time, mean),
             shape = 21,
             fill = "#4EB3D3",
             color = "black",
             size = 3)+
  geom_point(data = subset(new, status == "Drought"),
             aes(Time, mean),
             shape = 21,
             fill = "white",
             color = "black",
             size = 3)+
  scale_x_continuous(limits = c(-179, 3104),
                     breaks = c(-179, 184, 549, 914, 1279, 1644, 2009, 2374, 2739, 3104),
                     labels=date_lab1) +
  theme(axis.title.y = element_text(size = 21)) +
  theme(axis.title.x = element_text(size = 21)) +
  theme(axis.text.x  = element_text(size=22, colour="#000000", angle=90), 
        axis.text.y  = element_text(size=22, colour="#000000") ) +
  ylab("Species richness") + 
  xlab("Date") + 
  ylim(-1,10) +
  theme(panel.grid.minor=element_blank(), panel.grid.major=element_blank(), legend.position = "none", axis.ticks.length = unit(0.25, "cm"))
fig2

########## Figure 3 ##### Trends in cover of main invaders ####
#Bothriochloa increase #(pre Fire: value = 0.027% per year, t = 1.91, df = 360, p = 0.057; Fire 1: value = 0.66% per year, t=2.43, df = 360, p= 0.016; Fire 2: value = 1.28% per year, t=2.62, df = 360, p=0.0092)
model1 <- gls(bope.perc ~ Drought + Time + Intervention + Post.intervention.time + Intervention.2 + Post.intervention.2.time,
              data = res,
              correlation = corAR1(form = ~Time|Block/Plot))
summary(model1) # Add post.intervention.times from the previous times to get total rates

#Imperata increase (Imperata accumulation increased to near its maximum level at 83% before the first fire regardless of drought (value = 15% per year, t= 10.13, df= 360, p < 0. 001) and remained near that level despite a shapr, temporary decline immediately after the first fire ( value = -135.05 per year, t = -7.44, df = 360, p < 0 .001))
model2 <- gls(imcy.perc ~ Drought + Time + Intervention + Post.intervention.time + Intervention.2 + Post.intervention.2.time,
              data = inv,
              correlation = corAR1(form = ~Time|Block/Plot))
summary(model2) # Add post.intervention.times from the previous times to get total rates

plot_dat <- amam #Change to amin, dram, or drin for the other panels

### For AMAM and DRAM (DO NOT RUN IF RUNNING AMIN OR DRIN FIRST)
plot_dat$target <- plot_dat$native.cover.perc
plot_dat$not_target <- plot_dat$bope.perc

### For AMIN and DRIN (DO NOT RUN IF RUNNING AMAM OR DRAM FIRST)
plot_dat$target <- plot_dat$native.cover.perc
plot_dat$not_target <- plot_dat$imcy.perc

model1 <- gls(target ~ Time + Intervention + Post.intervention.time + Intervention.2 + Post.intervention.2.time,
              data = plot_dat,
              correlation = corAR1(form = ~Time|Block/Plot))

native <- ddply(plot_dat, c( "Treatment", "Abreviated", "Month","Year", "Time", "Drought", "Invasion", "Intervention", "Post.intervention.time", "Intervention.2", "Post.intervention.2.time"), summarize,
                N = length(target),
                mean = mean(target),
                sd = sd(target),
                se = sd / sqrt(N))
limits2 <- aes(ymax = mean + se, ymin = mean - se)#defines how to calculate SE or SD intervals on graphs
limits1 <- aes(ymax = mean + sd, ymin = mean - sd)
date_lab1 <- c(2014:2023)

native<-native %>% mutate(
  predictions = predictSE.gls (model1, native, se.fit=T)$fit,
  se = predictSE.gls (model1, native, se.fit=T)$se
)

model2<- gls(not_target ~ Time + Intervention + Post.intervention.time + Intervention.2 + Post.intervention.2.time,
             data = plot_dat,
             correlation = corAR1(form = ~Time|Block/Plot))

invasive <- ddply(plot_dat, c( "Treatment", "Abreviated", "Month","Year", "Time", "Drought", "Invasion", "Intervention", "Post.intervention.time", "Intervention.2", "Post.intervention.2.time"), summarize,
                  N = length(not_target),
                  mean = mean(not_target),
                  sd = sd(not_target),
                  se = sd / sqrt(N))
limits2 <- aes(ymax = mean + se, ymin = mean - se)#defines how to calculate SE or SD intervals on graphs
limits1 <- aes(ymax = mean + sd, ymin = mean - sd)
date_lab2 <- c(2014:2023)

invasive<-invasive %>% mutate(
  predictions = predictSE.gls (model2, invasive, se.fit=T)$fit,
  se = predictSE.gls (model2, invasive, se.fit=T)$se
)

invasive$status <- "Invaded"
native$status <- "Native"
new <- rbind(invasive, native)

treatment_colors <- c("AMAM" = "#97D0E4","DRAM" = "#2C7BB6","AMIN" = "#fcae91","DRIN" = "#cb181d")
treatment_labels <- c("AMAM" = "_","DRAM" = "_","AMIN" = "_","DRIN" = "_")

fig3 <- ggplot(new, aes(x= Time, y=mean, group=Treatment, color=Treatment)) + 
  theme_bw() +
  geom_rect(aes(xmin = 1290, xmax = 1430, ymin = -Inf, ymax = Inf),
            fill = "#fcae91", alpha = 0.01,
            color = NA)+
  geom_rect(aes(xmin = 2379, xmax = 2519, ymin = -Inf, ymax = Inf),
            fill = "#fcae91", alpha = 0.01,
            color = NA)+
  geom_ribbon(data = subset(new, status == "Native"),
              aes(ymin = predictions - (1.96*se), ymax = predictions + (1.96*se)), fill = "#ADADAD", color= "black", alpha = 0.5)+
  geom_ribbon(data = subset(new, status == "Invaded"),
              aes(ymin = predictions - (1.96*se), ymax = predictions + (1.96*se)), fill = "#C25C27", color= "black", alpha = 0.5)+
  geom_line(data = subset(new ,status == "Native") ,
            aes(Time, mean), color= "black")+
  geom_line(data = subset(new ,status == "Invaded") ,
            aes(Time, mean), color= "black")+
  geom_line(data = subset(new, status == "Native"),
            aes(Time, predictions), color= "black", lty=2)+
  geom_line(data = subset(new, status == "Invaded"),
            aes(Time, predictions), color= "black", lty=2)+
  theme(legend.position = "none") +
  geom_errorbar(limits2,width=.1, color = "black") + 
  geom_point(data = subset(new, status == "Native"),
             aes(Time, mean),
             shape = 21,
             fill = "#ADADAD",
             color = "black",
             size = 3)+
  geom_point(data = subset(new, status == "Invaded"),
             aes(Time, mean),
             shape = 21,
             fill = "#C25C27",
             color = "black",
             size = 3)+
  scale_x_continuous(limits = c(-179, 3104),
                     breaks = c(-179, 184, 549, 914, 1279, 1644, 2009, 2374, 2739, 3104),
                     labels=date_lab1) +
  theme(axis.title.y = element_text(size = 21)) +
  theme(axis.title.x = element_text(size = 21)) +
  theme(axis.text.x  = element_text(size=22, colour="#000000", angle=90), 
        axis.text.y  = element_text(size=22, colour="#000000") ) +
  ylab("Cover dominance (%)") + 
  xlab("Date") + 
  scale_y_continuous(breaks = c(0, .25, .50, .75, 1.00),
                     labels=c(0, 25, 50, 75, 100)) +
  expand_limits(y=c(-0.1,1.1))+
  scale_color_manual( values = c(treatment_colors),
                      name=NULL,
                      labels=NULL)+
  theme(panel.grid.minor=element_blank(), panel.grid.major=element_blank(), legend.position = "none", axis.ticks.length = unit(0.25, "cm"))
fig3

##### Supplemental figure 4. Trends in Annual plants ##########

org.plot4$ANC_perc <- org.plot4$annual.native.cover/org.plot4$total.cover
org.plot4$AIC_perc <- org.plot4$annual.nonnative.cover/org.plot4$total.cover
org.plot4$NNC_perc <- org.plot4$nonannual.native.cover/org.plot4$total.cover
org.plot4$NIC_perc <- org.plot4$nonannual.nonnative.cover/org.plot4$total.cover

model1 <- gls(AIC_perc ~ Time + Intervention + Post.intervention.time + Intervention.2 + Post.intervention.2.time,
              data = res,
              correlation = corAR1(form = ~Time|Block/Plot))
summary(model1)

model1 <- gls(AIC_perc ~ Time + Intervention + Post.intervention.time + Intervention.2 + Post.intervention.2.time,
              data = inv,
              correlation = corAR1(form = ~Time|Block/Plot))
summary(model1) # These spikes briefly increased annual invader dominance from nearly 0% upto 40% (t = 12.1, df = 360, p < 0.001) and 18.5% (t = 8.05, df = 360, p < 0.001) for resident and invaded treatments, respectively 

plot_dat1 <- amam ## Change amam with amin, dram, or drin for all four panels

model1 <- gls(AIC_perc ~ Time + Intervention + Post.intervention.time + Intervention.2 + Post.intervention.2.time,
              data = plot_dat1,
              correlation = corAR1(form = ~Time|Block/Plot))

annual <- ddply(plot_dat1, c( "Treatment", "Abreviated", "Month","Year", "Time", "Drought", "Invasion", "Intervention", "Post.intervention.time", "Intervention.2", "Post.intervention.2.time"), summarize,
                 N = length(AIC_perc),
                 mean = mean(AIC_perc),
                 sd = sd(AIC_perc),
                 se = sd / sqrt(N))
limits2 <- aes(ymax = mean + se, ymin = mean - se)#defines how to calculate SE or SD intervals on graphs
limits1 <- aes(ymax = mean + sd, ymin = mean - sd)
date_lab1 <- c(2014:2023)

annual<-annual %>% mutate(
  predictions = predictSE.gls (model1, annual, se.fit=T)$fit,
  se = predictSE.gls (model1, annual, se.fit=T)$se
)

model2<- gls(NIC_perc ~ Time + Intervention + Post.intervention.time + Intervention.2 + Post.intervention.2.time,
             data = plot_dat1,
             correlation = corAR1(form = ~Time|Block/Plot))

nonannual <- ddply(plot_dat1, c( "Treatment", "Abreviated", "Month","Year", "Time", "Drought", "Invasion", "Intervention", "Post.intervention.time", "Intervention.2", "Post.intervention.2.time"), summarize,
                 N = length(NIC_perc),
                 mean = mean(NIC_perc),
                 sd = sd(NIC_perc),
                 se = sd / sqrt(N))
limits2 <- aes(ymax = mean + se, ymin = mean - se)#defines how to calculate SE or SD intervals on graphs
limits1 <- aes(ymax = mean + sd, ymin = mean - sd)
date_lab2 <- c(2014:2023)

nonannual<-nonannual %>% mutate(
  predictions = predictSE.gls (model2, nonannual, se.fit=T)$fit,
  se = predictSE.gls (model2, nonannual, se.fit=T)$se
)

annual$status <- "Annual"
nonannual$status <- "Nonannual"
new <- rbind(annual, nonannual)

fig4s <- ggplot(new, aes(x= Time, y=mean, group=Treatment, color=Treatment)) + 
  theme_bw() +
  geom_rect(aes(xmin = 1290, xmax = 1430, ymin = -Inf, ymax = Inf),
            fill = "#fcae91", alpha = 0.01,
            color = NA)+
  geom_rect(aes(xmin = 2379, xmax = 2519, ymin = -Inf, ymax = Inf),
            fill = "#fcae91", alpha = 0.01,
            color = NA)+
  geom_ribbon(data = subset(new, status == "Annual"),
              aes(ymin = predictions - (1.96*se), ymax = predictions + (1.96*se)), fill = "#4C78A8", color= "black", alpha = 0.5)+
  geom_ribbon(data = subset(new, status == "Nonannual"),
              aes(ymin = predictions - (1.96*se), ymax = predictions + (1.96*se)), fill = "#F58518", color= "black", alpha = 0.5)+
  geom_line(data = subset(new ,status == "Annual") ,
            aes(Time, mean), color= "black")+
  geom_line(data = subset(new ,status == "Nonannual") ,
            aes(Time, mean), color= "black")+
  geom_line(data = subset(new, status == "Annual"),
            aes(Time, predictions), color= "black", lty=2)+
  geom_line(data = subset(new, status == "Nonannual"),
            aes(Time, predictions), color= "black", lty=2)+
  geom_errorbar(limits2,width=.1, color = "black") + 
  geom_point(data = subset(new, status == "Annual"),
             aes(Time, mean),
             shape = 21,
             fill = "#4C78A8",
             color = "black",
             size = 3)+
  geom_point(data = subset(new, status == "Nonannual"),
             aes(Time, mean),
             shape = 21,
             fill = "#F58518",
             color = "black",
             size = 3)+
  scale_x_continuous(limits = c(-179, 3104),
                     breaks = c(-179, 184, 549, 914, 1279, 1644, 2009, 2374, 2739, 3104),
                     labels=date_lab1) +
  theme(axis.title.y = element_text(size = 21)) +
  theme(axis.title.x = element_text(size = 21)) +
  theme(axis.text.x  = element_text(size=22, colour="#000000", angle=90), 
        axis.text.y  = element_text(size=22, colour="#000000") ) +
  ylab("Cover dominance (%)") + 
  xlab("Date") + 
  scale_y_continuous(breaks = c(0, .25, .50, .75, 1.00),
                     labels=c(0, 25, 50, 75, 100)) +
  expand_limits(y=c(-0.1,1.1))+
  theme(panel.grid.minor=element_blank(), panel.grid.major=element_blank(), legend.position = "none", axis.ticks.length = unit(0.25, "cm"))
fig4s

########### Figure 4. Relationship between IMCY/BOPE and native cover ####
#### Breaking them down by fire events (Supplemental table 4) #####

org.plot3e <- org.plot3[which(org.plot3$Invasion == "Invaded"),]
org.plot3e <- org.plot3e[which(org.plot3e$Month == "July" | org.plot3e$Month== "October"),]
org.plot3e$sqrt_native <- org.plot3e$native.cover^0.5
org.plot3e$sqrt_BOPE <- org.plot3e$BOPE2^0.5

org.plot3_event1 <- org.plot3e[which(org.plot3e$Time < 1361),]
org.plot3_event2 <- org.plot3e[which(org.plot3e$Time > 1360 & org.plot3e$Time < 2450),]
org.plot3_event3 <- org.plot3e[which(org.plot3e$Time > 2449),]

model.imcy <- lmer(sqrt_native ~ IMCY + (1|Block/Plot), data = org.plot3e)
summary(model.imcy)

model.imcy1 <- lmer(sqrt_native ~ IMCY + (1|Block/Plot), data = org.plot3_event1)
summary(model.imcy1)

model.imcy2 <- lmer(sqrt_native ~ IMCY + (1|Block/Plot), data = org.plot3_event2)
summary(model.imcy2)

model.imcy3 <- lmer(sqrt_native ~ IMCY + (1|Block/Plot), data = org.plot3_event3)
summary(model.imcy3)

org.plot3_event1$Period <- "A"
org.plot3_event2$Period <- "B"
org.plot3_event3$Period <- "C"

combined <- rbind(org.plot3_event1, org.plot3_event2, org.plot3_event3)

model.compare <- lmer(sqrt_native ~ IMCY * Period + (1|Block/Plot),
                      data = combined)
summary(model.compare)

library(emmeans)
emtrends(model.compare, pairwise ~ Period, var = "IMCY")

org.plot3f <- org.plot3[which(org.plot3$Invasion == "Resident"),]
org.plot3f <- org.plot3f[which(org.plot3f$Month == "July" | org.plot3f$Month== "October"),]
org.plot3f$sqrt_native <- org.plot3f$native.cover^0.5
org.plot3f$sqrt_BOPE <- org.plot3f$BOPE2^0.5

org.plot3_event1 <- org.plot3f[which(org.plot3f$Time < 1361),]
org.plot3_event2 <- org.plot3f[which(org.plot3f$Time > 1360 & org.plot3f$Time < 2450),]
org.plot3_event3 <- org.plot3f[which(org.plot3f$Time > 2449),]

model.bope <- lmer(sqrt_native ~ sqrt_BOPE + (1|Block/Plot), data = org.plot3e)
summary(model.bope)

model.bope1 <- lmer(sqrt_native ~ sqrt_BOPE + (1|Block/Plot), data = org.plot3_event1)
summary(model.bope1)

model.bope2 <- lmer(sqrt_native ~ sqrt_BOPE + (1|Block/Plot), data = org.plot3_event2)
summary(model.bope2)

model.bope3 <- lmer(sqrt_native ~ sqrt_BOPE + (1|Block/Plot), data = org.plot3_event3)
summary(model.bope3)

org.plot3_event1$Period <- "A"
org.plot3_event2$Period <- "B"
org.plot3_event3$Period <- "C"

combined <- rbind(org.plot3_event1, org.plot3_event2, org.plot3_event3)
model.compare <- lmer(sqrt_native ~ sqrt_BOPE * Period + (1|Block/Plot),
                      data = combined)
summary(model.compare)
library(emmeans)
emtrends(model.compare, pairwise ~ Period, var = "sqrt_BOPE")

## separating by drought ##
org.plot3fa <- org.plot3[which(org.plot3$Treatment == "AMAM"),]
org.plot3fa <- org.plot3fa[which(org.plot3fa$Month == "July" | org.plot3fa$Month== "October"),]
org.plot3fa$sqrt_native <- org.plot3fa$native.cover^0.5
org.plot3fa$sqrt_BOPE <- org.plot3fa$BOPE2^0.5

org.plot3_event1a <- org.plot3fa[which(org.plot3fa$Time < 1361),]
org.plot3_event2a <- org.plot3fa[which(org.plot3fa$Time > 1360 & org.plot3fa$Time < 2450),]
org.plot3_event3a <- org.plot3fa[which(org.plot3fa$Time > 2449),]

model.bope1a <- lmer(sqrt_native ~ sqrt_BOPE + (1|Block/Plot), data = org.plot3_event1a)
summary(model.bope1a)

model.bope2a <- lmer(sqrt_native ~ sqrt_BOPE + (1|Block/Plot), data = org.plot3_event2a)
summary(model.bope2a)

model.bope3a <- lmer(sqrt_native ~ sqrt_BOPE + (1|Block/Plot), data = org.plot3_event3a)
summary(model.bope3a)

org.plot3fb <- org.plot3[which(org.plot3$Treatment == "DRAM"),]
org.plot3fb <- org.plot3fb[which(org.plot3fb$Month == "July" | org.plot3fb$Month== "October"),]
org.plot3fb$sqrt_native <- org.plot3fb$native.cover^0.5
org.plot3fb$sqrt_BOPE <- org.plot3fb$BOPE2^0.5

org.plot3_event1b <- org.plot3fb[which(org.plot3fb$Time < 1361),]
org.plot3_event2b <- org.plot3fb[which(org.plot3fb$Time > 1360 & org.plot3fb$Time < 2450),]
org.plot3_event3b <- org.plot3fb[which(org.plot3fb$Time > 2449),]

model.bope1b <- lmer(sqrt_native ~ sqrt_BOPE + (1|Block/Plot), data = org.plot3_event1b)
summary(model.bope1b)

model.bope2b <- lmer(sqrt_native ~ sqrt_BOPE + (1|Block/Plot), data = org.plot3_event2b)
summary(model.bope2b)

model.bope3b <- lmer(sqrt_native ~ sqrt_BOPE + (1|Block/Plot), data = org.plot3_event3b)
summary(model.bope3b)

org.plot3_event1a$Period <- "AA"
org.plot3_event2a$Period <- "BA"
org.plot3_event3a$Period <- "CA"
org.plot3_event1b$Period <- "AD"
org.plot3_event2b$Period <- "BD"
org.plot3_event3b$Period <- "CD"

combined <- rbind(org.plot3_event1a, org.plot3_event2a, org.plot3_event3a, org.plot3_event1b, org.plot3_event2b, org.plot3_event3b)

model.compare <- lmer(sqrt_native ~ sqrt_BOPE * Period + (1|Block/Plot),
                      data = combined)
summary(model.compare)

library(emmeans)
emtrends(model.compare, pairwise ~ Period, var = "sqrt_BOPE")

######### Supplemental figure 5. Raw cover of Bothriochloa ############
model_bope <- gls(BOPE2 ~ Drought + Time + Intervention + Post.intervention.time + Intervention.2 + Post.intervention.2.time,
              data = res,
              correlation = corAR1(form = ~Time|Block/Plot))
summary(model_bope)

model_imcy <- gls(IMCY ~ Time + Intervention + Post.intervention.time + Intervention.2 + Post.intervention.2.time,
              data = amin,
              correlation = corAR1(form = ~Time|Block/Plot))
summary(model_imcy) # To compare slopes, add "Time" and "Post.intervention.time"

plot_dat <- dram ## Change amam with dram for drought

model1 <- gls(BOPE2 ~ Time + Intervention + Post.intervention.time + Intervention.2 + Post.intervention.2.time,
              data = plot_dat,
              correlation = corAR1(form = ~Time|Block/Plot))

main_inv <- ddply(plot_dat, c( "Treatment", "Abreviated", "Month","Year", "Time", "Drought", "Invasion", "Intervention", "Post.intervention.time", "Intervention.2", "Post.intervention.2.time"), summarize,
                N = length(BOPE2),
                mean = mean(BOPE2),
                sd = sd(BOPE2),
                se = sd / sqrt(N))
limits2 <- aes(ymax = mean + se, ymin = mean - se)#defines how to calculate SE or SD intervals on graphs
limits1 <- aes(ymax = mean + sd, ymin = mean - sd)
date_lab1 <- c(2014:2023)

main_inv<-main_inv %>% mutate(
  predictions = predictSE.gls (model1, main_inv, se.fit=T)$fit,
  se = predictSE.gls (model1, main_inv, se.fit=T)$se
)

new <- main_inv

fig5s <- ggplot(new, aes(x= Time, y=mean, group=Treatment, color=Treatment)) + 
  theme_bw() +
  geom_rect(aes(xmin = 1290, xmax = 1430, ymin = -Inf, ymax = Inf),
            fill = "#fcae91", alpha = 0.01,
            color = NA)+
  geom_rect(aes(xmin = 2379, xmax = 2519, ymin = -Inf, ymax = Inf),
            fill = "#fcae91", alpha = 0.01,
            color = NA)+
  geom_ribbon(data = new,
              aes(ymin = predictions - (1.96*se), ymax = predictions + (1.96*se)), fill = "#ADADAD", color= "black", alpha = 0.5)+
  geom_line(data = new ,
            aes(Time, mean), color= "black")+
  geom_line(data = new,
            aes(Time, predictions), color= "black", lty=2)+
  geom_errorbar(limits2,width=.1, color = "black") + 
  geom_point(data = new,
             aes(Time, mean),
             shape = 21,
             fill = "#ADADAD",
             color = "black",
             size = 3)+
  scale_x_continuous(limits = c(-179, 3104),
                     breaks = c(-179, 184, 549, 914, 1279, 1644, 2009, 2374, 2739, 3104),
                     labels=date_lab1) +
  theme(axis.title.y = element_text(size = 21)) +
  theme(axis.title.x = element_text(size = 21)) +
  theme(axis.text.x  = element_text(size=22, colour="#000000", angle=90), 
        axis.text.y  = element_text(size=22, colour="#000000") ) +
  ylab("cover (%)") + 
  xlab("Year") + 
  scale_y_continuous(breaks = c(0, 25, 50, 75, 100),
                     labels=c(0, 25, 50, 75, 100)) +
  expand_limits(y=c(-10,110))+
  theme(panel.grid.minor=element_blank(), panel.grid.major=element_blank(), legend.position = "none", axis.ticks.length = unit(0.25, "cm"))
fig5s

## Imperata
plot_dat <- drin ## Change amin with drin for drought

model1 <- gls(IMCY ~ Time + Intervention + Post.intervention.time + Intervention.2 + Post.intervention.2.time,
              data = plot_dat,
              correlation = corAR1(form = ~Time|Block/Plot))

main_inv <- ddply(plot_dat, c( "Treatment", "Abreviated", "Month","Year", "Time", "Drought", "Invasion", "Intervention", "Post.intervention.time", "Intervention.2", "Post.intervention.2.time"), summarize,
                  N = length(IMCY),
                  mean = mean(IMCY),
                  sd = sd(IMCY),
                  se = sd / sqrt(N))
limits2 <- aes(ymax = mean + se, ymin = mean - se)#defines how to calculate SE or SD intervals on graphs
limits1 <- aes(ymax = mean + sd, ymin = mean - sd)
date_lab1 <- c(2013:2022)

main_inv<-main_inv %>% mutate(
  predictions = predictSE.gls (model1, main_inv, se.fit=T)$fit,
  se = predictSE.gls (model1, main_inv, se.fit=T)$se
)

new <- main_inv

fig5s <- ggplot(new, aes(x= Time, y=mean, group=Treatment, color=Treatment)) + 
  theme_bw() +
  geom_rect(aes(xmin = 1290, xmax = 1430, ymin = -Inf, ymax = Inf),
            fill = "#fcae91", alpha = 0.01,
            color = NA)+
  geom_rect(aes(xmin = 2379, xmax = 2519, ymin = -Inf, ymax = Inf),
            fill = "#fcae91", alpha = 0.01,
            color = NA)+
  geom_ribbon(data = new,
              aes(ymin = predictions - (1.96*se), ymax = predictions + (1.96*se)), fill = "#ADADAD", color= "black", alpha = 0.5)+
  geom_line(data = new ,
            aes(Time, mean), color= "black")+
  geom_line(data = new,
            aes(Time, predictions), color= "black", lty=2)+
  geom_errorbar(limits2,width=.1, color = "black") + 
  geom_point(data = new,
             aes(Time, mean),
             shape = 21,
             fill = "#ADADAD",
             color = "black",
             size = 3)+
  scale_x_continuous(limits = c(-179, 3104),
                     breaks = c(-179, 184, 549, 914, 1279, 1644, 2009, 2374, 2739, 3104),
                     labels=date_lab1) +
  theme(axis.title.y = element_text(size = 21)) +
  theme(axis.title.x = element_text(size = 21)) +
  theme(axis.text.x  = element_text(size=22, colour="#000000", angle=90), 
        axis.text.y  = element_text(size=22, colour="#000000") ) +
  ylab("cover (%)") + 
  xlab("Year") + 
  scale_y_continuous(breaks = c(0, 25, 50, 75, 100),
                     labels=c(0, 25, 50, 75, 100)) +
  expand_limits(y=c(-10,110))+
  theme(panel.grid.minor=element_blank(), panel.grid.major=element_blank(), legend.position = "none", axis.ticks.length = unit(0.25, "cm"))
fig5s

######### Supplemental figure 6. NMDS ##########
##### NMDS for all plants ####
#org.plot5 <- org.plot4 #For total
org.plot5 <- org.plot4[which(org.plot4$Invasion == "Invaded"),]  # For only invaded plots, etc
org.plot5$TreatmentYearPlot <- interaction(org.plot5$Treatment, org.plot5$Year, org.plot5$Month, org.plot5$Plot)

org.plot5[, 15:100] <- org.plot5[, 15:100] / org.plot5$total.cover #Getting dominance instead

treatment_removed <- org.plot5[,colnames(org.plot5) != "TreatmentYearPlot"]
rownames(treatment_removed) <- org.plot5$TreatmentYearPlot #########apply names for data to rownames column
NMDS<-treatment_removed

NSDMDATA_temp <- NMDS[,-c(1:14)]
NSDMDATA <- NSDMDATA_temp[,-c(87:122)] #Keeping IMCY in for now

## Separating by Native/Perennial and Native/Non-Native 
ID<-read.csv("speciesIdentifier_all_years.csv") #read in ID data

Native <- ID$species[which(ID$provenance == "Native")]
Introduced <- ID$species[which(ID$provenance == "Introduced")]
Native_Annual <- ID$species[which(ID$lifespan == "Annual" & ID$provenance == "Native")]
Native_Nonannual <- ID$species[which(ID$lifespan != "Annual" & ID$provenance == "Native")]
Introduced_Annual <- ID$species[which(ID$lifespan == "Annual" & ID$provenance == "Introduced")]
Introduced_Nonannual <- ID$species[which(ID$lifespan != "Annual" & ID$provenance == "Introduced")]

NSDMDATA_N <- NSDMDATA[, names(NSDMDATA) %in% Native]
NSDMDATA_I <- NSDMDATA[, names(NSDMDATA) %in% Introduced]
NSDMDATA_NA <- NSDMDATA[, names(NSDMDATA) %in% Native_Annual]
NSDMDATA_NN <- NSDMDATA[, names(NSDMDATA) %in% Native_Nonannual]
NSDMDATA_IA <- NSDMDATA[, names(NSDMDATA) %in% Introduced_Annual]
NSDMDATA_IN <- NSDMDATA[, names(NSDMDATA) %in% Introduced_Nonannual]

##convert to relative abundance
transformedNMDSDATA_temp <-decostand(NSDMDATA_N, method = "total") #Alter with values from above for different groups of interest
transformedNMDSDATA2 <- transformedNMDSDATA_temp[rowSums(transformedNMDSDATA_temp) > 0, ]
zero_rows<- which(rowSums(transformedNMDSDATA_temp) == 0)

transformedNMDSDATA2 <- transformedNMDSDATA2[, colSums(transformedNMDSDATA2) !=0]

#RUN NMDS
ALL<-metaMDS(transformedNMDSDATA2,k=2,trymax=1000)
#saveRDS(ALL, "no_bope_imcy_nmds.rds")

#ALL <- readRDS("NMDS_Native_adj.rds")

#create treatment, year, and plot identifier columns, should match rownames column data
if(length(zero_rows) > 0){
  org.plot5a <- org.plot5[-zero_rows,]
} else { org.plot5a <- org.plot5}

groupall<-org.plot5a$Treatment
yearall<-org.plot5a$Year
plotall<-org.plot5a$Plot

library(vegan)
data.scoresall_temp <- scores(ALL)
data.scoresall <- as.data.frame(data.scoresall_temp$sites)

data.scoresall$site <- rownames(data.scoresall)  # create a column of site names, from the rownames of data.scores
data.scoresall$Treatment <- groupall  #  add the Treatment, year and column variables created earlier
data.scoresall$year <- yearall 
data.scoresall$Plot <- plotall
data.scoresall$Invasion <- org.plot5a$Invasion
data.scoresall$Drought <- org.plot5a$Drought
data.scoresall$Block <- org.plot5a$Block

data.scoresall<- data.scoresall %>%
  mutate ( Treatment= case_when(
    Treatment== "AMAM"~"Control",
    Treatment== "AMIN"~"Invasion",
    Treatment== "DRAM"~"Drought",
    Treatment=="DRIN"~"Drought + Invasion"))

#CREATE HULLS FOR GRAPHING
DRINall14 <- data.scoresall[data.scoresall$Treatment == "Drought + Invasion" & data.scoresall$year == "2014", ][chull(data.scoresall[data.scoresall$Treatment == "Drought + Invasion"& data.scoresall$year == "2014", c("NMDS1", "NMDS2")]), ]  # hull values for Treatment A
AMINall14 <- data.scoresall[data.scoresall$Treatment == "Invasion"& data.scoresall$year == "2014", ][chull(data.scoresall[data.scoresall$Treatment == "Invasion"& data.scoresall$year == "2014", c("NMDS1", "NMDS2")]), ] 
DRAMall14 <- data.scoresall[data.scoresall$Treatment == "Drought" & data.scoresall$year == "2014", ][chull(data.scoresall[data.scoresall$Treatment == "Drought"& data.scoresall$year == "2014", c("NMDS1", "NMDS2")]), ] 
AMAMall14 <- data.scoresall[data.scoresall$Treatment == "Control" & data.scoresall$year == "2014", ][chull(data.scoresall[data.scoresall$Treatment ==  "Control"& data.scoresall$year == "2014", c("NMDS1", "NMDS2")]), ] 

DRINall15 <- data.scoresall[data.scoresall$Treatment == "Drought + Invasion" & data.scoresall$year == "2015", ][chull(data.scoresall[data.scoresall$Treatment == "Drought + Invasion"& data.scoresall$year == "2015", c("NMDS1", "NMDS2")]), ]  # hull values for Treatment A
AMINall15 <- data.scoresall[data.scoresall$Treatment == "Invasion"& data.scoresall$year == "2015", ][chull(data.scoresall[data.scoresall$Treatment == "Invasion"& data.scoresall$year == "2015", c("NMDS1", "NMDS2")]), ] 
DRAMall15 <- data.scoresall[data.scoresall$Treatment == "Drought" & data.scoresall$year == "2015", ][chull(data.scoresall[data.scoresall$Treatment == "Drought"& data.scoresall$year == "2015", c("NMDS1", "NMDS2")]), ] 
AMAMall15 <- data.scoresall[data.scoresall$Treatment == "Control" & data.scoresall$year == "2015", ][chull(data.scoresall[data.scoresall$Treatment ==  "Control"& data.scoresall$year == "2015", c("NMDS1", "NMDS2")]), ] 

DRINall16 <- data.scoresall[data.scoresall$Treatment == "Drought + Invasion" & data.scoresall$year == "2016", ][chull(data.scoresall[data.scoresall$Treatment == "Drought + Invasion"& data.scoresall$year == "2016", c("NMDS1", "NMDS2")]), ]  # hull values for Treatment A
AMINall16 <- data.scoresall[data.scoresall$Treatment == "Invasion"& data.scoresall$year == "2016", ][chull(data.scoresall[data.scoresall$Treatment == "Invasion"& data.scoresall$year == "2016", c("NMDS1", "NMDS2")]), ] 
DRAMall16 <- data.scoresall[data.scoresall$Treatment == "Drought" & data.scoresall$year == "2016", ][chull(data.scoresall[data.scoresall$Treatment == "Drought"& data.scoresall$year == "2016", c("NMDS1", "NMDS2")]), ] 
AMAMall16 <- data.scoresall[data.scoresall$Treatment == "Control" & data.scoresall$year == "2016", ][chull(data.scoresall[data.scoresall$Treatment ==  "Control"& data.scoresall$year == "2016", c("NMDS1", "NMDS2")]), ] 

DRINall17 <- data.scoresall[data.scoresall$Treatment == "Drought + Invasion" & data.scoresall$year == "2017", ][chull(data.scoresall[data.scoresall$Treatment == "Drought + Invasion"& data.scoresall$year == "2017", c("NMDS1", "NMDS2")]), ]  # hull values for Treatment A
AMINall17 <- data.scoresall[data.scoresall$Treatment == "Invasion"& data.scoresall$year == "2017", ][chull(data.scoresall[data.scoresall$Treatment == "Invasion"& data.scoresall$year == "2017", c("NMDS1", "NMDS2")]), ] 
DRAMall17 <- data.scoresall[data.scoresall$Treatment == "Drought" & data.scoresall$year == "2017", ][chull(data.scoresall[data.scoresall$Treatment == "Drought"& data.scoresall$year == "2017", c("NMDS1", "NMDS2")]), ] 
AMAMall17 <- data.scoresall[data.scoresall$Treatment == "Control" & data.scoresall$year == "2017", ][chull(data.scoresall[data.scoresall$Treatment ==  "Control"& data.scoresall$year == "2017", c("NMDS1", "NMDS2")]), ] 

DRINall18 <- data.scoresall[data.scoresall$Treatment == "Drought + Invasion" & data.scoresall$year == "2018", ][chull(data.scoresall[data.scoresall$Treatment == "Drought + Invasion"& data.scoresall$year == "2018", c("NMDS1", "NMDS2")]), ]  # hull values for Treatment A
AMINall18 <- data.scoresall[data.scoresall$Treatment == "Invasion"& data.scoresall$year == "2018", ][chull(data.scoresall[data.scoresall$Treatment == "Invasion"& data.scoresall$year == "2018", c("NMDS1", "NMDS2")]), ] 
DRAMall18 <- data.scoresall[data.scoresall$Treatment == "Drought" & data.scoresall$year == "2018", ][chull(data.scoresall[data.scoresall$Treatment == "Drought"& data.scoresall$year == "2018", c("NMDS1", "NMDS2")]), ] 
AMAMall18 <- data.scoresall[data.scoresall$Treatment == "Control" & data.scoresall$year == "2018", ][chull(data.scoresall[data.scoresall$Treatment ==  "Control"& data.scoresall$year == "2018", c("NMDS1", "NMDS2")]), ] 

DRINall19 <- data.scoresall[data.scoresall$Treatment == "Drought + Invasion" & data.scoresall$year == "2019", ][chull(data.scoresall[data.scoresall$Treatment == "Drought + Invasion"& data.scoresall$year == "2019", c("NMDS1", "NMDS2")]), ]  # hull values for Treatment A
AMINall19 <- data.scoresall[data.scoresall$Treatment == "Invasion"& data.scoresall$year == "2019", ][chull(data.scoresall[data.scoresall$Treatment == "Invasion"& data.scoresall$year == "2019", c("NMDS1", "NMDS2")]), ] 
DRAMall19 <- data.scoresall[data.scoresall$Treatment == "Drought" & data.scoresall$year == "2019", ][chull(data.scoresall[data.scoresall$Treatment == "Drought"& data.scoresall$year == "2019", c("NMDS1", "NMDS2")]), ] 
AMAMall19 <- data.scoresall[data.scoresall$Treatment == "Control" & data.scoresall$year == "2019", ][chull(data.scoresall[data.scoresall$Treatment ==  "Control"& data.scoresall$year == "2019", c("NMDS1", "NMDS2")]), ] 

DRINall20 <- data.scoresall[data.scoresall$Treatment == "Drought + Invasion" & data.scoresall$year == "2020", ][chull(data.scoresall[data.scoresall$Treatment == "Drought + Invasion"& data.scoresall$year == "2020", c("NMDS1", "NMDS2")]), ]  # hull values for Treatment A
AMINall20 <- data.scoresall[data.scoresall$Treatment == "Invasion"& data.scoresall$year == "2020", ][chull(data.scoresall[data.scoresall$Treatment == "Invasion"& data.scoresall$year == "2020", c("NMDS1", "NMDS2")]), ] 
DRAMall20 <- data.scoresall[data.scoresall$Treatment == "Drought" & data.scoresall$year == "2020", ][chull(data.scoresall[data.scoresall$Treatment == "Drought"& data.scoresall$year == "2020", c("NMDS1", "NMDS2")]), ] 
AMAMall20 <- data.scoresall[data.scoresall$Treatment == "Control" & data.scoresall$year == "2020", ][chull(data.scoresall[data.scoresall$Treatment ==  "Control"& data.scoresall$year == "2020", c("NMDS1", "NMDS2")]), ] 

DRINall21 <- data.scoresall[data.scoresall$Treatment == "Drought + Invasion" & data.scoresall$year == "2021", ][chull(data.scoresall[data.scoresall$Treatment == "Drought + Invasion"& data.scoresall$year == "2021", c("NMDS1", "NMDS2")]), ]  # hull values for Treatment A
AMINall21 <- data.scoresall[data.scoresall$Treatment == "Invasion"& data.scoresall$year == "2021", ][chull(data.scoresall[data.scoresall$Treatment == "Invasion"& data.scoresall$year == "2021", c("NMDS1", "NMDS2")]), ] 
DRAMall21 <- data.scoresall[data.scoresall$Treatment == "Drought" & data.scoresall$year == "2021", ][chull(data.scoresall[data.scoresall$Treatment == "Drought"& data.scoresall$year == "2021", c("NMDS1", "NMDS2")]), ] 
AMAMall21 <- data.scoresall[data.scoresall$Treatment == "Control" & data.scoresall$year == "2021", ][chull(data.scoresall[data.scoresall$Treatment ==  "Control"& data.scoresall$year == "2021", c("NMDS1", "NMDS2")]), ] 

DRINall22 <- data.scoresall[data.scoresall$Treatment == "Drought + Invasion" & data.scoresall$year == "2022", ][chull(data.scoresall[data.scoresall$Treatment == "Drought + Invasion"& data.scoresall$year == "2022", c("NMDS1", "NMDS2")]), ]  # hull values for Treatment A
AMINall22 <- data.scoresall[data.scoresall$Treatment == "Invasion"& data.scoresall$year == "2022", ][chull(data.scoresall[data.scoresall$Treatment == "Invasion"& data.scoresall$year == "2022", c("NMDS1", "NMDS2")]), ] 
DRAMall22 <- data.scoresall[data.scoresall$Treatment == "Drought" & data.scoresall$year == "2022", ][chull(data.scoresall[data.scoresall$Treatment == "Drought"& data.scoresall$year == "2022", c("NMDS1", "NMDS2")]), ] 
AMAMall22 <- data.scoresall[data.scoresall$Treatment == "Control" & data.scoresall$year == "2022", ][chull(data.scoresall[data.scoresall$Treatment ==  "Control"& data.scoresall$year == "2022", c("NMDS1", "NMDS2")]), ] 

#combine all non_february data into dataframe for graphing
hull.dataall <- rbind(DRINall14, AMINall14, DRAMall14, AMAMall14,DRINall15, AMINall15, DRAMall15, AMAMall15,DRINall16, AMINall16, DRAMall16, AMAMall16, DRINall17, AMINall17, DRAMall17, AMAMall17,DRINall18, AMINall18, DRAMall18, AMAMall18,DRINall19, AMINall19, DRAMall19, AMAMall19, DRINall20, AMINall20, DRAMall20, AMAMall20, 
                      DRINall21, AMINall21, DRAMall21, AMAMall21, DRINall22, AMINall22, DRAMall22, AMAMall22)

#NSDM GRAPH

ggplot() + 
  geom_point(data=filter(data.scoresall),aes(x=NMDS1,y=NMDS2,colour=Treatment),size=2) + # add the point markers
  scale_colour_manual(values=c("Drought + Invasion" = "#D7191C", "Invasion" = "#FDAE61", "Drought"= "#2C7BB6", "Control"="#97D0E4")) +
  facet_wrap(~year)+
  geom_polygon(data=filter(hull.dataall),aes(x=NMDS1,y=NMDS2,fill=Treatment,group=Treatment),alpha=0.30)+
  scale_fill_manual(values = c("Drought + Invasion" = "#D7191C", "Invasion" = "#FDAE61", "Drought"= "#2C7BB6", "Control"="#97D0E4")) +
  coord_equal() +
  theme_bw()+
  theme(axis.text.x = element_blank(),  # remove x-axis text
        axis.text.y = element_blank(), # remove y-axis text
        axis.ticks = element_blank(),  # remove axis ticks
        axis.title.x = element_text(size=18), # remove x-axis labels
        axis.title.y = element_text(size=18), # remove y-axis labels
        panel.background = element_blank(), 
        panel.grid.major = element_blank(),  #remove major-grid labels
        panel.grid.minor = element_blank(),  #remove minor-grid labels
        plot.background = element_blank())+
  theme(strip.text.x = element_text(size = 12))

stressplot(ALL)
plot(ALL)
ordiplot(ALL)
orditorp(ALL,display="sites",col="red",air=0.01)

#NMDS stats
result1<-adonis2(formula = transformedNMDSDATA2 ~ data.scoresall$Drought*data.scoresall$year,strata=data.scoresall$Block, permutations = 999, method = "bray") 
summary(result1)

## Getting into more detail
library(vegan)

permanova_dispersion_by_year <- function(comm_matrix,
                                         metadata,
                                         year_var,
                                         treatment_var,
                                         strata_var = NULL,
                                         method = "bray",
                                         permutations = 999,
                                         return_models = FALSE) {
  
  years <- unique(metadata[[year_var]])
  
  results <- lapply(years, function(yr) {
    
    # Subset metadata
    subset_meta <- metadata[metadata[[year_var]] == yr, ]
    
    # Subset community matrix
    subset_comm <- comm_matrix[metadata[[year_var]] == yr, ]
    
    # Distance matrix
    dist_mat <- vegdist(subset_comm, method = method)
    
    # PERMANOVA
    if (!is.null(strata_var)) {
      perm <- adonis2(
        subset_comm ~ subset_meta[[treatment_var]],
        permutations = permutations,
        method = method,
        strata = subset_meta[[strata_var]]
      )
    } else {
      perm <- adonis2(
        subset_comm ~ subset_meta[[treatment_var]],
        permutations = permutations,
        method = method
      )
    }
    
    # DISPERSION
    bd <- betadisper(dist_mat, subset_meta[[treatment_var]])
    bd_test <- permutest(bd, permutations = permutations)
    
    list(
      permanova = perm,
      dispersion = bd_test,
      bd_object = bd
    )
  })
  
  # Create summary table
  summary_table <- data.frame(
    Year = years,
    PERM_R2 = sapply(results, function(x) x$permanova$R2[1]),
    PERM_p  = sapply(results, function(x) x$permanova$`Pr(>F)`[1]),
    DISP_F  = sapply(results, function(x) x$dispersion$tab$F[1]),
    DISP_p  = sapply(results, function(x) x$dispersion$tab$`Pr(>F)`[1])
  )
  
  if (return_models) {
    return(list(summary = summary_table, models = results))
  } else {
    return(summary_table)
  }
}

results_table <- permanova_dispersion_by_year(
  comm_matrix   = transformedNMDSDATA2,
  metadata      = data.scoresall,
  year_var      = "year",
  treatment_var = "Drought",
  strata_var    = "Block",
  method        = "bray",
  permutations  = 999
)

results_table