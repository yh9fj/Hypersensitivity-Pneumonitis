library(stringr)
library(ggfortify)
library(survival)
library("ggsurvfit")

library(survminer )
library(knitr)
library(dplyr)
library(ggplot2)
library(tibble)

library(cowplot)
#####################
df<-read.csv("PFF.survival.IPF.fHP..csv")
rownames(df)<-df$ssid

Time <- df$Surv_time
TFS <- df$TFS
Age<- df$Age_draw
Sex<- df$Sex
Endotype<- df$Endotype
Dx<-Endotype
 
FVCpp <- df$FVCpct_base
DLCOpp <- df$DLCOpct_Base

labs<- levels(as.factor(Dx) )

########################### KM: N-fHP L-fHP IPF  ##############
data<- cbind(Time, TFS, Dx)
data<- as.data.frame(data)

km_fit <- survfit(Surv(as.numeric(Time), as.numeric(TFS)) ~ Dx, data = data)


# Create main plot with larger fonts
main_plot <- km_fit %>%
    ggsurvplot(
        data = data,
        fun = "pct",
        linetype = c("solid", "solid", "solid"),
        pval = TRUE,
        conf.int = FALSE,
        break.x.by = 6,
        risk.table = FALSE,
        fontsize = 6,
        surv.median.line = "hv",
        ggtheme = theme_light(),
        palette = c("#8B7355", "#0072B2",  "#D55E00" ),
        legend.title = "",
        legend.labs = labs,
        
        # INCREASED FONT SIZES
        font.main = c(16, "bold", "black"),        # Title (was 12)
        font.x = c(14, "bold.italic", "black"),    # X-axis label (was 12)
        font.y = c(14, "bold.italic", "black"),    # Y-axis label (was 12)
        font.tickslab = c(12, "plain", "black")    # Axis tick numbers (was 10)
    )

print(main_plot)



### FDR
library(survminer)

data$Time<-as.numeric(data$Time)
data$TFS<-as.numeric(data$TFS)

pairwise_survdiff(Surv(Time, TFS) ~ Dx, data = data,
                  p.adjust.method = "BH")   # or "bonferroni"

# Create risk table with explicit x-axis control
risk_table_plot <- ggrisktable(km_fit, 
                              data = data, 
                              break.time.by = 6,  # Use break.time.by instead
                              xlim = c(0, 36))    # Set x-axis limits


# Combine
plot_grid(main_plot$plot, risk_table_plot, 
          ncol = 1, rel_heights = c(3, 1), align = "v")

