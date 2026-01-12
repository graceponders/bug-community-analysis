#Woodlands macroinvertebrate community analysis 
  #Grace January 2026 

#Community data has een collected at 4 survey points from Woodlands Drive in Noosa following a planned burn. 
#We are monitoring shifts in community assemblage in response to the burn using the Vegan package.

library(vegan)
library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)
library(ggsignif)

# Read data
bugs <- read.csv("woodlands_bugs.csv") 
com <- read.csv("cpue.csv")
veg <- read.csv("veg_comp.csv")

# 1: stacked bar charts for veg and bug communities --------------------------
#I want a two-panel stacked bar chart showing the shift in assemblage over time. 

head(com)
head(veg)

#need to make first column into rownames: I'm sure there is a quicker way to do this but this is the method I know
rownames(com) <- com$X #label rows
com <- com %>% select(-X) #remove column
rownames(veg) <- veg$X #label rows
veg <- veg %>% select(-X) #remove column 

#ggplot likes long data so reshape both: 
com_long <- com %>%
  tibble::rownames_to_column("Taxa") %>%
  pivot_longer(-Taxa, names_to = "Month", values_to = "Count") %>%
  mutate(Taxa = factor(Taxa, levels = rownames(com)),
         Month = factor(Month, levels = colnames(com))) #this line maintains my original order (phylogenetic and months)

veg_long <- veg %>%
  tibble::rownames_to_column("Taxa") %>%
  pivot_longer(-Taxa, names_to = "Month", values_to = "Count") %>%
  mutate(Taxa = factor(Taxa, levels = rownames(veg)),
          Month = factor(Month, levels = colnames(veg)))

# Plot vegetation
sbc_veg <- ggplot(veg_long, aes(x = Month, y = Count, fill = Taxa)) +
  geom_col() +
  scale_fill_viridis(discrete = TRUE, direction = -1, name = "Vegetation Taxa") +
  theme_classic() + 
  theme(axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.title.x = element_blank()) + #removing everything on the X axis as this will end up stacked
  labs(y = "% coverage", title = "a) Vegetation community")

# Plot community, stacked bar charts
sbc_com <- ggplot(com_long, aes(x = Month, y = Count, fill = Taxa)) +
  geom_col() +
  scale_fill_viridis(discrete = TRUE, direction = -1, name = "Macroinvertebrate Taxa") +
  theme_classic() + 
  theme(axis.ticks.x = element_blank(),
        axis.title.x = element_blank()) + #keep only the month labels
  labs(y = "CPUE (catch per unit effort)", title = "b) Macroinvertebrate community")

# Combine plots
sbc_veg / sbc_com + plot_layout(guides = "collect") #"guides" aligns the legends

#Save out 

# 2: Diversity metrics -------------------------------------------------------
#I'm picturing a grid of four box plots showing species richness and total abundance on the top, and shannons and simpsons DI on the bottom. 

#First, clean up the bug data
rownames(bugs) <- bugs$X #label rows
bugs <- bugs %>% select(-X) #remove column

#Vegan likes a community matrix:
bugs_mat <- t(bugs)

# Calculate diversity indices for each sample
shannon <- diversity(bugs_mat, index = "shannon")
simpson <- diversity(bugs_mat, index = "simpson")
richness <- specnumber(bugs_mat)
total_abundance <- rowSums(bugs_mat)

# Combine into dataframe
diversity_metrics <- data.frame(
  Sample = rownames(bugs_mat),
  Shannon = shannon,
  Simpson = simpson,
  Richness = richness,
  Abundance = total_abundance
)

#Add the month using the first letter of the sample name
diversity_metrics <- diversity_metrics %>%
  mutate(
    Month = recode(
      substr(Sample, 1, 1),
      P = "April",
      J = "July",
      S = "September",
      D = "December"))


# Define colors
colors <- c("April" = "#5eaa6c",
            "July" = "#6a1a62",    
            "September" = "#5a5EB8",
            "December" = "#3a89aa")  


# Plot each metric
Shannon <- ggplot(diversity_metrics, aes(x = Month, y = Shannon, color = Month)) +
  geom_boxplot() +
  geom_jitter(width = 0.2, size = 2.5, alpha = 0.6) +
  scale_color_manual(values = colors) +
  theme_classic() + theme(legend.position = "none",
                     axis.text.x = element_blank(),
                     axis.ticks.x = element_blank(),
                     axis.title.x = element_blank()) +
  labs(y = "Shannon's diversity index (H')")


Simpson <- ggplot(diversity_metrics, aes(x = Month, y = Simpson, color = Month)) +
  geom_boxplot() +
  geom_jitter(width = 0.2, size = 2.5, alpha = 0.6) +
  scale_color_manual(values = colors) +
  theme_classic() + theme(legend.position = "none",
                     axis.text.x = element_blank(),
                     axis.ticks.x = element_blank(),
                     axis.title.x = element_blank()) +
  labs(y = "Simpsons's diversity index (D-1)")


Richness <- ggplot(diversity_metrics, aes(x = Month, y = Richness, color = Month)) +
  geom_boxplot() +
  geom_jitter(width = 0.2, size = 2.5, alpha = 0.6) +
  scale_color_manual(values = colors) +
  theme_classic() + theme(legend.position = "none",
                     axis.text.x = element_blank(),
                     axis.ticks.x = element_blank(),
                     axis.title.x = element_blank())+
  labs(y = "Species richness")


Abundance <- ggplot(diversity_metrics, aes(x = Month, y = Abundance, color = Month)) +
  geom_boxplot() +
  geom_jitter(width = 0.2, size = 2.5, alpha = 0.6) +
  scale_color_manual(values = colors) +
  theme_classic() + theme(legend.position = "none",
                          axis.text.x = element_blank(),
                          axis.ticks.x = element_blank(),
                          axis.title.x = element_blank())+
  labs(y = "Total abundance")


#View all 4 
#In the past I've used par(mfrow) but more recently I've found patchwork easier. 

(Richness | Abundance) /
  (Shannon | Simpson)


# 3: AMOVA for significance --------------------------------------------------

#Significance test using Kruskal–Wallis chi-squared test (non-parametric analogue of one-way ANOVA)
kruskal.test(Abundance ~ Month, data = diversity_metrics)
kruskal.test(Richness ~ Month, data = diversity_metrics)
kruskal.test(Shannon ~ Month, data = diversity_metrics)
kruskal.test(Simpson ~ Month, data = diversity_metrics)

#As expected from looking at the box plots - only Abundance has a highly significance value (Kruskal-Wallis chi-squared = 18.641, df = 3, p-value = 0.0003243)
#Richness nearly significant: (Kruskal-Wallis chi-squared = 6.879, df = 3, p-value = 0.07586)
#Shannon non-significant (Kruskal-Wallis chi-squared = 2.433, df = 3, p-value = 0.4875)
#Simpson non-significant (Kruskal-Wallis chi-squared = 2.9814, df = 3, p-value = 0.3945)

#Pairwise significance using Benjamini-Hochberg p-value correction
dunnTest(Abundance ~ Month, data = diversity_metrics, method = "bh")

#Signicant values: 
            #     Abundance December - September - 0.0004
            #     Abundance July - September - 0.003

#Add these to the plots using ggsignif: 
Abundance <- Abundance +
  geom_signif(
    comparisons = list(
      c("December", "September"),
      c("July", "September")),
    annotations = c("***", "**"),
    y_position = c( max(diversity_metrics$Abundance) + 1,
                    max(diversity_metrics$Abundance) + 3))


#Grid
(Richness | Abundance) /
  (Shannon | Simpson)

# 4: Lastly, nMDS to visualise distribution -------------------------------------------------------

# NMDS using Bray-Curtis dissimilarity
nmds <- metaMDS(bugs_mat, distance = "bray", k = 2, trymax = 100)
nmds

# Extract scores
scores <- as.data.frame(scores(nmds, display = "sites"))
scores$Site <- rownames(scores)

# Extract site
scores$Month <- substr(scores$Site, 1, 1)

#define colours/labels for plotting (I should be able to use the same labels as before but the matrix is difficult so I'm just making new ones)
months <- c("P" = "April (pre-burn)",
                 "J" = "July (2 weeks post burn)", 
                 "S" = "September (6 weeks post burn)",
                 "D" = "December (20 weeks post burn)")

col <- c("P" = "#5eaa6c",
            "J" = "#6a1a62",    
            "S" = "#5a5EB8",
            "D" = "#3a89aa")  

# Plot nMDS
ggplot(scores, aes(x = NMDS1, y = NMDS2, color = Month)) +
  geom_point(size = 5) +
  stat_ellipse(level = 0.95, linetype = 2) +
  scale_color_manual(values = col, 
                     labels = months) +
  theme_classic() 

#Done!