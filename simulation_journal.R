#### Setup ####
library(randomizr)
library(tidyverse)
library(ggplot2)
library(jtools)
library(rempsyc)
library(effsize)
source("functions_journal.R")


#### Generating Samples ####
# Generating Samples with n = 1000 and replicate this 100 times
set.seed(123)
n <- 1000
reps <- 100

samples <- replicate(n= reps, rnorm(n, 0, 1)) %>% as.data.frame()


# Random Assignment
set.seed(789)
ra <- complete_ra(N = n) 
ra <- as.data.frame(ra)

# Combine data frames
data <- bind_cols(ra, samples)

# Data Manipulating 
pre_meas <- data %>%
  rowid_to_column("id") %>%
  mutate(group = case_when(
    ra == 1 ~ "treatment",
    ra == 0 ~ "control")) %>%
  mutate(id = factor(id))

names(pre_meas) <- gsub(x = names(pre_meas), pattern = "\\V", replacement = "pre")

# Pre-Measurements into long format
pre_meas_long <- pre_meas %>%
  pivot_longer(cols = starts_with("pre"), names_to = "rep", values_to = "pre") %>%
  mutate(rep = str_remove(rep, "pre")) %>%
  rowid_to_column() %>%
  rename(id_long = rowid) %>%
  mutate(id_long = factor(id_long))

rep1 <- 1:100
pre_meas_long$rep <- factor(pre_meas_long$rep, levels = unique(as.character(sort(rep1))), ordered = TRUE)

# Creating the pre_control data set
pre_control <- subset(pre_meas_long, ra == 0)

# Creating the pre_treatment data set
pre_treatment <- subset(pre_meas_long, ra == 1)

# Combining pre_control and pre_treatment
pre_measurements <- rbind(pre_control, pre_treatment) %>% 
  mutate(group = factor(group))

# Visualizing pre-measurements per group
ggplot(pre_measurements, aes(pre, color = group)) +
  geom_density() +
  theme_apa() 



#### POST-MEASUREMENTS ####
### Control Group ###
set.seed(1234)
post_control <- replicate(n = reps, rnorm(n/2, 0, 0.05)) %>% as.data.frame()
names(post_control) <- gsub(x = names(post_control), pattern = "\\V", replacement = "post")  

# Post-Measurements of the control group into long format
post_control_long <- post_control %>%
  pivot_longer(cols = starts_with("post"), names_to = "rep", values_to = "post") %>%
  mutate(rep = str_remove(rep, "post")) %>% select(-rep)

# Combining pre- and post-measurements
both_control <- bind_cols(pre_control, post_control_long)
both_control$post <- both_control$pre + both_control$post


### Treatment Group ###
### an calculating outcomes ##
## Scenario 1: Responders-Non-Responders ##
proportions <- seq(0.1, 0.9, by=0.1)

simulation_responder <- map(proportions, function(p){
  post_treatment <- pre_treatment %>%
    respond_non_respond(p)
  
  outcomes <- calc_effects(post_treatment, "responder", p)
  
  list(
    proportion = p,
    data = post_treatment,
    outcomes = outcomes
  )})

outcomes_responder <- simulation_responder %>%
  map("outcomes") %>% list_rbind()

outcomes_responder <- outcomes_responder %>% rename(proportion = x) %>%
  mutate(proportion = factor(proportion, levels = c("0.9", "0.8", "0.7", "0.6", "0.5",
                                                    "0.4", "0.3", "0.2", "0.1")))


## Scenario 2: Subpopulations ##
# Creating a df splitting pre-measurements in half by the mean
post_subpop <- pre_treatment %>% arrange(pre) %>% 
  group_by(rep) %>%
  mutate(subpopulation = factor(case_when(
    pre < mean(pre) ~ 1,
    pre > mean(pre) ~ 2
  )))

overlap <- c(6,7,8)
label <- c("large", "medium", "little")

simulation_subpopulation <- map2(overlap, label, function(o,lab){
  overlaps <- overlapping(o) %>% select(-subpopulation) %>% ungroup()
  
  outcomes <- calc_effects(overlaps, "subpopulation", lab)
  
  list(
    overlap = lab,
    data = overlaps,
    outcomes = outcomes
  )})

outcomes_subpop <- simulation_subpopulation %>%
  map("outcomes") %>% list_rbind()

outcomes_subpop <- outcomes_subpop %>% rename(overlap = x) %>%
  mutate(overlap = factor(overlap, levels = c("large", "medium", "little"), labels = c("large overlap", "medium overlap", "little overlap")))


#### OUTCOMES ####
### Scenario 1: Responder and Non-Responder ###
# Summary Cohen's d
outcomes_responder %>% filter(effectsize == "cohen") %>%
  group_by(proportion) %>%
  rename("Proportion of Responders" = proportion) %>%
  summarize(M = mean(value), SD = sd(value)) %>%
  nice_table()

# Summary Hedges' g
outcomes_responder %>% filter(effectsize == "hedge") %>%
  group_by(proportion) %>%
  rename("Proportion of Responders" = proportion) %>%
  summarize(M = mean(value), SD = sd(value)) %>%
  nice_table()

# Summary Cliff's delta
outcomes_responder %>% filter(effectsize == "cliff") %>%
  group_by(proportion) %>%
  rename("Proportion of Responders" = proportion) %>%
  summarize(M = mean(value), SD = sd(value)) %>%
  nice_table()

# Summary logVR
outcomes_responder %>% filter(effectsize == "logvr") %>%
  group_by(proportion) %>%
  rename("Proportion of Responders" = proportion) %>%
  summarize(M = mean(value), SD = sd(value)) %>%
  nice_table()

# Summary test for homogeneity of regression
outcome_responder_regression <- outcomes_responder %>% 
  filter(effectsize == "regression")

# Detection rate of the test for homogeneity of regression
outcome_responder_regression_error <- outcome_responder_regression %>%
  filter(value < 0.05) %>% count(proportion)


# Boxplot Cohen's d 
outcomes_responder %>% filter(effectsize == "cohen") %>%
  ggplot(aes(proportion, value)) +
  geom_boxplot() +
  xlab("Proportion of Responders") +
  ylab(expression("Cohen's"~italic("d"))) +
  theme_apa() +
  theme(axis.text = element_text(size=12, colour = "black")) +
  scale_y_continuous(breaks = seq(0, 3, by = 0.5))

# Boxplot Hedges' g
outcomes_responder %>% filter(effectsize == "hedge") %>%
  ggplot(aes(proportion, value)) +
  geom_boxplot() +
  xlab("Proportion of Responders") +
  ylab(expression("Hedges'"~italic("g"))) +
  theme_apa() +
  theme(axis.text = element_text(size=12, colour = "black")) +
  scale_y_continuous(breaks = seq(0, 3, by = 0.5))

# Boxplot Cliff's delta
outcomes_responder %>% filter(effectsize == "cliff") %>%
  ggplot(aes(proportion, value)) +
  geom_boxplot() +    
  xlab("Proportion of Responders") +
  ylab(expression("Cliff's"~italic("δ"))) +
  theme_apa() +
  theme(axis.text = element_text(size=12, colour = "black"))

# Boxplot logVR
outcomes_responder %>% filter(effectsize == "logvr") %>%
  ggplot(aes(proportion, value)) +
  geom_boxplot() +
  xlab("Proportion of Responders") +
  ylab(expression(~italic("logVR"))) +
  theme_apa() +
  theme(axis.text = element_text(size=12, colour = "black"))



### Scenario 2: Subpopulations ### 
# Summary Cohen's d
outcomes_subpop %>% filter(effectsize == "cohen") %>%
  group_by(overlap) %>%
  summarize(M = mean(value), SD = sd(value)) %>%
  nice_table()

# Summary Hedges' g
outcomes_subpop %>% filter(effectsize == "hedge") %>%
  group_by(overlap) %>%
  summarize(M = mean(value), SD = sd(value)) %>%
  nice_table()

# Summary Cliff's delta
outcomes_subpop %>% filter(effectsize == "cliff") %>%
  group_by(overlap) %>%
  summarize(M = mean(value), SD = sd(value)) %>%
  nice_table()

# Summary logVR
outcomes_subpop %>% filter(effectsize == "logvr") %>%
  group_by(overlap) %>%
  summarize(M = mean(value), SD = sd(value)) %>%
  nice_table()

# Summary test for homogeneity of regression
outcome_subpop_regression <- outcomes_subpop %>% 
  filter(effectsize == "regression")

# Boxplot Cohen's d
outcomes_subpop %>% filter(effectsize == "cohen") %>%
  ggplot(aes(overlap, value)) +
  geom_boxplot() +
  xlab("Degree of Overlapping") +
  ylab(expression("Cohen's" ~italic("d"))) +
  theme_apa() +
  theme(axis.text = element_text(size=12, colour = "black"))

# Boxplot Hedges' g
outcomes_subpop %>% filter(effectsize == "hedge") %>%
  ggplot(aes(overlap, value)) +
  geom_boxplot() +
  xlab("Degree of Overlapping") +
  ylab(expression("Hedges'" ~italic("g"))) +
  theme_apa() +
  theme(axis.text = element_text(size=12, colour = "black"))

# Boxplot Cliff's delta
outcomes_subpop %>% filter(effectsize == "cliff") %>%
  ggplot(aes(overlap, value)) +
  geom_boxplot() +
  xlab("Degree of Overlapping") +
  ylab(expression("Cliff's" ~italic("δ"))) +
  theme_apa() +
  theme(axis.text = element_text(size=12, colour = "black"))

# Boxplot logVR
outcomes_subpop %>% filter(effectsize == "logvr") %>%
  ggplot(aes(overlap, value)) +
  geom_boxplot() +
  xlab("Degree of Overlapping") +
  ylab(expression(~italic("logVR"))) +
  theme_apa() +
  theme(axis.text = element_text(size=12, colour = "black"))



#### Summary of the Post-Measurements ####
### Scenario 1: Responder and Non-Responder ###
summary_post_responder <- simulation_responder %>%
  map_dfr(function(x){
    x$data %>%
      summarize(
        proportion = unique(x$proportion),
        M = round(mean(post),2),
        SD = round(sd(post),2)
      )})


### Scenario 2: Subpopulations ###
summary_post_subpopulation <- simulation_subpopulation %>% 
  map_dfr(function(x){
    x$data %>% 
      summarize(
        overlap = unique(x$overlap),
        M = round(mean(post),2),
        SD = round(sd(post),2)
      )})


#### ANCOVA PLOTS ####
set.seed(1234567)
runif(n=1, min=1, max=100) #->57

### Scenario 1: Responder and Non-Responder ###
ancova_respond <- simulation_responder %>%
  map(function(x){
    bind_rows(x$data, both_control) %>%
      mutate(responder = x$proportion)}) %>% list_rbind()

ancova_respond <- ancova_respond %>%
  mutate(responder = factor(responder, levels = c(0.9,0.8,0.7,0.6,0.5,0.4,0.3,0.2,0.1))) %>%
  filter(rep == 57)

ancova_respond %>% ggplot(aes(pre, post, shape = group, color = group)) +
  geom_point(aes(alpha = ifelse(group == "treatment", 0.02, 0))) +
  geom_smooth(method = "lm", se = F, aes(color = group)) +
  xlab("Pre-Measurements") +
  ylab("Post-Measurements") +
  facet_wrap(~responder) +
  theme(panel.spacing = unit(1.2, "lines")) +
  theme_apa() +
  scale_color_manual(labels = c("Control Group", "Treatment Group"), values=c("#B2B2B2", "#BD1E3B")) +
  scale_shape_manual(labels = c("Control Group", "Treatment Group"), values = c(1, 17)) +
  theme(axis.text = element_text(size=12, colour = "black"),
        axis.line.x.top = element_line("black"),
        legend.position = "bottom",
        legend.text = element_text(size = 10)) +
  guides(alpha = "none")
ggsave("ancova_responder.png", width = 8.0, height = 5.5)


### Scenario 2: Subpopulations ### 
ancova_subpop <- simulation_subpopulation %>%
  map(function(x){
    bind_rows(x$data, both_control) %>%
      mutate(subpop = x$overlap)}) %>% list_rbind()

ancova_subpop <- ancova_subpop %>%
  mutate(subpop = factor(subpop, levels = c("large", "medium", "little"),
                         labels = c("large overlap", "medium overlap", "little overlap"))) %>%
  filter(rep == 57)

ancova_subpop %>% ggplot(aes(pre, post, shape = group, color = group)) +
  geom_point(aes(alpha = 0.02)) +
  geom_smooth(method = "lm", se = F, aes(color = group)) +
  xlab("Pre-Measurements") +
  ylab("Post-Measurements") +
  facet_wrap(~subpop) +
  theme(panel.spacing = unit(1.2, "lines")) +
  theme_apa() +
  scale_color_manual(labels = c("Control Group", "Treatment Group"), values=c("#B2B2B2", "#BD1E3B")) +
  scale_shape_manual(labels = c("Control Group", "Treatment Group"), values = c(1, 17)) +
  theme(axis.text = element_text(size=12, colour = "black"),
        axis.line.x.top = element_line("black"),
        legend.position = "bottom",
        legend.text = element_text(size = 10)) +
  guides(alpha = "none")
ggsave("ancova_subpop.png", width = 8.0, height = 3.5)



#### Plotting the differences ####
# Example 1: medium overlap in scenario 2
ancova_subpop_50 <- ancova_subpop %>% filter(subpop == "medium overlap") %>% 
  filter(group == "treatment") %>% rowwise() %>%
  mutate(diff = post-pre)
ancova_subpop_50 %>% ggplot(aes(diff)) +
  geom_histogram() +
  theme_apa() +
  geom_vline(xintercept = 0, color = "#BD1E3B", linewidth = 1) +
  geom_vline(xintercept = mean(ancova_subpop_50$diff), color = "black", linewidth = 1) +
  xlab("Difference between Post- and Pre-Measurements") +
  ylab("Count") +
  scale_y_continuous(expand = c(0, 0), limits = c(0, 260)) +
  theme(axis.text = element_text(size=12, colour = "black"),
        axis.line.x.top = element_line("black"))
ggsave("diff_plot.png", height = 3.45, width = 4.56)

# Example 2: new data
set.seed(345678)
a <- rnorm(300, -1, 1)
a <- as.data.frame(a)
b <- rnorm(700, 5, 1)
b <- as.data.frame(b) %>% rename(a = b)

ab <- rbind(a, b)
ab %>% ggplot(aes(a)) +
  geom_histogram() +
  theme_apa() +
  geom_vline(xintercept = 0, color = "#BD1E3B", linewidth = 1) +
  geom_vline(xintercept = mean(ab$a), color = "black", linewidth = 1) +
  xlab("Difference between Post- and Pre-Measurements") +
  ylab("Count") +
  scale_y_continuous(expand = c(0, 0), limits = c(0, 125)) +
  theme(axis.text = element_text(size=12, colour = "black"),
        axis.line.x.top = element_line("black"))
ggsave("diff_plot1.png", height = 3.45, width = 4.56)
