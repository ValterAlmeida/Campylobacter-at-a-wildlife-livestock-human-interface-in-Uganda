library(ggplot2)
library(dplyr)
library(scales)  # for percent_format

# Load and prepare data
data <- read.csv("/Users/valter/Downloads/R/Campy_Nat/Infans_age.csv") %>%
  rename(abundance = Candidatus.Campylobacter.infans) %>%
  mutate(
    positive = ifelse(abundance > 0, 1, 0),
    age_group = case_when(
      Age >= 5 & Age <= 14 ~ "Children",
      Age >= 15 & Age <= 19 ~ "Adolescents",
      Age >= 20 & Age <= 39 ~ "Young Adults",
      Age >= 40 & Age <= 59 ~ "Middle-aged Adults",
      Age >= 60 ~ "Older Adults",
      TRUE ~ NA_character_
    ) %>% factor(levels = c("Children", "Adolescents", "Young Adults", 
                            "Middle-aged Adults", "Older Adults"))
  ) %>%
  filter(!is.na(age_group))

# Convert abundance to relative abundance (%) of the full dataset total
total_abundance <- sum(data$abundance, na.rm = TRUE)
data <- data %>%
  mutate(
    relative_abundance = (abundance / total_abundance) * 100
  )

# 1. Prevalence by age group with 95% CIs
prev_data <- data %>%
  group_by(age_group) %>%
  summarise(
    n = n(),
    positives = sum(positive)
  ) %>%
  rowwise() %>%
  mutate(
    binom = list(binom.test(positives, n)),
    prevalence = positives / n,
    lower = binom$conf.int[1],
    upper = binom$conf.int[2]
  ) %>%
  ungroup()

# Plot prevalence by age group
ggplot(prev_data, aes(x = age_group, y = prevalence)) +
  geom_point(size = 3) +
  geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.2) +
  labs(title = "Prevalence by Age Group",
       x = "Age Group", y = "Prevalence") +
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  theme_minimal()

# 2. Logistic regression: Presence ~ Age
glm_model <- glm(positive ~ Age, data = data, family = binomial)
summary(glm_model)

# Predict probabilities
data$predicted_prob <- predict(glm_model, type = "response")

# Plot logistic regression curve
ggplot(data, aes(x = Age, y = positive)) +
  geom_jitter(height = 0.05, width = 0.5, alpha = 0.3) +
  geom_line(aes(y = predicted_prob), color = "red", size = 1.2) +
  labs(title = "Probability of Presence vs Age",
       x = "Age", y = "Presence (1 = Positive)") +
  theme_minimal()

# WRONG RELATIVE ABUNDANCE PERCENTAGES 3. Linear regression: Relative Abundance (%) ~ Age (positive cases only) - WRONG RELATIVE ABUNDANCE PERCENTAGES
positive_data <- data %>% filter(positive == 1)

lm_model <- lm(relative_abundance ~ Age, data = positive_data)
summary(lm_model)

#Predictions for plotting
newdata <- data.frame(Age = seq(min(positive_data$Age), max(positive_data$Age), length.out = 100))
pred <- predict(lm_model, newdata, se.fit = TRUE)
newdata <- newdata %>%
  mutate(
    fit = pred$fit,
    se = pred$se.fit,
    lower = fit - 1.96 * se,
    upper = fit + 1.96 * se
  )

 #Plot abundance vs age (linear, relative abundance)
 ggplot(positive_data, aes(x = Age, y = relative_abundance)) +
  geom_jitter(width = 0.5, height = 0.1, alpha = 0.5) +
  geom_line(data = newdata, aes(x = Age, y = fit), 
            color = "blue", size = 1.2, inherit.aes = FALSE) +
  geom_ribbon(data = newdata, aes(x = Age, ymin = lower, ymax = upper), 
              fill = "blue", alpha = 0.2, inherit.aes = FALSE) +
  labs(title = "Relative Abundance of Candidatus Campylobacter infans vs Age",
       x = "Age", y = "Relative Abundance (%)") +
  scale_y_continuous(labels = function(x) paste0(x, "%")) +
  theme_minimal()


## Statistics:

kruskal.test(relative_abundance ~ age_group, data = positive_data)

pairwise.wilcox.test(positive_data$relative_abundance, positive_data$age_group, p.adjust.method = "BH")

aov_model <- aov(relative_abundance ~ age_group, data = positive_data)
summary(aov_model)

TukeyHSD(aov_model)

glm_model <- glm(relative_abundance ~ age_group, data = positive_data, family = gaussian())
summary(glm_model)

library(betareg)
# Convert to proportion (if needed)
positive_data$rel_abund_prop <- positive_data$relative_abundance / 100

beta_model <- betareg(rel_abund_prop ~ age_group, data = positive_data)
summary(beta_model)

## PLOTS

library(ggplot2)
library(scales)

ggplot(prev_data, aes(x = age_group, y = prevalence)) +
  geom_point(size = 4, shape = 21, fill = "#4B0082", color = "white", stroke = 1) +  # darker purple (indigo)
  geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.2, color = "#4B0082", linewidth = 1) +
  labs(
    x = "Age Group",
    y = "Prevalence (95% CI)"
  ) +
  scale_y_continuous(
    labels = percent_format(accuracy = 1),
    expand = expansion(mult = c(0, 0.1))
  ) +
  theme_classic(base_size = 14) +
  theme(
    text = element_text(family = "Arial", color = "black"),
    axis.title = element_text(face = "bold"),
    axis.text = element_text(color = "black"),
    axis.text.x = element_text(angle = 0, hjust = 0.5),  # horizontal labels
    panel.grid.major.y = element_line(color = "grey90", linewidth = 0.2),
    plot.margin = unit(c(1, 1, 1, 1), "cm")
  )


## PLOT 2

library(ggplot2)
library(dplyr)

# Assuming you have this transformation somewhere before plotting
data <- data %>%
  mutate(
    positive = ifelse(abundance > 0, 1, 0),
    age_group = case_when(
      Age >= 5 & Age <= 14 ~ "Children",
      Age >= 15 & Age <= 19 ~ "Adolescents",
      Age >= 20 & Age <= 39 ~ "Young Adults",
      Age >= 40 & Age <= 59 ~ "Middle-aged Adults",
      Age >= 60 ~ "Older Adults",
      TRUE ~ NA_character_
    ) %>% factor(levels = c("Children", "Adolescents", "Young Adults", 
                            "Middle-aged Adults", "Older Adults"))
  )

# Plot
ggplot(data, aes(x = age_group, y = positive)) +
  # Grey jitter points for negatives (0)
  geom_jitter(
    data = subset(data, positive == 0),
    aes(x = age_group, y = positive),
    height = 0.05, width = 0.3,
    alpha = 0.3, color = "grey40", size = 2
  ) +
  # Purple jitter points for positives (1)
  geom_jitter(
    data = subset(data, positive == 1),
    aes(x = age_group, y = positive),
    height = 0.05, width = 0.3,
    alpha = 0.5, color = "#4B0082", size = 3
  ) +
  # Logistic regression line using mean predicted probability per age group
  stat_summary(
    aes(y = predicted_prob),
    fun = mean, geom = "line",
    color = "red", size = 1.2, group = 1
  ) +
  labs(
    x = "Age Group",
    y = "Presence (1 = Positive)"
  ) +
  theme_minimal(base_size = 16) +
  theme(
    axis.title = element_text(face = "bold"),
    axis.text.x = element_text(angle = 0, hjust = 0.5, face = "bold", color = "black"),
    axis.text.y = element_text(color = "black"),
    plot.margin = unit(c(1, 1, 1, 1), "cm")
  )


# 3

library(dplyr)

data <- data %>%
  mutate(
    positive = ifelse(abundance > 0, 1, 0),
    age_group = case_when(
      Age >= 5 & Age <= 14 ~ "Children",
      Age >= 15 & Age <= 19 ~ "Adolescents",
      Age >= 20 & Age <= 39 ~ "Young Adults",
      Age >= 40 & Age <= 59 ~ "Middle-aged Adults",
      Age >= 60 ~ "Older Adults",
      TRUE ~ NA_character_
    ) %>% factor(levels = c("Children", "Adolescents", "Young Adults", 
                            "Middle-aged Adults", "Older Adults"))
  )


ggplot(positive_data, aes(x = Age, y = relative_abundance)) +
  geom_jitter(width = 0.5, height = 0.1, alpha = 0.6, color = "#4B0082", size = 3) +  # purple points
  geom_line(data = newdata, aes(x = Age, y = fit), 
            color = "blue", size = 1.2, inherit.aes = FALSE) +
  geom_ribbon(data = newdata, aes(x = Age, ymin = lower, ymax = upper), 
              fill = "blue", alpha = 0.2, inherit.aes = FALSE) +
  labs(
    x = "Age",
    y = "Relative Abundance (%)"
  ) +
  theme_minimal(base_size = 16) +
  theme(
    axis.title = element_text(face = "bold"),
    axis.text = element_text(color = "black"),
    plot.margin = unit(c(1, 1, 1, 1), "cm")
  )

## TEST 2

library(dplyr)
library(ggplot2)

# Transform data with age_group
data <- data %>%
  mutate(
    positive = ifelse(abundance > 0, 1, 0),
    age_group = case_when(
      Age >= 5 & Age <= 14 ~ "Children",
      Age >= 15 & Age <= 19 ~ "Adolescents",
      Age >= 20 & Age <= 39 ~ "Young Adults",
      Age >= 40 & Age <= 59 ~ "Middle-aged Adults",
      Age >= 60 ~ "Older Adults",
      TRUE ~ NA_character_
    ) %>% factor(levels = c("Children", "Adolescents", "Young Adults", 
                            "Middle-aged Adults", "Older Adults"))
  )

# Filter positive data
positive_data <- data %>% filter(positive == 1)

# Fit linear model
lm_model <- lm(relative_abundance ~ Age, data = positive_data)

# Prediction data
newdata <- data.frame(Age = seq(min(positive_data$Age), max(positive_data$Age), length.out = 100))
pred <- predict(lm_model, newdata, se.fit = TRUE)
newdata <- newdata %>%
  mutate(
    fit = pred$fit,
    se = pred$se.fit,
    lower = fit - 1.96 * se,
    upper = fit + 1.96 * se
  )

# Calculate mean Age per age_group for x-axis ticks
age_group_means <- positive_data %>%
  group_by(age_group) %>%
  summarise(mean_age = mean(Age, na.rm = TRUE)) %>%
  arrange(mean_age)

# Plot
ggplot(positive_data, aes(x = Age, y = relative_abundance)) +
  geom_jitter(width = 0.5, height = 0.1, alpha = 0.6, color = "#4B0082", size = 3) +
  geom_line(data = newdata, aes(x = Age, y = fit),
            color = "blue", size = 1.2, inherit.aes = FALSE) +
  geom_ribbon(data = newdata, aes(x = Age, ymin = lower, ymax = upper),
              fill = "blue", alpha = 0.2, inherit.aes = FALSE) +
  scale_x_continuous(
    breaks = age_group_means$mean_age,
    labels = age_group_means$age_group
  ) +
  labs(
    x = "Age Group",
    y = "Relative Abundance (%)"
  ) +
  theme_minimal(base_size = 16) +
  theme(
    axis.title = element_text(face = "bold"),
    axis.text.x = element_text(face = "bold", color = "black"),
    axis.text.y = element_text(color = "black"),
    plot.margin = unit(c(1, 1, 1, 1), "cm")
  )

## TEST 3

library(dplyr)
library(ggplot2)

# Transform data with age_group
data <- data %>%
  mutate(
    positive = ifelse(abundance > 0, 1, 0),
    age_group = case_when(
      Age >= 5 & Age <= 14 ~ "Children",
      Age >= 15 & Age <= 19 ~ "Adolescents",
      Age >= 20 & Age <= 39 ~ "Young Adults",
      Age >= 40 & Age <= 59 ~ "Middle-aged Adults",
      Age >= 60 ~ "Older Adults",
      TRUE ~ NA_character_
    ) %>% factor(levels = c("Children", "Adolescents", "Young Adults", 
                            "Middle-aged Adults", "Older Adults"))
  )

# Filter positive data
positive_data <- data %>% filter(positive == 1)

# Fit linear model
lm_model <- lm(relative_abundance ~ Age, data = positive_data)

# Prediction data
newdata <- data.frame(Age = seq(min(positive_data$Age), max(positive_data$Age), length.out = 100))
pred <- predict(lm_model, newdata, se.fit = TRUE)
newdata <- newdata %>%
  mutate(
    fit = pred$fit,
    se = pred$se.fit,
    lower = fit - 1.96 * se,
    upper = fit + 1.96 * se
  )

# Calculate mean Age per age_group for x-axis ticks
age_group_means <- positive_data %>%
  group_by(age_group) %>%
  summarise(mean_age = mean(Age, na.rm = TRUE)) %>%
  arrange(mean_age)

# Plot
ggplot(positive_data, aes(x = Age, y = relative_abundance)) +
  geom_jitter(width = 0.5, height = 0.1, alpha = 0.6, color = "#4B0082", size = 3) +
  geom_line(data = newdata, aes(x = Age, y = fit),
            color = "blue", size = 1.2, inherit.aes = FALSE) +
  geom_ribbon(data = newdata, aes(x = Age, ymin = lower, ymax = upper),
              fill = "blue", alpha = 0.2, inherit.aes = FALSE) +
  scale_x_continuous(
    breaks = age_group_means$mean_age,
    labels = age_group_means$age_group,
    expand = expansion(add = c(2, 2))  # Add padding left & right
  ) +
  labs(
    x = "Age Group",
    y = "Relative Abundance (%)"
  ) +
  theme_minimal(base_size = 16) +
  theme(
    axis.title = element_text(face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1, face = "bold", color = "black"),
    axis.text.y = element_text(color = "black"),
    plot.margin = unit(c(1, 1, 1, 1), "cm")
  )

## Test 5

library(ggplot2)
library(dplyr)
library(scales)

# Subset to positive samples
positive_data <- data %>%
  filter(relative_abundance > 0)

# Get median age for each group for x-axis labels
age_ticks <- positive_data %>%
  group_by(age_group) %>%
  summarise(median_age = median(Age, na.rm = TRUE)) %>%
  arrange(median_age)

# Linear model for ribbon
lm_model <- lm(relative_abundance ~ Age, data = positive_data)
newdata <- data.frame(Age = seq(min(positive_data$Age),
                                max(positive_data$Age), length.out = 100))
pred <- predict(lm_model, newdata, se.fit = TRUE)
newdata$fit <- pred$fit
newdata$lower <- pred$fit - 1.96 * pred$se.fit
newdata$upper <- pred$fit + 1.96 * pred$se.fit

# Plot
ggplot(positive_data, aes(x = Age, y = relative_abundance)) +
  geom_jitter(width = 0.5, height = 0.3, color = "#4B0082", size = 3, alpha = 0.6) +
  geom_ribbon(data = newdata, aes(x = Age, ymin = lower, ymax = upper), fill = "blue", alpha = 0.2, inherit.aes = FALSE) +
  geom_line(data = newdata, aes(x = Age, y = fit), color = "blue", size = 1.2, inherit.aes = FALSE) +
  scale_x_continuous(
    breaks = age_ticks$median_age,
    labels = age_ticks$age_group,
    expand = expansion(add = c(2, 2))
  ) +
  scale_y_continuous(labels = percent_format(scale = 1)) +
  labs(x = "Age Group", y = "Relative Abundance (%)") +
  theme_minimal(base_size = 16) +
  theme(
    axis.title   = element_text(face = "bold"),
    axis.text.x  = element_text(angle = 45, hjust = 1, face = "bold"),
    axis.text.y  = element_text(color = "black"),
    plot.margin  = margin(1, 1, 1, 1, unit = "cm")
  )

