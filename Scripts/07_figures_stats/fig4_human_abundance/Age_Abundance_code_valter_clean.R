library(ggplot2)
library(dplyr)
library(scales)  # for percent_format
library(car)        # for outlierTest
library(broom)      # for tidy model results
library(ggrepel)  # for nicer text labels

# Load data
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

# Prevalence by age group with 95% CIs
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
  scale_y_continuous(labels = percent_format(accuracy = 1),
                     limits = c(0,1)) +
  theme_minimal()

# Logistic regression: Presence ~ Age
glm_model <- glm(positive ~ Age, data = data, family = binomial)
summary(glm_model)
plot(glm_model)
# Predict probabilities
data$predicted_prob <- predict(glm_model, type = "response")

# Predict and plot logistic regression with confidence intervals

newdata <- data.frame(Age = seq(min(data$Age), max(data$Age)))
data$predicted_prob <- predict(glm_model, type = "response")
newdata <- data.frame(Age = seq(min(data$Age), max(data$Age)))
pred <- predict.glm(glm_model, newdata, type = 'response',se.fit = TRUE)
newdata$fit <- pmax(pred$fit, 0)  # Prevent negative predictions
newdata$lower <- pmax(pred$fit - 1.96 * pred$se.fit, 0)
newdata$upper <- pmax(pred$fit + 1.96 * pred$se.fit, 0)

# Create plot

p <- ggplot(data, aes(x = Age, y = positive)) +
    geom_jitter(
      width = 0.5, 
      height = 0,  # Disable vertical jitter
      color = "#4B0082", 
      size = 3, 
      alpha = 0.6
    )
  
  # Add regression components if available
  if (exists("newdata")) {
    p <- p +
      geom_ribbon(
        data = newdata, 
        aes(x = Age, ymin = lower, ymax = upper),
        fill = "blue", 
        alpha = 0.2, 
        inherit.aes = FALSE
      ) +
      geom_line(
        data = newdata, 
        aes(x = Age, y = fit),
        color = "blue", 
        linewidth = 1.2, 
        inherit.aes = FALSE
      )
  }
  
print(p)

# Linear regression: Relative Abundance (%) ~ Age (positive cases only) 
positive_data <- data %>% filter(positive == 1)

summary(positive_data$abundance)
hist(positive_data$abundance, breaks = 30, main = "Histogram of abundance", xlab = "Abundance")

positive_data$ID <- 1:nrow(positive_data)

positive_data$log_abundance <- log(positive_data$abundance)
hist(positive_data$log_abundance, breaks = 30, main = "Histogram of log-abundance", xlab = "Log(Abundance)")

lm_model <- lm(log_abundance ~Age, data = positive_data)
summary(lm_model)

plot(lm_model, which = 4)  # leverage vs. Cook's distance
cooksD <- cooks.distance(lm_model)
influential <- cooksD > (4 / nrow(positive_data))  # rule of thumb

# remove and refit if needed
df_clean <- positive_data[!influential, ]
df_outliers <- positive_data[influential, ]

lm_model_clean <- lm(log_abundance ~ Age, data = df_clean)
summary(lm_model_clean)

# Create prediction data
newdata <- data.frame(Age = seq(min(df_clean$Age), max(df_clean$Age), length.out = 100))
pred <- predict(lm_model_clean, newdata = newdata, interval = "confidence")
pred_df <- cbind(newdata, as.data.frame(pred))

# Back-transform to original abundance scale
pred_df <- pred_df %>%
  mutate(
    fit = exp(fit),
    lwr = exp(lwr),
    upr = exp(upr)
  )

ggplot() +
  geom_point(data = df_clean, aes(x = Age, y = abundance), alpha = 0.5) +
  geom_line(data = pred_df, aes(x = Age, y = fit), color = "blue", size = 1) +
  geom_ribbon(data = pred_df, aes(x = Age, ymin = lwr, ymax = upr), fill = "blue", alpha = 0.2) +
  labs(x = "Age", 
       y = "Abundance", 
       title = expression("Effect of age on "*italic(Campylobacter)*" abundance")) +
  theme_minimal()

ggplot() +
  # Main points
  geom_point(data = df_clean, aes(x = Age, y = abundance), alpha = 0.5) +
  
  # Prediction ribbon and line
  geom_line(data = pred_df, aes(x = Age, y = fit), color = "blue", size = 1) +
  geom_ribbon(data = pred_df, aes(x = Age, ymin = lwr, ymax = upr), fill = "blue", alpha = 0.2) +
  
  # Outlier points (highlighted in red)
  geom_point(data = df_outliers, aes(x = Age, y = abundance), color = "red", size = 2) +
  
  # Labels for outliers
  geom_text_repel(data = df_outliers, aes(x =Age, y = abundance, label = ID), color = "red", size = 3.5) +
  
  labs(
    x = "Age", y = "Abundance",
    title = expression("Effect of age on "*italic(Campylobacter)*" abundance"),
    subtitle  = "Outliers shown") +
  theme_minimal()


## Improving plots:

## Age vs prevalence:

library(ggplot2)
library(dplyr)

# Filter data to remove NAs in Age and positive
data_clean <- data %>%
  filter(!is.na(Age), !is.na(positive))

# Create newdata for prediction starting at Age 0
newdata <- data.frame(Age = seq(0, max(data_clean$Age), length.out = 200))

# Predict with standard error
pred <- predict(glm_model, newdata, type = "response", se.fit = TRUE)

# Clamp values to [0,1]
newdata <- newdata %>%
  mutate(
    fit = pmin(pmax(pred$fit, 0), 1),
    lower = pmax(fit - 1.96 * pred$se.fit, 0),
    upper = pmin(fit + 1.96 * pred$se.fit, 1)
  )

# Plot with increased sizes
p <- ggplot(data_clean, aes(x = Age, y = positive)) +
  geom_jitter(
    aes(color = factor(positive)),
    width = 0.5, 
    height = 0.03,
    size = 5,  # Increased from 3 to 5
    alpha = 0.6
  ) +
  geom_ribbon(
    data = newdata,
    aes(x = Age, ymin = lower, ymax = upper),
    fill = "#8B0000",
    alpha = 0.2,
    inherit.aes = FALSE
  ) +
  geom_line(
    data = newdata,
    aes(x = Age, y = fit),
    color = "#8B0000",
    linewidth = 1.5,  # Slightly thicker line
    inherit.aes = FALSE
  ) +
  scale_x_continuous(
    breaks = seq(0, 70, by = 10)
  ) +
  scale_y_continuous(
    labels = scales::percent_format(),
    breaks = c(0, 0.5, 1)
  ) +
  scale_color_manual(
    values = c("0" = "gray70", "1" = "#4B0082"),
    guide = "none"
  ) +
  coord_cartesian(
    xlim = c(0, 70),
    ylim = c(0, 1)
  ) +
  labs(
    x = "Age (years)",
    y = expression(bold("Probability of ") * bold(italic("C. infans")) * bold(" detection"))
  ) +
  theme_minimal(base_size = 20) +  # Increased from 16 to 20
  theme(
    axis.title = element_text(face = "bold", size = rel(1.2)),  # Extra emphasis
    axis.text.x = element_text(face = "bold", color = "black", size = rel(1.1)),
    axis.text.y = element_text(color = "black", size = rel(1.1)),
    plot.margin = unit(c(1.5, 1.5, 1.5, 1.5), "cm")  # Increased margins
  )

print(p)


############## LATEST VERSION ? 21/01/2026 #####################################

## Age vs prevalence:

library(ggplot2)
library(dplyr)

# Filter data to remove NAs in Age and positive
data_clean <- data %>%
  filter(!is.na(Age), !is.na(positive))

# Create newdata for prediction starting at Age 0
newdata <- data.frame(
  Age = seq(0, max(data_clean$Age), length.out = 200)
)

# Predict with standard error
pred <- predict(glm_model, newdata, type = "response", se.fit = TRUE)

# Clamp values to [0, 1]
newdata <- newdata %>%
  mutate(
    fit   = pmin(pmax(pred$fit, 0), 1),
    lower = pmax(fit - 1.96 * pred$se.fit, 0),
    upper = pmin(fit + 1.96 * pred$se.fit, 1)
  )

# Plot (matched to abundance plot style)
p_prev <- ggplot(data_clean, aes(x = Age, y = positive)) +
  geom_jitter(
    aes(color = factor(positive)),
    width = 1.0,
    height = 0.03,
    size = 5,
    alpha = 0.6
  ) +
  geom_ribbon(
    data = newdata,
    aes(x = Age, ymin = lower, ymax = upper),
    fill = "#8B0000",
    alpha = 0.2,
    inherit.aes = FALSE
  ) +
  geom_line(
    data = newdata,
    aes(x = Age, y = fit),
    color = "#8B0000",
    linewidth = 1.5,
    inherit.aes = FALSE
  ) +
  scale_x_continuous(
    breaks = seq(0, 70, by = 10)
  ) +
  scale_y_continuous(
    labels = scales::percent_format(),
    breaks = c(0, 0.5, 1)
  ) +
  scale_color_manual(
    values = c("0" = "gray70", "1" = "#4B0082"),
    guide = "none"
  ) +
  coord_cartesian(
    xlim = c(0, 70),
    ylim = c(0, 1)
  ) +
  labs(
    x = "Age (years)",
    y = expression(
      bold("Probability of ") *
        bold(italic("C. infans")) *
        bold(" detection")
    )
  ) +
  theme_minimal(base_size = 20) +
  theme(
    axis.title = element_text(face = "bold", size = rel(1.2)),
    axis.title.y = element_text(margin = margin(r = 15)),
    axis.text.x = element_text(face = "bold", color = "black", size = rel(1.1)),
    axis.text.y = element_text(color = "black", size = rel(1.1)),
    plot.margin = unit(c(1.5, 1.5, 1.5, 1.5), "cm")
  )

print(p_prev)


ggsave(
  "age_prevalence_C_infans.pdf",
  plot = p_prev,
  width = 10,
  height = 10,
  units = "in",
  device = "pdf"
)


### Effect of age on C. infans abundance:

library(ggplot2)
library(dplyr)
library(ggrepel)  # For geom_text_repel

# Assuming you have:
# - df_clean (clean data)
# - df_outliers (outlier data)
# - pred_df (prediction dataframe with fit, lwr, upr)

ggplot() +
  # Main points (grey)
  geom_point(
    data = df_clean, 
    aes(x = Age, y = abundance),
    color = "gray70",
    alpha = 0.5,
    size = 5  # Increased from original 3
  ) +
  
  # Prediction ribbon and line (dark red)
  geom_ribbon(
    data = pred_df, 
    aes(x = Age, ymin = lwr, ymax = upr),
    fill = "#8B0000",
    alpha = 0.2
  ) +
  geom_line(
    data = pred_df, 
    aes(x = Age, y = fit),
    color = "#8B0000",
    linewidth = 1.5  # Thicker line
  ) +
  
  # Outlier points (purple to match previous positive color)
  geom_point(
    data = df_outliers, 
    aes(x = Age, y = abundance),
    color = "#4B0082",
    size = 4  # Increased from 2
  ) +
  
  # Labels for outliers
  geom_text_repel(
    data = df_outliers,
    aes(x = Age, y = abundance, label = ID),
    color = "#4B0082",
    size = 5,  # Increased from 3.5
    box.padding = 0.5,
    min.segment.length = 0
  ) +
  
  # Axis formatting
  scale_x_continuous(
    breaks = seq(0, 70, by = 10),
    limits = c(0, 70)
  ) +
  labs(
    x = "Age (years)",
    y = "Abundance",
    title = expression("Effect of age on "*italic("C. infans")*" abundance"),
    subtitle = "Outliers shown"
  ) +
  theme_minimal(base_size = 20) +
  theme(
    axis.title = element_text(face = "bold", size = rel(1.2)),
    axis.text.x = element_text(face = "bold", color = "black", size = rel(1.1)),
    axis.text.y = element_text(color = "black", size = rel(1.1)),
    plot.margin = unit(c(1.5, 1.5, 1.5, 1.5), "cm"),
    plot.title = element_text(face = "bold", hjust = 0.5)
  )

## Test 1

library(ggplot2)
library(dplyr)
library(ggrepel)

ggplot() +
  # Main points (purple)
  geom_point(
    data = df_clean, 
    aes(x = Age, y = abundance),
    color = "#4B0082",  # Purple color
    alpha = 0.5,
    size = 5
  ) +
  
  # Prediction ribbon and line (dark red)
  geom_ribbon(
    data = pred_df, 
    aes(x = Age, ymin = lwr, ymax = upr),
    fill = "#8B0000",
    alpha = 0.2
  ) +
  geom_line(
    data = pred_df, 
    aes(x = Age, y = fit),
    color = "#8B0000",
    linewidth = 1.5
  ) +
  
  # Outlier points (red)
  geom_point(
    data = df_outliers, 
    aes(x = Age, y = abundance),
    color = "red",  # Changed to red
    size = 4
  ) +
  
  # Labels for outliers (red)
  geom_text_repel(
    data = df_outliers,
    aes(x = Age, y = abundance, label = ID),
    color = "red",  # Changed to red
    size = 5,
    box.padding = 0.5,
    min.segment.length = 0
  ) +
  
  # Axis formatting
  scale_x_continuous(
    breaks = seq(0, 70, by = 10),
    limits = c(0, 70)
  ) +
  labs(
    x = "Age (years)",
    y = "Abundance",
    title = expression("Effect of age on "*italic("C. infans")*" abundance"),
    subtitle = "Outliers shown"
  ) +
  theme_minimal(base_size = 20) +
  theme(
    axis.title = element_text(face = "bold", size = rel(1.2)),
    axis.text.x = element_text(face = "bold", color = "black", size = rel(1.1)),
    axis.text.y = element_text(color = "black", size = rel(1.1)),
    plot.margin = unit(c(1.5, 1.5, 1.5, 1.5), "cm"),
    plot.title = element_text(face = "bold", hjust = 0.5)
  )


# Test 3

library(ggplot2)
library(dplyr)

ggplot() +
  # Main points (purple)
  geom_point(
    data = df_clean, 
    aes(x = Age, y = abundance),
    color = "#4B0082",
    alpha = 0.5,
    size = 5
  ) +
  
  # Prediction elements (dark red)
  geom_ribbon(
    data = pred_df, 
    aes(x = Age, ymin = lwr, ymax = upr),
    fill = "#8B0000",
    alpha = 0.2
  ) +
  geom_line(
    data = pred_df, 
    aes(x = Age, y = fit),
    color = "#8B0000",
    linewidth = 1.5
  ) +
  
  # Outlier points (red dots only)
  geom_point(
    data = df_outliers, 
    aes(x = Age, y = abundance),
    color = "red",
    alpha = 0.5,
    size = 5
  ) +  # Removed text labels but kept red points
  
  # Axis formatting
  scale_x_continuous(
    breaks = seq(0, 70, by = 10),
    limits = c(0, 70)
  ) +
  labs(
    x = "Age (years)",
    y = expression(
      bold("Effect of age on ") *
        bold(italic("C. infans")) *
        bold(" abundance (%)")
    ),
    subtitle = "Outliers shown (red)"
  ) +
  
  theme_minimal(base_size = 20) +
  theme(
    axis.title = element_text(face = "bold", size = rel(1.2)),
    axis.text.x = element_text(face = "bold", color = "black", size = rel(1.1)),
    axis.text.y = element_text(color = "black", size = rel(1.1)),
    plot.margin = unit(c(1.5, 1.5, 1.5, 1.5), "cm"),
    plot.title = element_text(face = "bold", hjust = 0.5)
  )

ggsave(
  "age_effect_C_infans.pdf",
  width = 14,
  height = 10,
  units = "in",
  device = "pdf"
)

############## FINAL VERSION ? 21/01/2026 ######################################



























########### Age effect in C infans abundance ###################################

library(ggplot2)
library(dplyr)

p2 <- ggplot() +
  # Main points (purple)
  geom_point(
    data = df_clean, 
    aes(x = Age, y = abundance),
    color = "#4B0082",
    alpha = 0.5,
    size = 5   # matches prevalence plot
  ) +
  
  # Prediction elements (dark red)
  geom_ribbon(
    data = pred_df, 
    aes(x = Age, ymin = lwr, ymax = upr),
    fill = "#8B0000",
    alpha = 0.2
  ) +
  geom_line(
    data = pred_df, 
    aes(x = Age, y = fit),
    color = "#8B0000",
    linewidth = 1.5  # same thickness
  ) +
  
  # Outlier points (red dots only)
  geom_point(
    data = df_outliers, 
    aes(x = Age, y = abundance),
    color = "red",
    alpha = 0.5,
    size = 5
  ) +
  
  # Axis formatting
  scale_x_continuous(
    breaks = seq(0, 70, by = 10),
    limits = c(0, 70)
  ) +
  
  labs(
    x = "Age (years)",
    y = expression(
      bold("Effect of age on ") *
        bold(italic("C. infans")) *
        bold(" abundance (%)")
    ),
    subtitle = "Outliers shown (red)"
  ) +
  
  # Theme matched to prevalence plot
  theme_minimal(base_size = 20) +
  theme(
    axis.title = element_text(face = "bold", size = rel(1.2)),
    axis.text.x = element_text(face = "bold", color = "black", size = rel(1.1)),
    axis.text.y = element_text(color = "black", size = rel(1.1)),
    axis.title.y = element_text(margin = margin(r = 15)), # prevents clipping
    plot.margin = unit(c(1.5, 1.5, 1.5, 1.5), "cm")
  )

print(p2)

ggsave(
  "age_effect_C_infans.pdf",
  plot = p2,
  width = 8,
  height = 10,
  units = "in",
  device = "pdf"
)



###################### TO MAKE PLOTS EVEN ######################################

library(ggplot2)
library(dplyr)

p2 <- ggplot() +
  # Main points (purple)
  geom_point(
    data = df_clean, 
    aes(x = Age, y = abundance),
    color = "#4B0082",
    alpha = 0.5,
    size = 5   
  ) +
  
  # Prediction elements (dark red)
  geom_ribbon(
    data = pred_df, 
    aes(x = Age, ymin = lwr, ymax = upr),
    fill = "#8B0000",
    alpha = 0.2
  ) +
  geom_line(
    data = pred_df, 
    aes(x = Age, y = fit),
    color = "#8B0000",
    linewidth = 1.5 
  ) +
  
  # Outlier points (red dots only)
  geom_point(
    data = df_outliers, 
    aes(x = Age, y = abundance),
    color = "red",
    alpha = 0.5,
    size = 5
  ) +
  
  # Axis formatting - USING COORD_CARTESIAN TO MATCH P_PREV
  scale_x_continuous(
    breaks = seq(0, 70, by = 10),
    expand = c(0, 0) # Removes padding to match typical prevalence scales
  ) +
  coord_cartesian(
    xlim = c(0, 70) # Forces the X-axis box to be exactly the same width
  ) +
  
  labs(
    x = "Age (years)",
    y = expression(
      bold("Effect of age on ") *
        bold(italic("C. infans")) *
        bold(" abundance (%)")
    ),
    subtitle = "Outliers shown (red)"
  ) +
  
  # Theme matched to prevalence plot
  theme_minimal(base_size = 20) +
  theme(
    axis.title = element_text(face = "bold", size = rel(1.2)),
    axis.text.x = element_text(face = "bold", color = "black", size = rel(1.1)),
    axis.text.y = element_text(color = "black", size = rel(1.1)),
    axis.title.y = element_text(margin = margin(r = 15)), 
    plot.margin = unit(c(1.5, 1.5, 1.5, 1.5), "cm") # Standardized margins
  )

print(p2)

# MATCHED DIMENSIONS: Changed width from 8 to 10
ggsave(
  "age_effect_C_infans2.pdf",
  plot = p2,
  width = 10,  # Now matches the prevalence plot
  height = 10,
  units = "in",
  device = "pdf"
)

