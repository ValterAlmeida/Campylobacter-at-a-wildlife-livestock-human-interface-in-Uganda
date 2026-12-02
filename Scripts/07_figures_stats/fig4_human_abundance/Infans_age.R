# Load the data
data <- read.csv("/Users/valter/Downloads/Kraken2/Campylobacter_QIB/Infans_age.csv")

library(dplyr)
library(ggplot2)

# Step 2: Read the data from the CSV file
data <- read.csv("/Users/valter/Downloads/Kraken2/Campylobacter_QIB/Infans_age.csv")

# Step 3: Explore the data
head(data)

# Summary statistics
summary(data)

# Check the structure of the data
str(data)

# Rename columns for easier access if needed
colnames(data) <- c("Name", "Age", "Candidatus_Campylobacter_infans")

# Step 4: Data Analysis and Visualization
# Example: Plotting Age vs Candidatus Campylobacter infans abundance
ggplot(data, aes(x = Age, y = Candidatus_Campylobacter_infans)) +
  geom_point() +
  theme_minimal() +
  labs(title = "Age vs Candidatus Campylobacter infans Abundance",
       x = "Age",
       y = "Candidatus Campylobacter infans Abundance")

# Ensure the column name is referenced correctly
data$Candidatus_Campylobacter_infans <- as.numeric(data$Candidatus_Campylobacter_infans)

# Count the positive and negative cases
positive_cases <- sum(data$Candidatus_Campylobacter_infans > 0, na.rm = TRUE)
negative_cases <- sum(data$Candidatus_Campylobacter_infans == 0, na.rm = TRUE)

# Print the results
cat("Number of positive cases:", positive_cases, "\n")
cat("Number of negative cases:", negative_cases, "\n")

### Improved plot:

library(dplyr)
library(ggplot2)

# Read and prepare data
data <- read.csv("/Users/valter/Downloads/Kraken2/Campylobacter_QIB/Infans_age.csv") %>%
  rename(C_infans = Candidatus.Campylobacter.infans) %>%
  mutate(
    C_infans = as.numeric(C_infans),
    Detection = factor(
      ifelse(C_infans > 0, "Detected", "Not detected"),
      levels = c("Not detected", "Detected")
    )
  )

# Create the plot with larger fonts
ggplot(data, aes(x = Age, y = C_infans)) +
  geom_point(
    aes(color = Detection),
    size = 8,  # Increased from 3.5
    alpha = 0.8
  ) +
  scale_color_manual(
    name = "Detection in clinical samples:",
    values = c("Detected" = "#6A0DAD", "Not detected" = "#000000"),
    guide = guide_legend(
      title.position = "top",
      override.aes = list(size = 5)  # Larger legend dots
    )
  ) +
  scale_x_continuous(
    name = "Patient age distribution (years)",
    breaks = seq(0, 70, by = 10),
    limits = c(0, 70)
  ) +
  scale_y_continuous(
    name = expression(paste(italic("C. infans"), " relative abundance (%)"))
  ) +
  theme_minimal(base_size = 24) +  # Increased from 16
  theme(
    # Axis titles
    axis.title = element_text(size = 24),  # Increased from 20
    axis.title.x = element_text(margin = margin(t = 22)),  # More space
    axis.title.y = element_text(margin = margin(r = 22), face = "bold"),
    
    # Axis text
    axis.text.x = element_text(size = 24),  # Increased from 16
    axis.text.y = element_text(size = 24),
    
    # Legend (top-left aligned)
    legend.position = "top",
    legend.justification = "left",
    legend.title = element_text(size = 26, face = "bold"),  # Larger title
    legend.text = element_text(size = 24),  # Increased from 16
    legend.spacing.x = unit(0.8, "cm"),  # More space between items
    
    # Gridlines
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank()
  )

## Stats:

# FINAL CORRECTED CODE WITH VISUALIZATION ====================================

# 1. Load Packages ------------------------------------------------------------
library(dplyr)
library(ggplot2)

# 2. Data Processing ----------------------------------------------------------
data <- read.csv("/Users/valter/Downloads/Kraken2/Campylobacter_QIB/Infans_age.csv") %>%
  select(1:3) %>%
  setNames(c("Name", "Age", "Campylobacter_infans")) %>%
  mutate(
    Age = as.numeric(Age),
    Status = ifelse(Campylobacter_infans > 0, "Positive", "Negative"),
    Age_Group = case_when(
      Age >= 5 & Age <= 14 ~ "Children",
      Age >= 15 & Age <= 19 ~ "Adolescents",
      Age >= 20 & Age <= 39 ~ "Young Adults",
      Age >= 40 & Age <= 59 ~ "Middle-aged Adults",
      Age >= 60 ~ "Older Adults",
      TRUE ~ NA_character_
    ),
    Age_Group = factor(
      Age_Group,
      levels = c("Children",
                 "Adolescents",
                 "Young Adults",
                 "Middle-aged Adults",
                 "Older Adults")
    )
  ) %>%
  filter(!is.na(Age), !is.na(Status), !is.na(Age_Group))

# 3. Statistical Analysis -----------------------------------------------------
counts <- data %>% 
  group_by(Age_Group, Status) %>% 
  tally() %>%
  mutate(Prevalence = scales::percent(n/sum(n)))

contingency_table <- table(data$Age_Group, data$Status)
fisher_result <- fisher.test(contingency_table)

# 4. Enhanced Visualization ---------------------------------------------------
prevalence_plot <- ggplot(counts, aes(x = Age_Group, y = n, fill = Status)) +
  geom_col(position = position_dodge(0.8), width = 0.7) +
  geom_text(aes(label = paste(n, " (", Prevalence, ")", sep = "")),
            position = position_dodge(0.8),
            vjust = -0.5,
            size = 4,
            color = "black") +
  scale_fill_manual(values = c("Negative" = "black", "Positive" = "#6A0DAD")) +
  labs(title = expression(paste(italic("C. infans"), " detection by age group")),
       subtitle = paste("Fisher's exact test, p =", round(fisher_result$p.value, 3)),
       x = "Age group",
       y = "Number of samples",
       fill = "Detection status") +
  theme_minimal(base_size = 18) +
  theme(
    plot.title = element_text(size = 22, face = "bold", hjust = 0.5),
    plot.subtitle = element_text(size = 18, hjust = 0.5),
    axis.title = element_text(size = 18, face = "bold"),
    axis.text = element_text(size = 16),
    legend.title = element_text(size = 18, face = "bold"),
    legend.text = element_text(size = 16),
    panel.grid.major.x = element_blank()
  ) +
  ylim(0, max(counts$n) * 1.15)

# 5. Output Results -----------------------------------------------------------
print(prevalence_plot)

cat("\n=== STATISTICAL SUMMARY ===\n")
print(addmargins(contingency_table))
cat("\nFisher's Exact Test p-value:", fisher_result$p.value, "\n")


#### New CODE from Dave (adaptation):

  library(ggplot2)
  library(dplyr)
  library(scales)
  
  # Load and prepare data -------------------------------------------------------
  data <- read.csv("/Users/valter/Downloads/R/Campy_Nat/Infans_age.csv") %>%
    rename(abundance = Candidatus.Campylobacter.infans) %>%
    mutate(
      abundance = as.numeric(abundance),
      Age = as.numeric(Age)
    ) %>%
    filter(!is.na(abundance), !is.na(Age)) %>%  # Remove missing values
    mutate(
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
  
  # Subset to positive samples --------------------------------------------------
  positive_data <- data %>% filter(abundance > 0)
  
  # Only plot if positive cases exist --------------------------------------------
  if (nrow(positive_data) > 0) {
    # Calculate median ages for x-axis labels
    age_ticks <- positive_data %>%
      group_by(age_group) %>%
      summarise(median_age = median(Age, na.rm = TRUE)) %>%
      arrange(median_age)
    
    # Create regression model (if sufficient data)
    if (nrow(positive_data) > 1) {
      lm_model <- lm(abundance ~ Age, data = positive_data)
      newdata <- data.frame(Age = seq(min(positive_data$Age), 
                                      max(positive_data$Age), length.out = 100))
      pred <- predict(lm_model, newdata, se.fit = TRUE)
      newdata$fit <- pmax(pred$fit, 0)  # Prevent negative predictions
      newdata$lower <- pmax(pred$fit - 1.96 * pred$se.fit, 0)
      newdata$upper <- pmax(pred$fit + 1.96 * pred$se.fit, 0)
    }
    
    # Create plot ----------------------------------------------------------------
    p <- ggplot(positive_data, aes(x = Age, y = abundance)) +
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
    
    # Final styling --------------------------------------------------------------
    p <- p +
      scale_x_continuous(
        breaks = age_ticks$median_age,
        labels = age_ticks$age_group,
        expand = expansion(add = c(2, 2))
      ) +
      scale_y_continuous(
        labels = function(x) paste0(x, "%"),
        limits = c(0, max(positive_data$abundance, na.rm = TRUE) * 1.1)
      ) +
      labs(
        x = "Age Group",
        y = expression(italic("C. infans")~"relative abundance")  # Properly formatted
      ) +
      theme_minimal(base_size = 16) +
      theme(
        axis.title = element_text(face = "bold"),
        axis.text.x = element_text(
          angle = 45, 
          hjust = 1, 
          face = "bold",
          size = 14
        ),
        axis.text.y = element_text(
          color = "black",
          size = 14
        ),
        plot.margin = margin(1, 1, 1, 1, unit = "cm")
      )
    
    print(p)
    ggsave("C_infans_abundance_plot.png", plot = p, width = 10, height = 7, dpi = 300)
    
  } else {
    message("No positive cases available for plotting.")
  }
  
  