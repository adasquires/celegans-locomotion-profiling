library(multcompView)
library(ggplot2)
library(dplyr)
library(pracma)
library(signal)

anova <- aov(freq ~ placement, data=SR_V)
tukey <- TukeyHSD(anova)
Tk <- group_by(SR_V, placement) %>%
  summarize(mean=mean(freq), quant=quantile(freq, probs=0.75)) %>%
  arrange(desc(mean))

cld <- multcompLetters4(anova, tukey)
print(cld)
cld <- as.data.frame.list(cld$placement)
print(cld)
Tk$cld <- cld$Letters

plot <- ggplot(SR_V, aes(x=placement, y = freq, group = placement)) + 
  geom_point(cex=1.5, pch=1.0, position=position_jitter(w=0,h=0)) +
  stat_summary(fun.data = 'mean_se', geom='errorbar', width=0.2) +
  stat_summary(fun.data = 'mean_se', geom='pointrange') +
  geom_point(data=SR_V, aes(x=placement, y=freq)) +
  labs(title="Harmonics across simulations",
       x = "Food placement",
       y = "Frequency (Hz)") + 
  scale_x_discrete(labels = c("Dorsal (up gradient)", "Dorsal (down gradient)", "None", 
                              "Ventral (down gradient)", "Ventral (up gradient)")) +
  geom_text(data=Tk, aes(x=placement, y=quant, label=cld), size=3, vjust=-1, hjust=-1)

plot

summary_data <- SMDD %>%
  group_by(sector, direction) %>%
  summarise(
    mean_freq = mean(freq, na.rm = TRUE),
    se_freq = sd(freq, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

t_tests <- SMDD %>%
  group_by(sector) %>%
  summarise(
    p = tryCatch(t.test(freq ~ direction)$p.value, error = function(e) NA),
    .groups = "drop"
  ) %>%
  mutate(
    label = case_when(
      p < 0.001 ~ "***",
      p < 0.01  ~ "**",
      p < 0.05  ~ "*",
      TRUE      ~ " "
    ),
    y.position = max(SMDD$freq, na.rm = TRUE) * 1.05
  )

plot <- ggplot(summary_data, aes(x = factor(sector), y = mean_freq, color = direction)) +
  geom_point(stat = "identity", position = position_dodge(width = 0.8)) +
  geom_point(data=SMDD, aes(x = sector, y = freq, color=direction), 
             cex=1.5, pch=1.0, position=position_jitter(w=0.1,h=0)) + 
  geom_errorbar(
    aes(
      ymin = mean_freq - se_freq,
      ymax = mean_freq + se_freq,
      color = direction 
    ),
    position = position_dodge(width = 0.8),
    width = 0.2) + 
  scale_fill_manual(values = c("up" = "lightpink1", "down" = "darkseagreen3")) +
  scale_color_manual(values = c("up" = "lightpink1", "down" = "darkseagreen3")) +
  
  geom_text(
    data = t_tests,
    aes(x = factor(sector), y = y.position, label = label),
    inherit.aes = FALSE,
    color = "seashell",
    size = 10,
    vjust = 2,
    hjust= 0.5
  ) +
  geom_text(
    data = Tk,
    aes(x = sector, y = quant, label = cld),
    inherit.aes = FALSE,
    size = 4,
    vjust = 5,
    hjust = 0.5,
    color = "seashell"
  ) + 
  labs(
    title = "SMDD output",
    x = "Sector",
    y = "Frequency (Hz)") +
  theme(
    plot.background = element_rect(fill = "grey5"),
    panel.background = element_rect(fill = "grey5", color = NA),
    panel.grid = element_line(color = "grey20"),
    plot.title = element_text(color = "seashell"),
    axis.title.x = element_text(color = "seashell"),
    axis.title.y = element_text(color = "seashell"),
    axis.text.x = element_text(color = "seashell"),
    axis.text.y = element_text(color = "seashell"),
    legend.text = element_text(color = "seashell"),
    legend.title = element_text(color = "seashell"),
    legend.background = element_rect(fill = "grey5")
  ) + ylim(0, 0.17)

plot

plot <- ggplot(velocity, aes(x=kappa, y = energy, group = placement)) + 
  geom_point(data=velocity, aes(x=kappa, y=energy, color=placement), size=3) +
  geom_line(data=velocity, aes(x=kappa, y=energy, color=placement)) + 
  scale_color_manual(values = c("dorsal" = "lightpink1", "ventral" = "darkseagreen3")) + 
  labs(title="Harmonic energy across simulations",
       x = "κ",
       y = "Energy") + 
  theme(
    plot.background = element_rect(fill="grey5"),
    panel.background = element_rect(fill="grey5", color=NA), 
    panel.grid = element_line(color="grey20"),
    plot.title = element_text(color = "seashell"),     
    axis.title.x = element_text(color = "seashell"),
    axis.title.y = element_text(color="seashell"),
    axis.text.x = element_text(color="seashell"),
    axis.text.y = element_text(color = "seashell"), 
    legend.text = element_text(color = "seashell"),
    legend.background = element_rect(fill="grey5"))

plot

fft_analysis <- function(signal, sampling_rate) {
  n <- length(signal)
  fft_result <- fft(as.numeric(signal))
  freqs <- (0:(n-1)) * (sampling_rate / n)
  amp <- Mod(fft_result) / n
  half <- 1:(n/2)
  data.frame(freq = freqs[half], amp=amp[half])
}

find_dominant_freqs <- function(fft_data, n_peaks=3) {
  peaks <- findpeaks(fft_data$amp, nups=1, ndowns=1, sortstr=TRUE)
  top_peaks <- head(peaks, n_peaks)
  dominant_freqs <- fft_data$freq[top_peaks[,2]]
  return(dominant_freqs)
}

harmonic_energy <- function(fft_data, fund_freq, n_harmonics = 3, tol = 0.2) {
  energies <- numeric(n_harmonics)
  for (h in 1:n_harmonics) {
    f_target <- fund_freq * h
    mask <- abs(fft_data$freq - f_target) < tol
    energies[h] <- sum(fft_data$amp[mask]^2)
  }
  total_energy <- sum(fft_data$amp^2)
  harmonic_ratio <- sum(energies[-1]) / total_energy  # exclude fundamental
  return(list(energy = total_energy, harmonic_ratio = harmonic_ratio))
}

plot <- ggplot(profile) + 
  geom_line(data=profile, aes(x=time, y=diversity), color="cornsilk", size=1.0) + 
  geom_line(data=profile, aes(x=time, y=fitness), color="lightblue", size=1.0) +
  labs(title = "Genetic algorithm",
       x = "Generation ",
       y = " ") + 
  theme(
    plot.background = element_rect(fill="grey5"),
    panel.background = element_rect(fill="grey5", color=NA), 
    panel.grid = element_line(color="grey20"),
    plot.title = element_text(color = "white"),     
    axis.title.x = element_text(color = "white"),
    axis.title.y = element_text(color="white"),
    axis.text.x = element_text(color="white"),
    axis.text.y = element_text(color = "white"),
    legend.text = element_text(color = "white"),
    legend.title = element_text(color="white"),
    legend.background = element_rect(fill="grey5"))
plot

plot <- ggplot(profile) + 
  geom_line(data=profile, aes(x=time, y=input), color="cornsilk", size=1.0) + 
  geom_line(data=profile, aes(x=time, y=fitness, color=conc), size=1.0) +
  scale_color_gradient(low="cyan", high="magenta", name="conc") + 
  labs(title = "Genetic algorithm",
       x = "Generation ",
       y = " ") + 
  theme(
    plot.background = element_rect(fill="grey5"),
    panel.background = element_rect(fill="grey5", color=NA), 
    panel.grid = element_line(color="grey20"),
    plot.title = element_text(color = "white"),     
    axis.title.x = element_text(color = "white"),
    axis.title.y = element_text(color="white"),
    axis.text.x = element_text(color="white"),
    axis.text.y = element_text(color = "white"),
    legend.text = element_text(color = "white"),
    legend.title = element_text(color="white"),
    legend.background = element_rect(fill="grey5"))
plot