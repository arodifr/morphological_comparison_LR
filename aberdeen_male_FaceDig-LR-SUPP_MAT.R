# El diseño y la implementación del procedimiento fueron realizados
# por los autores. La optimización del código contó con asistencia de
# inteligencia artificial. Los autores verificaron que las funciones
# fueran congruentes con los fundamentos teóricos y metodológicos del análisis.
# Este código permite obtener los resultados reportados en el material suplementario


library(geomorph)
library(dplyr)
library(ggplot2)
library(patchwork)
library(tidyr)


#### TRAITS ####
# Escenario con información completa
TRAITS_FULL <- c(
  "outline",
  "cejas_forma",
  "cejas_tail",
  "cejas_size",
  "cejas_separacion",
  "ojos_forma",
  "ojos_inclinacion",
  "ojos_size",
  "ojos_separacion",
  "nariz_altura",
  "nariz_anchura",
  "philtrum_altura",
  "boca_forma",
  "boca_comisuras",
  "labios_size",
  "boca_anchura",
  "barbilla_altura"
)

# Escenarios con información reducida
TRAITS_CAP <- c(
  "outline",
  "nariz_anchura",
  "philtrum_altura",
  "boca_forma",
  "boca_comisuras",
  "labios_size",
  "boca_anchura",
  "barbilla_altura"
)

TRAITS_GLASSES <- c(
  "outline",
  "cejas_forma",
  "cejas_tail",
  "cejas_size",
  "cejas_separacion",
  "nariz_anchura",
  "philtrum_altura",
  "boca_forma",
  "boca_comisuras",
  "labios_size",
  "boca_anchura",
  "barbilla_altura"
)

TRAITS_MASK <- c(
  "cejas_forma",
  "cejas_tail",
  "cejas_size",
  "cejas_separacion",
  "ojos_forma",
  "ojos_inclinacion",
  "ojos_size",
  "ojos_separacion"
)

# Leyendo los datos
#Apuntar este directorio a donde están los archivos
slids <- read.table(file.path("./csliders_aberdeenIA.txt"), header = FALSE )
coord_raw <- read.table(file.path("./coords_aberdeenIA.txt"), header = FALSE )
clasi <- read.table( file.path("./class_aberdeenIA.txt"), header = TRUE )

colnames(coord_raw)[1] <- "ID"
datos <- clasi %>% left_join(coord_raw, by = "ID") %>% filter(sex == "M")

clasiS <- datos[, 1:4]
coordS <- datos[, 5:124]


## RASGOS FACIALES shape y size ####
n_lm <- 60
coord <- arrayspecs(coordS, p = n_lm, k = 2 )
face.gpa <- gpagen(coord, curves = slids, PrinAxes = FALSE, ProcD = TRUE )
coord.Procrus <- two.d.array(face.gpa$coords)
rownames(coord.Procrus) <- clasiS$name

## Funciones 
# Para seleccionar los landmarks de cada rasgo
get_lm <- function(coords, landmarks) {
  cols <- as.vector(
    rbind(
      2 * landmarks - 1,
      2 * landmarks
    )
  )
  coords[, cols, drop = FALSE]
}
# Para graficar las coordenadas y checar al selección
plot_GMcoords <- function(coords, dimension){
  num_lms <- dim(coords)[2]/2
  plotAllSpecimens(arrayspecs(coords, num_lms, dimension)) 
}
# Para obtener los PC scores
get_pca_scores <- function(coords, landmarks) {
  
  x <- get_lm(coords, landmarks)
  
  gpa <- gpagen(
    arrayspecs(x, ncol(x) / 2, 2)
  )
  
  pca <- gm.prcomp(gpa$coords)
  
  list(
    gpa = gpa,
    pca = pca,
    scores = as.data.frame(pca$x)
  )
}

## outline
plot_GMcoords(get_lm(coord.Procrus, c(2, 42:59)), 2)
outline_scores <- get_pca_scores(coord.Procrus, c(2, 42:59))
# shape
DFoutline <- data.frame(
  clasiS[, 1:4],
  cara = outline_scores$scores$Comp1
)

## eyes
plot_GMcoords(get_lm(coord.Procrus, 18:25), 2)
eye_scores <- get_pca_scores(coord.Procrus, 18:25)

DFeye <- data.frame(
  clasiS[, 1:4],
  forma = eye_scores$scores$Comp2,
  inclinacion = eye_scores$scores$Comp1
)

plot_GMcoords(get_lm(coord.Procrus, 22:25), 2)
eyeR_gpa <- gpagen(arrayspecs(get_lm(coord.Procrus, 18:21), 4, 2))
eyeL_gpa <- gpagen(arrayspecs(get_lm(coord.Procrus, 22:25), 4, 2))
DFeye$size <- (eyeR_gpa$Csize + eyeL_gpa$Csize)/2

## boca
plot_GMcoords(get_lm(coord.Procrus, c(3:12, 60)), 2)
mouth_scores <- get_pca_scores(coord.Procrus, c(3:12, 60))

DFmouth <- data.frame(
  clasiS[, 1:4],
  forma = mouth_scores$scores$Comp1,
  inclinacion = mouth_scores$scores$Comp2,
  size = mouth_scores$gpa$Csize
)

## cejas
plot_GMcoords(get_lm(coord.Procrus, c(26:27, 36:41)), 2)
eyebrowR_scores <- get_pca_scores(coord.Procrus, c(26:27, 36:41))
eyebrowL_gpa <- gpagen(arrayspecs(get_lm(coord.Procrus, c(29:28, 30:35)), 8, 2))

DFeyebrows <- data.frame(
  clasiS[, 1:4],
  forma = eyebrowR_scores$scores$Comp1, # rectangular gruesa o delgada
  tail = eyebrowR_scores$scores$Comp2, # cola en punta o cuadrada
  size = (eyebrowR_scores$gpa$Csize + eyebrowL_gpa$Csize)/2
)


# RASGOS FACIALES: distancias vectorizadas ####
lm_dist <- function(a, b) sqrt(rowSums((a - b)^2))
lm <- function(i) get_lm(coord.Procrus, i)
glabella <- (lm(27) + lm(29)) / 2

features <- clasiS[, 1:4]
features$outline <- DFoutline$cara
features$cejas_forma <- DFeyebrows$forma
features$cejas_tail <- DFeyebrows$tail
features$cejas_size <- DFeyebrows$size
features$cejas_separacion <- lm_dist(lm(27), lm(29))
features$ojos_forma <- DFeye$forma
features$ojos_inclinacion <- DFeye$inclinacion
features$ojos_size <- DFeye$size
features$ojos_separacion <- lm_dist(lm(18), lm(22))
features$nariz_altura <- lm_dist(glabella, lm(13))
features$nariz_anchura <- lm_dist(lm(14), lm(15))
features$philtrum_altura <- lm_dist(lm(8), lm(13))
features$boca_forma <- DFmouth$forma
features$boca_comisuras <- DFmouth$inclinacion
features$labios_size <- DFmouth$size
features$boca_anchura <- lm_dist(lm(7), lm(6))
features$barbilla_altura <- lm_dist(lm(2), lm(3))

#### FUNCIONES COMUNES ####
# Preparar índices y z-scores una sola vez. Se excluyen TODAS las
# identidades comparadas de la referencia, como en el código original.
prepare_comparisons <- function(DF_FEATURES, TRAITS) {
  stopifnot(all(c("individual", "name", TRAITS) %in% names(DF_FEATURES)),
            !anyNA(DF_FEATURES$individual))
  X <- as.matrix(DF_FEATURES[, TRAITS, drop = FALSE])
  stopifnot(is.numeric(X), all(is.finite(X)))
  ids <- unique(DF_FEATURES$individual)
  stopifnot(length(ids) >= 3)
  groups <- c(lapply(ids, function(id) id), combn(ids, 2, simplify = FALSE))
  out <- lapply(groups, function(IDS) {
    target <- which(DF_FEATURES$individual %in% IDS)
    intra <- length(IDS) == 1L
    if (intra && length(target) < 2L) return(NULL)
    ref <- X[-target, , drop = FALSE]
    mu <- colMeans(ref)
    s <- apply(ref, 2, sd)
    if (any(!is.finite(s) | s <= 0)) stop("SD de referencia inválida")
    z <- sweep(sweep(X[target, , drop = FALSE], 2, mu, "-"), 2, s, "/")
    df <- DF_FEATURES[target, , drop = FALSE]
    idx <- if (intra) t(combn(seq_along(target), 2)) else
      as.matrix(expand.grid(which(df$individual == IDS[1]),
                            which(df$individual == IDS[2])))
    pairs <- data.frame(name1 = df$name[idx[, 1]], name2 = df$name[idx[, 2]],
                        individual1 = df$individual[idx[, 1]],
                        individual2 = df$individual[idx[, 2]],
                        type = if (intra) "intra" else "inter")
    list(z = z, pair_index = idx, pairs = pairs)
  })
  Filter(Negate(is.null), out)
}

# Categorías codificadas como 1 = left, 2 = middle, 3 = right.
prepare_categories <- function(COMPARISONS, DESVEST = 1) {
  stopifnot(length(DESVEST) == 1L, is.finite(DESVEST), DESVEST > 0)
  lapply(COMPARISONS, function(g) {
    g$categories <- ifelse(g$z <= -DESVEST, 1L,
                           ifelse(g$z >= DESVEST, 3L, 2L))
    g$z <- NULL
    g
  })
}

# Cambiar únicamente a una categoría adyacente, sin reemplazo.
perturb_categories <- function(M, proportion) {
  stopifnot(length(proportion) == 1L, is.finite(proportion),
            proportion >= 0, proportion <= 1)
  n <- round(length(M) * proportion)
  if (n == 0L) return(M)
  selected <- sample.int(length(M), n)
  old <- M[selected]
  middle <- old == 2L
  new <- rep(2L, n)
  if (any(middle)) new[middle] <- sample(c(1L, 3L), sum(middle), replace = TRUE)
  M[selected] <- new
  M
}

# Una sola función de correspondencias para todos los análisis.
get_pair_matches <- function(CATEGORIES, TRAITS, perturbation = 0) {
  bind_rows(lapply(CATEGORIES, function(g) {
    M <- g$categories[, TRAITS, drop = FALSE]
    if (perturbation > 0) M <- perturb_categories(M, perturbation)
    idx <- g$pair_index
    matches <- M[idx[, 1], , drop = FALSE] == M[idx[, 2], , drop = FALSE]
    cbind(g$pairs, as.data.frame(matches))
  }))
}

# Probabilidad de correspondencia COMPLETA en los primeros k rasgos.
run_lr_analysis <- function(DF, TRAITS, weighting = "pair") {
  weighting <- match.arg(weighting, c("pair", "identity"))
  stopifnot(length(TRAITS) > 0, all(TRAITS %in% names(DF)))
  M <- as.matrix(DF[, TRAITS, drop = FALSE])
  stopifnot(is.logical(M), !anyNA(M))
  # AND acumulativo: una discrepancia impide correspondencia completa posterior.
  if (ncol(M) > 1L) for (k in 2:ncol(M)) M[, k] <- M[, k-1L] & M[, k]
  intra <- DF$type == "intra"
  inter <- DF$type == "inter"
  stopifnot(any(intra), any(inter), all(intra | inter))
  prob <- function(X, groups = NULL) {
    if (is.null(groups)) return(colMeans(X))
    sums <- rowsum(X * 1, groups, reorder = FALSE)
    counts <- rowsum(matrix(1, nrow(X), 1), groups, reorder = FALSE)
    colMeans(sweep(sums, 1, counts[, 1], "/"))
  }
  gs <- gd <- NULL
  if (weighting == "identity") {
    gs <- DF$individual1[intra]
    gd <- interaction(DF$individual1[inter], DF$individual2[inter], drop = TRUE)
  }
  Ps <- prob(M[intra, , drop = FALSE], gs)
  Pd <- prob(M[inter, , drop = FALSE], gd)
  data.frame(traits = TRAITS, n_traits = seq_along(TRAITS),
             P_same = unname(Ps), P_diff = unname(Pd),
             Ns_k = unname(colSums(M[intra, , drop = FALSE])),
             Nd_k = unname(colSums(M[inter, , drop = FALSE])),
             LR = unname(Ps / Pd))
}

#### CONFIGURACIÓN Y RESULTADO DE REFERENCIA ####
RASGOS <- TRAITS_FULL
SD_CUTOFF <- 1
SD_VALUES <- c(0.5, 1, 2)
CHANGE_LEVELS <- c(0.05, 0.10, 0.15)
N_SIM <- 100

comparisons <- prepare_comparisons(features, RASGOS)
prepared_categories <- prepare_categories(comparisons, SD_CUTOFF)
pairs_matches <- get_pair_matches(prepared_categories, RASGOS)
baseline_lr <- run_lr_analysis(pairs_matches, RASGOS)
baseline_matches <- pairs_matches

# Función de visualización común para S1 y S3.
plot_sensitivity <- function(results, variable, legend_title, colors = NULL,
                             log_lr = FALSE) {
  df <- results %>% mutate(setting = factor(.data[[variable]]))
  long <- df %>% pivot_longer(c(P_same, P_diff), names_to = "hypothesis",
                              values_to = "probability") %>%
    mutate(hypothesis = factor(hypothesis, levels = c("P_same", "P_diff"),
                               labels = c("Same individual", "Different individuals")))
  p_prob <- ggplot(long, aes(n_traits, probability, color = setting)) +
    geom_line(linewidth = 0.8) + geom_point(size = 1.5) +
    facet_wrap(~ hypothesis) + scale_y_continuous(breaks = seq(0, 1, .2)) +
    labs(y = "Probability of complete correspondence")
  df <- df %>% mutate(LR_plot = ifelse(is.finite(LR) & (!log_lr | LR > 0), LR, NA_real_))
  p_lr <- ggplot(df, aes(n_traits, LR_plot, color = setting)) +
    geom_hline(yintercept = 1, linetype = "dashed") +
    geom_line(linewidth = 0.8) + geom_point(size = 1.5) +
    labs(y = "Likelihood ratio")
  if (log_lr) p_lr <- p_lr + scale_y_log10()
  style <- function(p) {
    p <- p + scale_x_continuous(breaks = sort(unique(df$n_traits))) +
      labs(x = "Number of traits", color = legend_title) + theme_bw(base_size = 15)
    if (!is.null(colors)) p <- p + scale_color_manual(values = colors)
    p
  }
  (style(p_prob) / style(p_lr)) + plot_layout(guides = "collect") +
    plot_annotation(tag_levels = "A") & theme(legend.position = "bottom")
}

#### S1. CONSTRUCTION OF MORPHOLOGICAL CATEGORIES ####
results_cutoffs <- bind_rows(lapply(SD_VALUES, function(s) {
  result <- if (s == SD_CUTOFF) baseline_lr else {
    categories <- prepare_categories(comparisons, s)
    run_lr_analysis(get_pair_matches(categories, RASGOS), RASGOS)
  }
  mutate(result, cutoff = s)
}))
fig_S1 <- plot_sensitivity(results_cutoffs, "cutoff", "Threshold (SD)",
                           colors = c("#f1a226", "#298c8c", "#7570b3"))
print(fig_S1)
ggsave("Figure S1BIS.png", fig_S1, width = 10, height = 10, dpi = 300)

#### S2. VARIATION IN CATEGORICAL ASSIGNMENTS ####
set.seed(1)
results_perturbation <- bind_rows(lapply(CHANGE_LEVELS, function(p) {
  bind_rows(lapply(seq_len(N_SIM), function(i) {
    if (i %% 10 == 0) message("Perturbation: ", p * 100, "% | Simulation: ", i, "/", N_SIM)
    run_lr_analysis(get_pair_matches(prepared_categories, RASGOS, p), RASGOS) %>%
      mutate(proportion_changed = p, simulation = i)
  }))
}))

finite_quantile <- function(x, p = .5) {
  x <- x[is.finite(x)]
  if (length(x)) unname(quantile(x, p)) else NA_real_
}
perturbation_summary <- results_perturbation %>%
  group_by(proportion_changed, n_traits) %>%
  summarise(Ps_median = median(P_same), Pd_median = median(P_diff),
            n_finite = sum(is.finite(LR)),
            LR_median = finite_quantile(LR),
            LR_lower = finite_quantile(LR, .25),
            LR_upper = finite_quantile(LR, .75),
            prop_nonfinite = mean(!is.finite(LR)), .groups = "drop")

# Conservar las filas para no unir artificialmente segmentos separados.
plot_S2 <- perturbation_summary %>%
  mutate(across(c(LR_median, LR_lower, LR_upper),
                ~ ifelse(prop_nonfinite < .1, .x, NA_real_)))
nonfinite_S2 <- perturbation_summary %>% filter(prop_nonfinite > 0) %>%
  select(proportion_changed, n_traits, n_finite, prop_nonfinite)
print(nonfinite_S2)
fig_S2 <- ggplot(plot_S2, aes(n_traits)) +
  geom_ribbon(aes(ymin = LR_lower, ymax = LR_upper), fill = "grey70", alpha = .5) +
  geom_line(aes(y = LR_median, color = "Modified assignments"), linewidth = .9) +
  geom_line(data = baseline_lr, aes(y = ifelse(is.finite(LR), LR, NA_real_),
                                    color = "Original assignments"), linetype = "dashed", linewidth = .9) +
  geom_hline(yintercept = 1, linetype = "dotted") +
  facet_wrap(~ proportion_changed, labeller = labeller(proportion_changed =
                                                         function(x) paste0(as.numeric(x) * 100, "% changed"))) +
  scale_x_continuous(breaks = c(1, 5, 9, 13, 17)) +
  labs(x = "Number of traits", y = "Likelihood ratio", color = NULL) +
  theme_bw() + theme(legend.position = "bottom")
print(fig_S2)
ggsave("Figure S2BIS.png", fig_S2, width = 10, height = 5, dpi = 300)

#### S3. REPRESENTATION OF INDIVIDUALS ####
results_weighting <- bind_rows(
  mutate(baseline_lr, weighting = "Original"),
  mutate(run_lr_analysis(pairs_matches, RASGOS, weighting = "identity"),
         weighting = "Identity balanced"))
fig_S3 <- plot_sensitivity(results_weighting, "weighting", "Weighting", log_lr = TRUE)
print(fig_S3)
ggsave("Figure S3BIS.png", fig_S3, width = 10, height = 10, dpi = 300)


## CONTEOS ####
counts_S1 <- results_cutoffs %>%
  select(
    cutoff,
    n_traits,
    traits,
    Ns_k,
    Nd_k,
    P_same,
    P_diff,
    LR
  )

counts_S1

counts_S2 <- results_perturbation %>%
  group_by(proportion_changed, n_traits) %>%
  summarise(
    
    Ns_median = median(Ns_k),
    Nd_median = median(Nd_k),
    
    # Proporción de simulaciones sin correspondencias
    prop_zero_Hs = mean(Ns_k == 0),
    prop_zero_Hd = mean(Nd_k == 0),
    
    # Proporción sin correspondencias bajo ambas
    prop_zero_both = mean(Ns_k == 0 & Nd_k == 0),
    
    # Proporción de LR no finitos
    prop_nonfinite = mean(!is.finite(LR)),
    
    .groups = "drop"
  )

counts_S2

 
