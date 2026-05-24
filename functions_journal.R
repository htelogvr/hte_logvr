#### Function HTE Scenarios ####

### Function Scenario 1: Responders vs. Non-Responders ###
respond_non_respond <- function(data, fraction) {
  set.seed(2345)
  response <- data %>% 
    group_by(rep) %>%
    sample_frac(fraction) %>% pull(id_long) %>% as.numeric()
  post_treatment <- data %>% mutate(post = case_when(
    id_long %in% response ~ pre + 4,
    .default = pre
  ))
}


### Function Scenario 2: Subpopulations ###
# Function with percent of overlapping
overlapping <- function(x) {
  post_subpop %>% mutate(post = case_when(
    subpopulation == 1 ~ pre + x,
    subpopulation == 2 ~ pre + 4))
}

# Function plotting the post values 
overlapping_plot <- function(data) {
  data %>% ggplot(aes(post, color = subpopulation)) +
    geom_density() +
    ylab("Density") +
    xlab("Post-Measurements") + 
    theme_apa() + 
    ylim(0, NA) +
    theme(axis.text = element_text(size=12, colour = "black")) 
}



#### FUNCTIONS OUTCOME ####
calc_effects <- function(data, group_var, label) {
  bind_rows(
    cohensd(data, group_var, label),
    hedgesg(data, group_var, label),
    cliffsd(data, group_var, label),
    regression_slopes(data, group_var, label),
    log_vr(data, group_var, label))
}


# Cohen´s d
cohensd <- function(data, scenario, description) {
  control_post <- both_control %>% select(post) %>% rename(post_control = post)
  cohen <- data %>% cbind(control_post) %>% group_by(rep) %>%
    group_map(~cohen.d(.$post, .$post_control))
  cohen <- lapply(cohen, `[`, 'estimate') %>% as.data.frame() %>% t() %>% 
    as.data.frame() %>% rename(value = V1)
  cohen$effectsize <- "cohen"
  cohen$scenario <- scenario
  cohen$x <- description
  return(cohen)
}

# Hedges g
hedgesg <- function(data, scenario, description) {
  control_post <- both_control %>% select(post) %>% rename(post_control = post)
  hedge <- data %>% cbind(control_post) %>% group_by(rep) %>%
    group_map( ~cohen.d(.$post, .$post_control, hedges.correction = T))
  hedge <- lapply(hedge, `[`, 'estimate') %>% as.data.frame() %>% t() %>% 
    as.data.frame() %>% rename(value = V1)
  hedge$effectsize <- "hedge"
  hedge$scenario <- scenario
  hedge$x <- description
  return(hedge)
}

# Cliffs delta
cliffsd <- function(data, scenario, description) {
  control_post <- both_control %>% select(post) %>% rename(post_control = post)
  cliff <- data %>% cbind(control_post) %>% group_by(rep) %>%
    group_map( ~cliff.delta(.$post, .$post_control))
  cliff <- lapply(cliff, `[`, 'estimate') %>% as.data.frame() %>% t() %>% 
    as.data.frame() %>% rename(value = V1)
  cliff$effectsize <- "cliff"
  cliff$scenario <- scenario
  cliff$x <- description
  return(cliff)
}

# Homogeneity of Regression Slopes #
regression_slopes <- function(data, scenario, description){
  data_ancova <- data %>% rbind(both_control)
  regression <- data_ancova %>% group_by(rep) %>% 
    do(broom::tidy(lm(post ~ group + pre + group*pre, data = .))) %>% ungroup()
  regression <- regression %>% filter(term == "grouptreatment:pre") %>%
    select(p.value) %>% rename(value = p.value)
  regression$effectsize <- "regression"
  regression$scenario <- scenario
  regression$x <- description
  return(regression)
}

# Logarithmic Variance Ratio
log_vr <- function(data, scenario, description){
  data_bind <- data %>% rbind(both_control) %>% 
    group_by(group, rep) %>% summarize(sd = sd(post)) %>% ungroup()
  sd_t <- data_bind %>% filter(group == "treatment") %>% rename(sd_t = sd) %>% select(-group)
  sd_c <- data_bind %>% filter(group == "control") %>% rename(sd_c = sd) %>% select(-group)
  logvr <- sd_t %>% right_join(sd_c, by = "rep") %>% 
    group_by(rep) %>% 
    group_map(~ log(.$sd_t / .$sd_c)) %>% as.data.frame() %>% t() %>% 
    as.data.frame() %>% rename(value = V1)
  logvr$effectsize <- "logvr"
  logvr$scenario <- scenario
  logvr$x <- description
  return(logvr)
}
