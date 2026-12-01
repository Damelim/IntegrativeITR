# All settings and perturbations reported in the paper.
paper_settings <- c("setting1", "setting2")
paper_setting_labels <- c(
    setting1 = "Setting 1 (constant confounding)",
    setting2 = "Setting 2 (quadratic confounding)"
)
paper_conditions <- c(
    "baseline", "target_large", "trial_large", "no_shift",
    "strong_shift", "tau_underfit", "c_full", "policy_full",
    "tau_underfit_B4", "c_B1", "c_B2", "c_B3", "c_B4", "trial_400", "trial_800", "trial_1600"
)
paper_methods <- c("WY", "Target", "Pooled", "Wu2020", "IP", "CC", "CC_DRGO")

setting_specification <- function(setting, condition) {
    stopifnot(setting %in% paper_settings, condition %in% paper_conditions)
    policy_degree <- 6L
    effect_degree <- 12L
    confounding_degree <- if (setting == "setting1") 0L else 2L
    target_size <- 8000L
    trial_size <- 1200L
    shift <- 0.75

    if (condition == "target_large") target_size <- 16000L
    if (condition == "trial_large") trial_size <- 2400L
    if (condition == "no_shift") shift <- 0
    if (condition == "strong_shift") shift <- 2
    if (condition == "tau_underfit") effect_degree <- 6L
    # A coarser treatment-effect basis; mu_s and m_{s,a} use the same basis.
    if (condition == "tau_underfit_B4") effect_degree <- 4L
    if (condition == "c_full") confounding_degree <- 6L
    if (condition == "policy_full") policy_degree <- 7L
    # Confounding working basis B_j (in Setting 2, B_1 does not contain c).
    if (condition == "c_B1") confounding_degree <- 1L
    if (condition == "c_B2") confounding_degree <- 2L
    if (condition == "c_B3") confounding_degree <- 3L
    if (condition == "c_B4") confounding_degree <- 4L
    # RCT sample size.
    if (condition == "trial_400") trial_size <- 400L
    if (condition == "trial_800") trial_size <- 800L
    if (condition == "trial_1600") trial_size <- 1600L

    basis_dimension <- function(degree) as.integer((degree + 1) * (degree + 2) / 2)
    data.frame(
        setting = setting, condition = condition,
        n0 = target_size, n1 = trial_size, shift = shift, sigma = 1 / 3,
        b_degree = policy_degree, p_degree = effect_degree,
        z_degree = confounding_degree,
        d_D = basis_dimension(policy_degree), d_tau = basis_dimension(effect_degree),
        d_c = basis_dimension(confounding_degree),
        d_mu = basis_dimension(effect_degree), d_arm = basis_dimension(effect_degree)
    )
}


basis_degree <- function(degree) {
    force(degree)
    function(X) {
        one <- function(x) {
            a <- matrix(1, length(x), degree + 1L)
            if (degree >= 1L) 
                a[, 2L] <- x
            if (degree >= 2L) 
                for (j in 2:degree) a[, j + 1L] <- ((2 * j - 1) * x * a[, j] - (j - 1) * a[, j - 1L])/j
            sweep(a, 2L, sqrt(2 * (0:degree) + 1), "*")
        }
        a <- one(X$x1)
        b <- one(X$x2)
        ij <- do.call(rbind, lapply(0:degree, function(j) cbind(j:0, 0:j)))
        ans <- vapply(seq_len(nrow(ij)), function(j) a[, ij[j, 1] + 1L] * b[, ij[j, 2] + 1L], numeric(nrow(X)))
        matrix(ans, nrow(X), nrow(ij))
    }
}

raw_tau6 <- function(X) {
    r <- X$x1^2 + X$x2^2
    (r - 0.2) * (r - 0.65) * (r - 1.2)
}

# Degree-12 treatment effect: the sign rings of raw_tau6 (so 1{tau > 0} is in span(B_6)),
# times a positive ripple q(r) = 1 + 0.8 T_3(r - 1), T_3(t) = 4t^3 - 3t, with q in [0.2, 1.8].
raw_tau12 <- function(X) {
    r <- X$x1^2 + X$x2^2
    t <- r - 1
    raw_tau6(X) * (1 + 0.8 * (4 * t^3 - 3 * t))
}

generate_cell <- function(spec, model, replication, ntest = 100000L) {
    stream <- function(offset, n, kind = "uniform") {
        set.seed(as.integer(replication + offset))
        if (kind == "normal") 
            rnorm(n)
        else runif(n)
    }
    draw <- function(n, s, offset) {
        u1 <- stream(offset + 10000L, n)
        u2 <- stream(offset + 20000L, n)
        transform <- function(u) {
            if (s == 0L || spec$shift == 0) 
                2 * u - 1
            else {
                sd <- sqrt(1/(2 * spec$shift))
                sd * qnorm(pnorm(-1/sd) + u * (pnorm(1/sd) - pnorm(-1/sd)))
            }
        }
        X <- data.frame(x1 = transform(u1), x2 = transform(u2))
        U <- ifelse(stream(offset + 30000L, n) < 0.5, -1, 1)
        A <- if (s == 0L) 
            as.integer(U == 1)
        else as.integer(stream(offset + 40000L, n) < 0.5)
        tau <- model$tau(X)
        mu <- X$x1 + X$x2
        Y <- mu + (A - 0.5) * tau + (1 - s) * U * model$c(X)/2 + spec$sigma * stream(offset + 50000L, 
            n, "normal")
        data.frame(X, A, Y)
    }
    test <- data.frame(x1 = 2 * stream(700000L, ntest) - 1, x2 = 2 * stream(800000L, ntest) - 1)
    list(target = draw(spec$n0, 0L, 100000L), trial = draw(spec$n1, 1L, 300000L), test = test, setting = spec$setting, 
        condition = spec$perturbation, rep = replication, seed = as.integer(replication + 1L), sigma = spec$sigma)
}

# The calibration grid is fixed and independent of all simulation seeds.
make_model <- function(specification) {
    calibration_grid <- expand.grid(
        x1 = seq(-1, 1, length.out = 601),
        x2 = seq(-1, 1, length.out = 601)
    )
    effect_scale <- 1 / IQR(raw_tau12(calibration_grid))
    model <- list(
        example = data.frame(x1 = 0, x2 = 0),
        covariates = c("x1", "x2"),
        weight_formula = S ~ x1 + x2 + I(x1^2) + I(x1 * x2) + I(x2^2),
        marginal_mean_model = "full"
    )
    model$tau <- function(X) effect_scale * raw_tau12(X)
    model$c <- if (specification$setting == "setting1") {
        function(X) rep(2, nrow(X))
    } else {
        function(X) with(X, 2 + x1 - x2 + x1^2 - x2^2)
    }
    model$b <- basis_degree(specification$b_degree)
    model$p <- basis_degree(specification$p_degree)
    model$z <- basis_degree(specification$z_degree)
    # Arm means m_{s,a} and marginal means mu_s use the same basis as tau (p), so an
    # approximation error in tau is also present in m and mu (tau = m_{1,1} - m_{1,0}).
    # Here p_degree = 12 (B_12) in every condition except tau_underfit (B_6).
    model$marginal_basis <- basis_degree(specification$p_degree)
    model$arm_basis <- basis_degree(specification$p_degree)
    model$variance_basis <- basis_degree(2L)
    model$sigma <- specification$sigma
    model
}

make_plan <- function(settings, conditions) {
    rows <- lapply(settings, function(setting) {
        do.call(rbind, lapply(conditions, function(condition) {
            setting_specification(setting, condition)
        }))
    })
    plan <- do.call(rbind, rows)
    rownames(plan) <- NULL
    plan
}

# The data generator uses the name 'perturbation' for the condition.
generate_data <- function(specification, model, seed) {
    generator_specification <- specification
    generator_specification$perturbation <- specification$condition
    generate_cell(generator_specification, model, replication = seed, ntest = 100000L)
}
