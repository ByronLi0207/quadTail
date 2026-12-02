mixture_tails <- function(x, r, shape, lp, log_tol, cap, method) {
    lp_zero <- log1mexp(lp)
    log_mass <- sum(shape * lp_zero)
    log_b <- numeric()
    active_shape <- sum(shape)
    log_shape <- log(shape)
    log_max_p <- max(lp)
    ratio_rule <- method %in% c("ratio", "ratio_tight")
    # Log-concavity allows real shapes. Keep the adjacent unit shift
    # resolvable throughout the term budget.
    adjacent <- method == "ratio_tight" && all(shape >= 1) &&
        r <= 2 ^ .Machine$double.digits - cap - 1
    extra <- as.double(ratio_rule) + as.double(adjacent)
    # Stay strictly inside the moment domain, also when the radius is tiny.
    radius <- -log_max_p * (1 - 8 * .Machine$double.eps)
    count_mean <- function(s) sum(shape / expm1(-(lp + s)))
    log_pgf <- function(s) sum(shape * (lp_zero - log1mexp(lp + s)))

    lower <- rep(-Inf, length(x))
    remainder <- rep(0, length(x))
    # Where the first gamma component has less than half of its mass below
    # the threshold, the upper tail exceeds one half. The lower-tail series
    # is accumulated as well there, because one minus a partial sum of the
    # upper-tail series cannot resolve a small lower tail.
    complement <- stats::pgamma(x, r, log.p = TRUE) < -log(2)
    cdf <- rep(-Inf, length(x))
    cdf_omitted <- rep(0, length(x))
    relative <- rep(0, length(x))
    width_tol <- log1p(exp(log_tol))
    eps <- .Machine$double.eps
    n_used <- integer(length(x))
    status <- rep("term_limit", length(x))
    q_tilt <- rep(NA_real_, length(x))
    pending <- seq_along(x)
    previous <- 0L
    checkpoints <- unique(c(floor(1.075 ^ seq.int(0, ceiling(log(cap, 1.075)))),
                            cap))
    for (n in as.integer(checkpoints[checkpoints <= cap])) {
        # Ratio rules may use one or two coefficients beyond the partial sum.
        need <- n + extra
        have <- length(log_mass)
        if (have < need) {
            k <- seq.int(have, need - 1L)
            if (length(lp) == 1L) {
                step <- numeric(length(k))
                first <- k == 1L
                step[first] <- log(active_shape)
                step[!first] <- log1p((active_shape - 1) / k[!first])
                log_mass <- c(log_mass, log_mass[have] + cumsum(lp + step))
            } else {
                log_b <- c(log_b, vapply(k, function(j) log_sum(log_shape + j * lp), 0))
                length(log_mass) <- need
                for (j in k) {
                    idx <- seq_len(j)
                    log_mass[j + 1L] <- log_sum(log_b[idx] + log_mass[j + 1L - idx]) - log(j)
                }
            }
        }

        idx <- seq.int(previous + 1L, n)
        block <- vapply(x[pending], function(q) {
            z <- log_mass[idx] + gamma_logtail(q, r + (idx - 1))
            if (any(!is.finite(z))) NA_real_ else log_sum(z)
        }, 0)
        failed <- !is.finite(block)
        status[pending[failed]] <- "numeric_limit"
        pending <- pending[!failed]
        if (!length(pending)) break
        lower[pending] <- pmin(0, log_add(lower[pending], block[!failed]))
        n_used[pending] <- n
        cj <- pending[complement[pending]]
        if (length(cj)) {
            below <- vapply(x[cj], function(q) {
                log_sum(log_mass[idx] + stats::pgamma(q, r + (idx - 1), log.p = TRUE))
            }, 0)
            cdf[cj] <- log_add(cdf[cj], below)
            complement[cj[is.na(cdf[cj]) | cdf[cj] >= 0]] <- FALSE
        }

        # Count-only Chernoff optimizer. A single active scale also has an
        # exact negative-binomial survival function with a stable beta form.
        s <- if (length(lp) == 1L) {
            min(radius, max(0, -log1p(active_shape / n) - lp))
        } else {
            tilt_root(function(y) count_mean(y) - n, radius)
        }
        pgf_s <- log_pgf(s)
        log_count_bound <- pgf_s - n * s
        log_mass_bound <- if (is.finite(log_count_bound)) min(0, log_count_bound) else 0
        if (length(lp) == 1L) {
            exact <- if (lp <= -log(2)) {
                stats::pbeta(exp(lp), n, active_shape, log.p = TRUE)
            } else {
                stats::pbeta(-expm1(lp), active_shape, n,
                             lower.tail = FALSE, log.p = TRUE)
            }
            if (is.finite(exact)) log_mass_bound <- min(log_mass_bound, exact)
        }

        bound <- rep(log_mass_bound, length(pending))
        q <- x[pending]
        if (method == "joint") {
            # Optimize the Gamma tilt at fixed PGF tilt. If the constraint
            # z >= 1 binds, the optimum lies on z = 1 (ordinary Q tilt).
            eta <- pmax(0, log(q) - log(r + n))
            joint <- pgf_s - n * s + (r + n) * eta + q * expm1(-eta)
            on_boundary <- eta > s
            j <- pending[on_boundary]
            if (length(j)) {
                new <- j[is.na(q_tilt[j])]
                q_tilt[new] <- vapply(x[new], function(q0) {
                    tilt_root(function(y) (r + count_mean(y)) - q0 * exp(-y), radius)
                }, 0)
                v <- q_tilt[j]
                joint[on_boundary] <- vapply(v, log_pgf, 0) + r * v +
                    q[on_boundary] * expm1(-v)
            }
            finite <- is.finite(joint)
            bound[finite] <- pmin(bound[finite], joint[finite])
        } else if (ratio_rule) {
            # Uniform bound on T_(k+1)/T_k for k >= n, with T_k = a_k S_k.
            a <- r + n
            rho <- log_max_p + log1p(max(0, (active_shape - 1) / (n + 1))) +
                log_gamma_ratio_bound(q, a)
            first_mass <- log_mass[n + 1]
            if (adjacent) {
                first_survival <- gamma_logtail(q, a)
                next_survival <- gamma_logtail(q, a + 1)
                next_mass <- log_mass[n + 2]
                # Use differences within each factor. Pad the subtraction
                # near a tie so a rounded negative ratio cannot enable a
                # near-singular geometric envelope on its own.
                margin <- 8 * .Machine$double.eps *
                    (1 + abs(first_mass) + abs(next_mass) +
                     abs(first_survival) + abs(next_survival))
                tight <- (next_mass - first_mass) +
                    (next_survival - first_survival) + margin
                finite <- is.finite(tight)
                rho[finite] <- pmin(rho[finite], tight[finite])
            }
            usable <- rho < 0
            survival <- if (adjacent) first_survival[usable] else gamma_logtail(q[usable], a)
            omitted <- first_mass + survival -
                log1mexp(rho[usable])
            finite <- which(is.finite(omitted))
            j <- which(usable)[finite]
            bound[j] <- pmin(bound[j], omitted[finite])
        }
        remainder[pending] <- bound
        met <- bound - lower[pending] <= log_tol

        # Relative roundoff estimate for sums of the first n coefficients.
        # The defect of their total from one is measured where the omitted
        # mass is small enough to show it. The second term is the scale of
        # accumulated rounding in the recurrence.
        total <- log_sum(log_mass[seq_len(n)])
        allowed <- if (log_mass_bound < 0) log1mexp(log_mass_bound) else -Inf
        defect <- max(0, total, allowed - total)
        relative[pending] <- max(4 * defect,
                                 eps * (4 * (n + 8) + sqrt(sum(log_mass[seq_len(n)] ^ 2))))

        cj <- complement[pending]
        if (any(cj)) {
            omitted <- log_mass_bound + stats::pgamma(q[cj], r + n, log.p = TRUE)
            cdf_omitted[pending[cj]] <- omitted
            ends <- complement_ends(cdf[pending[cj]], omitted, lower[pending[cj]],
                                    pmin(0, log_add(lower[pending[cj]], bound[cj])))
            met[cj] <- met[cj] | ends$upper - ends$lower <= width_tol
        }
        status[pending[met]] <- "converged"
        pending <- pending[!met]
        if (!length(pending)) break
        previous <- n
    }
    upper <- pmin(0, log_add(lower, remainder))
    from_lower <- from_upper <- rep(FALSE, length(x))
    pad <- rep(NA_real_, length(x))
    j <- which(complement & status != "numeric_limit")
    if (length(j)) {
        ends <- complement_ends(cdf[j], cdf_omitted[j], lower[j], upper[j])
        # A tie goes to the lower-tail series, which is the better conditioned sum here.
        from_lower[j] <- ends$lower_from_complement
        from_upper[j] <- ends$upper_from_complement
        changed <- ends$lower != lower[j] | ends$upper != upper[j]
        lower[j] <- ends$lower
        upper[j] <- ends$upper
        k <- j[changed]
        open <- lower[k] < upper[k]
        remainder[k] <- upper[k] + ifelse(open, log1mexp(pmin(lower[k] - upper[k], 0)), -Inf)
        # Relative error of the lower-tail sum, with the effect of rounding
        # the scaled threshold, times the odds of the lower tail.
        high <- log_add(cdf[j], cdf_omitted[j])
        odds <- ifelse(high < 0, exp(high - log1mexp(pmin(high, 0))), Inf)
        pad[j] <- (relative[j] + eps * (r + n_used[j] + x[j] + 8)) * odds +
            .Machine$double.xmin * eps
    }
    out <- data.frame(log_lower = lower, log_upper = upper,
                      log_remainder_bound = remainder, log_relative_bound = remainder - lower,
                      terms = n_used, tolerance_met = status == "converged", status = status)
    attr(out, "roundoff") <- list(relative = relative, complement = pad,
                                  lower_from_complement = from_lower,
                                  upper_from_complement = from_upper)
    out
}

# Interval for the log upper tail from a partial sum of the lower-tail
# series (log scale) and a bound on its omitted part, intersected with the
# upper-tail interval. If the two intervals fail to overlap, rounding in the
# upper-tail sum is the cause and the lower-tail interval is returned.
complement_ends <- function(partial, omitted, lower, upper) {
    least <- -.Machine$double.xmin * .Machine$double.eps
    high <- log_add(partial, omitted)
    from_cdf_lower <- ifelse(high < 0, pmin(log1mexp(pmin(high, least)), least), -Inf)
    from_cdf_upper <- ifelse(partial < 0, log1mexp(pmin(partial, least)), 0)
    from_cdf_upper[partial == -Inf] <- 0
    # Near probability one the upper-tail endpoints carry absolute rounding
    # of order epsilon. They replace a lower-tail endpoint only when they
    # improve on it by more than that.
    margin <- 16 * .Machine$double.eps
    new_lower <- ifelse(lower > from_cdf_lower + margin, lower, from_cdf_lower)
    new_upper <- ifelse(upper < from_cdf_upper - margin, upper, from_cdf_upper)
    apart <- new_lower > new_upper
    new_lower[apart] <- from_cdf_lower[apart]
    new_upper[apart] <- from_cdf_upper[apart]
    list(lower = new_lower, upper = new_upper,
         lower_from_complement = new_lower == from_cdf_lower,
         upper_from_complement = new_upper == from_cdf_upper)
}

# Bound S_(a+1)(x)/S_a(x) using up to four positive integration-by-parts
# terms in S_a(x). The polynomial grows with a, so this also bounds all
# later ratios. Include term j only when a >= j + 1, which keeps the
# residual nonnegative at non-integer shapes.
log_gamma_ratio_bound <- function(x, a) {
    log_x <- log(x)
    log_term <- log_poly <- rep(0, length(x))
    for (j in seq_len(min(3, floor(a) - 1))) {
        log_term <- log_term + log(a - j) - log_x
        log_poly <- log_add(log_poly, log_term)
    }
    log_add(0, log_x - log(a) - log_poly)
}

# A finite feasible tilt is sufficient for a bound. Use zero if the root
# cannot be located, or the radius endpoint if the derivative stays negative.
tilt_root <- function(derivative, radius) {
    at_zero <- derivative(0)
    if (is.na(at_zero) || at_zero >= 0) return(0)
    at_edge <- derivative(radius)
    if (is.na(at_edge)) return(0)
    if (at_edge <= 0) return(radius)
    tryCatch(
        radius * stats::uniroot(function(t) derivative(radius * t), c(0, 1),
                               f.lower = at_zero, f.upper = at_edge,
                               tol = 1e-12, check.conv = TRUE)$root,
        error = function(e) 0
    )
}
