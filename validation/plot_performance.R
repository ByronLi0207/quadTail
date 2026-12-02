d <- read.csv("validation/paired_work.csv")
z <- d[d$comparator == "ratio" & d$both_met, ]
m <- d[d$comparator == "mass" & d$both_met, ]
m <- m[match(z$point_id, m$point_id), ]
deep <- z$family == "deep_multiscale"
n <- sum(deep)
wins <- sum(deep & z$terms_saved > 0 & m$terms_saved > 0)
ink <- "#262626"
muted <- "#575757"
blue <- "#006699"
gray <- "#767676"
colors <- ifelse(deep, blue, gray)
markers <- ifelse(deep, 16, 1)
depth <- -z$log10_reference

grDevices::png("validation/performance.png", width = 1300L, height = 570L,
               res = 132, bg = "white")
par(mfrow = c(1, 2), oma = c(4.4, 1.1, 4.8, 1.2),
    mar = c(4.0, 4.6, 2.5, 0.7), family = "sans", las = 1,
    fg = ink, col.axis = muted, col.lab = ink, cex.axis = 0.88,
    mgp = c(2.7, 0.55, 0), tcl = -0.23)

plot_ratio <- function(values, subtitle) {
    ok <- is.finite(values) & values > 0
    range_value <- range(c(1, values[ok]))
    candidates <- 2 ^ seq(floor(log2(range_value[1L])), ceiling(log2(range_value[2L])))
    plot(depth[ok], values[ok], type = "n", log = "y",
         ylim = range(candidates), yaxt = "n", bty = "n",
         xlab = "Tail depth  (-log10 p)", ylab = "")
    y_ticks <- candidates[candidates >= 0.125 & candidates <= 8]
    axis(2, at = y_ticks, labels = vapply(y_ticks, format, "", trim = TRUE))
    segments(par("usr")[1L], y_ticks, par("usr")[2L], y_ticks,
             col = "#ececec", lwd = 1)
    abline(h = 1, col = "#a7a7a7", lwd = 1.2, lty = 2)
    points(depth[ok], values[ok], pch = markers[ok], col = colors[ok], cex = 0.75,
           lwd = 1.1)
    title(main = subtitle, adj = 0, cex.main = 1.02)
}

plot_ratio(z$joint_terms / z$comparator_terms, "Mixture terms, joint / adjacent-term")
plot_ratio(z$elapsed_ratio, "Scalar elapsed time, joint / adjacent-term")

mtext(sprintf("Joint stopping uses fewer terms at %d of %d deep multiscale points.",
              wins, n), outer = TRUE, side = 3, line = 2.7, adj = 0.025,
      font = 2, cex = 1.27, col = ink)
mtext(sprintf("%d matched R calls meet the same truncation target. The dashed line marks equal work.",
              nrow(z)), outer = TRUE, side = 3, line = 1.12, adj = 0.025,
      cex = 0.85, col = muted)
mtext("Blue marks deep multiscale points. Ratios below 1 favor joint stopping.",
      outer = TRUE, side = 1, line = 1.02, adj = 0.025, cex = 0.76, col = muted)
mtext("Source: validation/paired_work.csv", outer = TRUE, side = 1, line = 2.3,
      adj = 0.025, cex = 0.72, col = muted)
mtext("ByronLi0207/QuadTail", outer = TRUE, side = 1, line = 3.35, adj = 0.025,
      cex = 0.71, col = muted)
invisible(grDevices::dev.off())
