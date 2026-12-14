# Journal-size vector PDF with embedded fonts; matching 600 dpi PNG.
dir.create("panels", showWarnings = FALSE)
draw <- function(panels, heights, tags = TRUE) {
  grid.newpage()
  pushViewport(viewport(height = unit(sum(heights), "mm"),
                        layout = grid.layout(length(panels), 1, heights = unit(heights, "mm"))))
  for (i in seq_along(panels)) {
    p <- panels[[i]]
    if (tags) p <- p + labs(tag = LETTERS[i])
    print(p, vp = viewport(layout.pos.row = i, layout.pos.col = 1), newpage = FALSE)
  }
  popViewport()
}
save_art <- function(name, panels, heights, tags = TRUE) {
  w <- 180 / 25.4
  h <- sum(heights) / 25.4
  cairo_pdf(paste0(name, ".pdf"), width = w, height = h, family = family, bg = "white")
  draw(panels, heights, tags)
  dev.off()
  png(paste0(name, ".png"), width = w, height = h, units = "in", res = 600, type = "cairo", bg = "white")
  draw(panels, heights, tags)
  dev.off()
}
# Centre each figure without rescaling its panels on the common proof page.
proof <- function() {
  cairo_pdf("Review.pdf", width = 180 / 25.4, height = max(sapply(figures, function(f) sum(f$heights))) / 25.4,
            family = family, bg = "white")
  for (f in figures) draw(f$panels, f$heights)
  invisible(dev.off())
}
proof()
for (name in names(figures)) {
  f <- figures[[name]]
  message(name)
  save_art(name, f$panels, f$heights)
  for (i in seq_along(f$panels)) {
    save_art(paste0("panels/", name, "_", LETTERS[i]), f$panels[i], f$heights[i], FALSE)
  }
}
