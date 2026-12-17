# Shared figure export settings for manuscript-ready outputs.

pub_base_family <- if (Sys.info()[["sysname"]] == "Darwin") "Helvetica" else "Arial"

save_pub_tiff <- function(filename, plot, width, height, units = "mm", dpi = 600, ...) {
  # Use ggplot2's TIFF device with consistent size and resolution. On macOS,
  # ggsave can write a valid TIFF without compression; on other systems LZW
  # keeps files smaller while preserving raster quality.
  tiff_args <- list(
    filename = filename,
    plot = plot,
    width = width,
    height = height,
    units = units,
    dpi = dpi,
    device = "tiff",
    ...
  )
  if (Sys.info()[["sysname"]] != "Darwin") {
    tiff_args$compression <- "lzw"
  }
  do.call(ggplot2::ggsave, tiff_args)

  # macOS sometimes omits DPI metadata in a way that preview/export tools read
  # poorly. If available, sips writes the intended DPI metadata after export.
  sips <- Sys.which("sips")
  if (nzchar(sips) && file.exists(filename)) {
    invisible(suppressWarnings(system2(
      sips,
      c("-s", "dpiWidth", as.character(dpi), "-s", "dpiHeight", as.character(dpi), filename),
      stdout = FALSE,
      stderr = FALSE
    )))
  }
}

save_pub_png <- function(filename, plot, width, height, units = "mm", dpi = 300, ...) {
  # PNG mirrors the TIFF layout at lower resolution for quick visual inspection.
  ggplot2::ggsave(
    filename = filename,
    plot = plot,
    width = width,
    height = height,
    units = units,
    dpi = dpi,
    ...
  )
}
