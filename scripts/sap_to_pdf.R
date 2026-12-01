# Writes the analysis plan as a PDF, to upload with the registration. Run from the repository folder.
# Uses the commonmark package (in renv.lock) to read the Markdown, and Microsoft Edge to print it.
#
# Usage: Rterm --no-echo --no-restore --file=scripts/sap_to_pdf.R --args [output.pdf]
args <- commandArgs(trailingOnly = TRUE)
source_md <- "analysis_plan/SAP_v1.0.md"
output <- if (length(args) >= 1) args[1] else "analysis_plan/SAP_v1.0_registered.pdf"
if (!file.exists(source_md)) stop("Run this from the repository folder: ", source_md, " was not found")

edge <- c("C:/Program Files (x86)/Microsoft/Edge/Application/msedge.exe",
          "C:/Program Files/Microsoft/Edge/Application/msedge.exe")
edge <- edge[file.exists(edge)]
if (length(edge) == 0) stop("Microsoft Edge was not found. Open the plan in VS Code or RStudio and print it to PDF instead.")

body <- commonmark::markdown_html(readLines(source_md, encoding = "UTF-8", warn = FALSE), extensions = TRUE)
footer <- "Statistical analysis plan v1.0"
css <- paste0('
@page { size: Letter; margin: 0.75in 0.7in 0.75in 0.7in;
  @bottom-left { content: "', footer, '"; font: 8pt "Segoe UI", sans-serif; color: #5f6b7a; }
  @bottom-right { content: "Page " counter(page) " of " counter(pages); font: 8pt "Segoe UI", sans-serif; color: #5f6b7a; } }
html { -webkit-print-color-adjust: exact; print-color-adjust: exact; }
body { font: 10pt/1.4 "Segoe UI", Arial, sans-serif; color: #1c232b; margin: 0; }
h1 { font-size: 17pt; line-height: 1.25; margin: 0 0 8pt; }
h2 { font-size: 12.5pt; margin: 15pt 0 5pt; border-bottom: 1px solid #c6d1de; padding-bottom: 2pt; break-after: avoid; }
h3 { font-size: 10.8pt; margin: 11pt 0 3pt; break-after: avoid; }
p { margin: 0 0 6pt; orphans: 3; widows: 3; }
ul, ol { margin: 0 0 6pt; padding-left: 17pt; }
li { margin-bottom: 2pt; }
code { font-family: Consolas, "Courier New", monospace; font-size: 0.92em; overflow-wrap: anywhere; font-variant-ligatures: none; }
table { border-collapse: collapse; width: 100%; margin: 4pt 0 8pt; font-size: 8.8pt; line-height: 1.3; }
thead { display: table-header-group; }
th { background: #e9eef4; text-align: left; font-weight: 600; }
th, td { border: 1px solid #d4dae2; padding: 3pt 5pt; vertical-align: top; }
tr { break-inside: avoid; }
')
html <- paste0('<!doctype html><html lang="en"><head><meta charset="utf-8"><title>', footer,
               '</title><style>', css, '</style></head><body>', body, '</body></html>')

scratch <- tempfile("sap_pdf_")
dir.create(scratch)
on.exit(unlink(scratch, recursive = TRUE), add = TRUE)
page <- file.path(scratch, "sap.html")
con <- file(page, open = "wb")
writeBin(charToRaw(enc2utf8(html)), con)
close(con)

unlink(output)
target <- normalizePath(output, winslash = "\\", mustWork = FALSE)
url <- paste0("file:///", gsub("\\\\", "/", normalizePath(page, winslash = "/")))
system2(edge[1],
        c("--headless=new", "--disable-gpu", "--no-first-run", "--no-default-browser-check",
          paste0("--user-data-dir=", shQuote(file.path(scratch, "edge"))),
          "--no-pdf-header-footer", paste0("--print-to-pdf=", shQuote(target)), url),
        stdout = FALSE, stderr = FALSE)

# Edge can hand back control just before the file is complete.
waited <- 0
repeat {
  size <- file.size(output)
  if (!is.na(size) && size > 0) {
    Sys.sleep(1)
    if (identical(file.size(output), size)) break
  }
  if (waited >= 60) stop("Edge did not write the PDF within a minute: ", output)
  Sys.sleep(1)
  waited <- waited + 1
}
cat(sprintf("Wrote %s (%d KB)\n", output, round(size / 1024)))
