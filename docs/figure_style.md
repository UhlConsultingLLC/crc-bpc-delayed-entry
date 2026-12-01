# Figures: keep text editable

- **Method figure:** start from `method_figure_template.svg`. Every label is real text, so it stays editable. Export a PNG (`method_figure.png`) for the README and keep the SVG beside it.
- **Python (matplotlib):** before saving, set
  ```python
  import matplotlib as mpl
  mpl.rcParams["svg.fonttype"] = "none"   # SVG text stays text
  mpl.rcParams["pdf.fonttype"] = 42       # PDF text stays editable (TrueType)
  ```
  Then save both `fig.savefig("outputs/km.svg")` and `fig.savefig("outputs/km.png", dpi=200)`.
- **R (ggplot2):** save with `ggsave("outputs/km.svg", device = svglite::svglite)` for editable text, and a PNG for the README.
- **No text baked into images:** titles, labels and annotations should be text in the SVG/PDF, not pixels.
- **Every figure gets a one-line caption** in the README saying what it shows and the n behind it.
