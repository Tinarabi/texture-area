# Report

| Document | For whom | Formats |
|---|---|---|
| Summary | one page for a busy reader | [Markdown](summary.md), [PDF](summary.pdf) |
| Article | readers from any field | [Markdown](../article.md), [web page](article.html), [PDF](article.pdf) |
| Technical report | readers who want every step | [Markdown](report.md), [web page](report.html), [PDF](report.pdf) |
| Slides | a ten-minute talk | [PDF](slides.pdf), [source](slides.md) |
| Live experiment | anyone with a browser | [one file](experiment.html), works offline |

## Figures

| Figure | What it shows | Values |
|---|---|---|
| [01](figures/01-story.svg) | the whole story, drawing | [editable](figures/01-story.excalidraw) |
| [02](figures/02-idea.svg) | two threads over the same pins, drawing | [editable](figures/02-idea.excalidraw) |
| [03](figures/03-pair.svg) | two waves with the same readings | [CSV](data/03-pair.csv) |
| [04](figures/04-test.svg) | how the test works, drawing | [editable](figures/04-test.excalidraw) |
| [05](figures/05-rule.svg) | the three questions of the rule, drawing | [editable](figures/05-rule.excalidraw) |
| [06](figures/06-errors.svg) | main result, every fit | [CSV](data/06-errors.csv) |
| [07](figures/07-intervals.svg) | what a perfect count supports | [CSV](data/07-intervals.csv) |
| [08](figures/08-residual.svg) | mismatch and area error | [CSV](data/08-residual.csv) |
| [09](figures/09-fold.svg) | the hidden ripple and its double | [CSV](data/09-fold.csv) |
| [10](figures/10-wheel.svg) | why a fast wave looks slow, drawing | [editable](figures/10-wheel.excalidraw) |
| [11](figures/11-scans.svg) | what each second scan does | [CSV](data/11-scans.csv) |
| [12](figures/12-hidden.svg) | waves that can still hide | [CSV](data/12-hidden.csv) |
| [13](figures/13-second-scan.svg) | alarm and repair, drawing | [editable](figures/13-second-scan.excalidraw) |
| [14](figures/14-wider.svg) | limits chosen afterwards | [CSV](data/14-wider.csv) |
| [15](figures/15-mesh.svg) | triangles against slopes | [CSV](data/15-mesh.csv) |
| [16](figures/16-start.svg) | the first point of a scan | [CSV](data/16-start.csv) |
| [17](figures/17-closing.svg) | the study on one page, drawing | [editable](figures/17-closing.excalidraw) |

The article has its own calm figures: [a03](figures/a03-pair.svg), [a04](figures/a04-test.svg), [a06](figures/a06-errors.svg), [a08](figures/a08-residual.svg), [a09](figures/a09-fold.svg) and [a12](figures/a12-hidden.svg). They are drawn from the table or drawing with the same number.

Every figure is also saved as PNG. [DATA.md](data/DATA.md) explains the tables, and [numbers.json](numbers.json) lists every quoted number with its source.

## Saved results of the study

| Table | Content |
|---|---|
| [Settings](../blind-settings.json) | kinds of surface and seeds |
| [Surfaces](../blind/surfaces.csv) | true areas and triangle checks |
| [Scans](../blind/scans.csv) | each simulated scan |
| [Fits](../blind/rows.csv) | decisions, mismatches and errors |
| [Counts](../blind/results.json) | planned and secondary results |
| [Exploration](../blind/followup.json) | limits chosen afterwards |
| [Starting points](../phase/sweep.csv) | the earlier sweep |
