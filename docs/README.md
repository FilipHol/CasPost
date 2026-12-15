# CasPost manual

| Chapter | |
|---|---|
| [Setup guide](setup-guide.md) | installing Julia and CasPost from scratch, an editor, and running CasPost on MetaCentrum |
| [Getting started](getting-started.md) | installation, project environments, a first session, getting help |
| [Reading plotfiles](reading.md) | headers, variables, regions and slices, derived variables, coordinates and volumes, AMR, totals |
| [Plotting](plotting.md) | `process_frame`, `plot_frames`, `plot_series`; every keyword; file formats, LaTeX, bare images, movies |
| [Exporting](exporting.md) | ASCII tables, SIROCCO and SEDONA models, conservative downsampling |
| [Speed, threads and memory](performance.md) | threads, startup, measured speed, memory limits |
| [Development](development.md) | tests, code layout, how to contribute |

The [examples](../examples) are runnable scripts for each topic, with demo data; the [changelog](../CHANGELOG.md) lists the changes per version.

In Julia, `?name` shows the documentation of any CasPost function, e.g. `?load_variables`.
