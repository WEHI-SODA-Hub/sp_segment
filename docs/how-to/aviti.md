# AVITI24 cytoprofiling

AVITI24 (Teton and Teton Atlas) cytoprofiling runs have their own samplesheet,
parameters and outputs, separate from the COMET/MIBI/OPAL `--input` path. Each
tile is segmented for whole cells and nuclei with Cellpose, the tiles are
stitched into one image per well, and each well is measured like any other
sample. Runs with more than one well are also assembled into one plate image
for QuPath.

```mermaid
flowchart TD
  run["AVITI24 run directory"] --> discover["Discover wells and tiles"]
  discover --> merge["Merge tile channels"]
  merge --> choose{"membrane_model set?"}
  choose -- No --> sam["Cellpose SAM (whole cell)"]
  choose -- Yes --> membrane["Cellpose 3.x (membrane model)"]
  merge --> nuclear["Cellpose 3.x (nuclear)"]
  sam --> stitch["Stitch well"]
  membrane --> stitch
  nuclear --> stitch
  stitch --> measure["Cell measurement"]
  measure --> geojson["GeoJSON"]
  measure --> kronos["KRONOS2 embeddings"]
  measure --> report["Segmentation report"]
  stitch --> plate["Assemble plate (more than one well)"]
  plate --> qupath["Plate OME-TIFF and GeoJSON"]

  style kronos stroke-dasharray: 5 5
  style report stroke-dasharray: 5 5
  style plate stroke-dasharray: 5 5
  style qupath stroke-dasharray: 5 5
```

Dashed boxes are optional steps.

## Run

```bash
nextflow run WEHI-SODA-Hub/sp_segment \
    -profile singularity \
    --aviti_input aviti_samplesheet.csv \
    --aviti_models_dir /path/to/cellpose3_models \
    --outdir results
```

`--input` and `--aviti_input` can be used together or on their own. At least
one must be set.

`--aviti_models_dir` is required. It is one directory that holds the Cellpose
3.x model files. The nuclear model is `<aviti_models_dir>/<aviti_nuclear_model>`
(default `20250212_cellpose_nuc_8diam`), and each row's `membrane_model` is
looked up in the same directory. The pipeline checks that every model exists
before any task starts.

## Samplesheet

One row per run:

```csv
sample,run_dir,wells,membrane_model,cell_diameter
run1,/path/to/aviti_run_dir,A1:A2,model_membrane_001,0
run2,/path/to/aviti_run_dir2,A3,,
```

| Column           | Required | Description                                                                                                                                                                                                     |
| ---------------- | -------- | --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `sample`         | yes      | Unique sample name.                                                                                                                                                                                             |
| `run_dir`        | yes      | The run directory, containing `RunParameters.json` and `Projection/`.                                                                                                                                           |
| `wells`          | no       | Wells to process, separated by `:`. Empty processes every well in `RunParameters.json`.                                                                                                                         |
| `membrane_model` | no       | A Cellpose 3.x membrane model in `aviti_models_dir`. Empty uses Cellpose v4 SAM (`cellpose_pretrained_model`, default `cpsam_v2`).                                                                              |
| `cell_diameter`  | no       | Whole-cell diameter in pixels for this row. Overrides `aviti_wholecell_diameter` (SAM) or `aviti_membrane_diameter` (membrane model). `0` or empty uses the parameter. It does not change the nuclear diameter. |

To compare membrane models on one run, add one row per model with the same
`run_dir` and `wells` and different `sample` names.

## What runs

- Every tile is segmented for both whole cells and nuclei. There is no
  `run_mesmer`/`run_cellpose`/`run_cellsam` choice and no background
  subtraction.
- One task runs per tile, on the whole tile. Tiles are not split into patches.
- Cell measurement always uses the nuclear mask, whatever
  `use_whole_cell_only` is set to.
- Cellpose v4 SAM and Cellpose 3.x cannot be installed together, so the two
  run in separate containers.
- Tiles are 2-channel (nucleus and membrane) or 3-channel (with actin).
  `aviti_channel_mode` (default `auto`) detects this from whether an `Actin`
  file exists. Set `2ch` or `3ch` to require one mode.
- Cellpose settings come from the `aviti_*` parameters, not the `cellpose_*`
  ones. `aviti_nuclear_min_area` and `aviti_cellpose_min_area` are separate
  and both default to `0` (no filter), because a floor sized for whole cells
  would remove every nucleus.

All AVITI parameters are listed under
[AVITI24 segmentation options](../reference/parameters.md#aviti24-segmentation-options).

## Pixel size

The pixel size is read from each run's `RunParameters.json`
(`ImageInfo.PixelSizeUm`). It sets the stitching gaps, the OME physical pixel
size and the micron-based measurements.

!!! warning

    If `RunParameters.json` has no `PixelSizeUm`, the pipeline falls back to
    `pixel_size_microns`, which defaults to COMET's `0.28`. AVITI is usually
    `0.48`. The only sign is a `WARNING: RunParameters.json has no
    ImageInfo.PixelSizeUm` line in the `AVITIDISCOVERTILES` log. For these
    runs, set `--pixel_size_microns` yourself.

## Plate assembly

When a sample has more than one well, `aviti_plate_assembly` (default `true`)
also writes one plate image and one merged GeoJSON. The per-well outputs are
still written.

- Wells are placed with the letter as the column and the number as the row:
  A1 is top left, A2 is below A1, and B1 is to the right of A1.
- The image is a pyramidal OME-TIFF, written tile by tile so the whole plate is
  never held in memory.
- Cell ids in the merged GeoJSON are offset so they stay unique across the
  plate. Each well also gets a labelled rectangle.
- With `aviti_plate_classify_by_well true`, each cell is classified by its well
  in QuPath.

A sample with more than one well gets one plate report instead of per-well
reports. The plate report loads the whole merged GeoJSON into memory, so run
it with the `medium`, `large` or `wehi_*` profiles, or turn it off with
`--aviti_plate_report false`. A single-well sample always gets its per-well
report.

A full plate can hold more than a million cells. If QuPath struggles to open
the GeoJSON, increase its `-Xmx` memory setting.

Output paths are listed in [Outputs](../output.md#aviti24-cytoprofiling).
