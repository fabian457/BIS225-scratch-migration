![Leading-edge speed over 4 h for each treatment](outputs/migration_plot.png)

**Figure 1** *Caption to be written once the figure exists.*

---

## Running it

1. Open `BIS225-scratch-migration.Rproj` in RStudio
2. Open `scripts/migration_stats.R`
3. Click Source

The script writes `outputs/migration_plot.png` and prints the summary statistics and test results to
the console. It also writes the per-well speeds, the per-condition summary and both test results to
`outputs/results.txt`, so the exact numbers can be read without running R. That file is rewritten on
every run, so it is only up to date if someone reran the script after the last change. Only the
main figure and `results.txt` are tracked by git; everything else in `outputs/` is ignored.

## Data

`data/arm_measurements.csv` — 96 rows, one per measured arm.

| column | meaning |
|---|---|
| `well_id`, `plate`, `well` | which well |
| `condition` | `DMSO`, `nsc23766`, `pf_50nm`, `pf_1um` |
| `timepoint_hr` | 0 or 4 |
| `arm` | which of the four arms of the cross (1–4) |
| `width_um` | gap width in µm, measured perpendicular to that arm |
| `measured_by` | initials of whoever measured that arm |

Measured in FIJI at 1.528 µm/px. All 96 measurements were taken by one person, so the convention
for where the wound edge sits is consistent throughout.

The four arms of a well are technical replicates, so they are averaged to one value per well before
any statistical test — n is 3 wells per condition, not 12 measurements.

The measurement positions themselves are saved as FIJI ROI sets in
`Cell Mig/ROIs/Hand measured (final)/`, one zip per well per timepoint. Loading one over the
matching image shows where that width was taken, to check the measurement.
