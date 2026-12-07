# eggd_qc_to_workbooks

## What does this app do? ##

eggd_qc_to_workbooks writes a per-sample QC table, `<sample>_qc.tsv`, from MultiQC and mosdepth outputs. It holds the QC metrics that scientists used to copy into the variant workbooks by hand. eggd_generate_variant_workbook adds the table to the sample's workbook as a QC sheet.

The app runs once per sample, so eggd_conductor can run it after MultiQC and pass its output to that sample's eggd_generate_variant_workbook job. Up to v1.1.0, the app instead wrote the values into the summary sheet of workbooks that already existed.

The app reads:
- multiqc_general_stats.txt
- multiqc_picard_HsMetrics.txt
- multiqc_sex_check_table.txt, or multiqc_somalier_sex_check.txt if that is not available
- `<sample>_markdup.per-base.bed.gz`, from eggd_mosdepth

The MultiQC file names are set in the config file (`multiqc_file_names`).

The config file also sets which rows the table has, their labels and their order (`tsv_rows` and `gene_depths`), so each assay can have its own. For MYE (config v3.0.0) the rows are:

| Row | Source | Format |
|---|---|---|
| 100x | general stats `picard_hsmetrics-picard_target_bases_100X` | percentage to 2 dp, e.g. `99.97%` |
| 250x | general stats `custom_content_custom_coverage-250x` | percentage, rounded to 1 dp |
| Contamination | general stats `verifybamid-FREEMIX` | percentage, rounded to 3 dp |
| Total reads M | general stats `samtools_flagstat-mapped_passed` | rounded to 1 dp |
| Fold 80 | HsMetrics `FOLD_80_BASE_PENALTY` | rounded to 1 dp |
| Insert size | general stats `picard_insertsizemetrics-summed_median` | whole number, e.g. `224 bp` |
| Sex check | sex check table `matched`; if that table is not available, somalier `Match_Sexes` | `True` / `False`, or `Somalier used. Sex match: <value>` |
| JAK2-V617F | lowest mosdepth depth over the region in the BED file | `<position>: <depth>x`, e.g. `5073770: 2821x` |

Each `gene_depths` entry is matched to the BED file's gene and variant columns as `<gene>-<variant>`. A region longer than one base is shown as a 1-based range, `<start>-<end>: <depth>x`.

If a value is missing, it is written as `NA` and a warning is logged.

bedtools v2.30.0 comes from the `001_Reference:/app_assets/bedtools` asset, and pandas from the `python_packages` asset.

## What data are required for this app to run? ##

**Required inputs**

1. MultiQC data files (given with `-imultiqc_files`, array:file): eggd_MultiQC's `multiqc_data_files` output, or the `.txt` files from its `multiqc_data` folder. These must include the files named in the config's `multiqc_file_names`:
    - multiqc_general_stats.txt
    - multiqc_picard_HsMetrics.txt
    - multiqc_sex_check_table.txt or multiqc_somalier_sex_check.txt

    Other files are ignored. The `*.txt` pattern only filters the file picker in the DNAnexus web interface.
2. One sample's eggd_mosdepth output (given with `-imosdepth_files`, array:file), i.e. its `mosdepth_output`. This must contain exactly one `<sample>_markdup.per-base.bed.gz`, and the sample name is taken from that filename. Other mosdepth files are ignored.
3. A BED file of the regions to report depth for (given with `-ipath_to_bedfile`, `.bed` or `.bed.gz`). Columns 4 and 5 are the gene and variant, which make the row label, e.g. `9  5073769  5073770  JAK2  V617F` gives `JAK2-V617F`. If the variant is `.`, the label is the gene alone.
4. A JSON config file setting the table's rows (given with `-iconfig_file`), e.g. `uranus_qc_workbook_config_v3.0.0.json` for MYE. Configs before v3.0.0, which set workbook cells, do not work with this version.

**Optional inputs**

None. `file_suffix` was removed in v1.1.1, as the app no longer writes workbooks.

**Output files**

1. `qc_tsv`: one tab-separated QC table, `<sample>_qc.tsv`. It always has a `Metric` / `Value` header, then one row per metric in the order the config sets, with exactly two fields on every row. For example, for MYE (made-up values; columns are separated by tabs):

    ```
    Metric	Value
    100x	99.61%
    250x	98.7%
    Contamination	0.012%
    Total reads M	45.3
    Fold 80	1.4
    Insert size	182 bp
    Sex check	True
    JAK2-V617F	5073770: 1891x
    ```

    eggd_generate_variant_workbook reads it by its `.tsv` suffix and adds it as a sheet. Values that look like numbers (e.g. `45.3`) become numbers; `%` and `bp` values stay as text.

**Inputs and outputs changed in v1.1.1**

The folder path inputs were replaced with file inputs so eggd_conductor can run the app, and the app now writes a QC table instead of workbooks:

| v1.1.0 | v1.1.1 |
|---|---|
| `-ipath_to_multiqc_folder` (string) | `-imultiqc_files` (array:file) |
| `-ipath_to_mosdepth_folder` (string) | `-imosdepth_files` (array:file, one sample's mosdepth output) |
| `-ipath_to_reports_folder` (string) | removed |
| `-ifile_suffix` (string) | removed |
| output `annotated_reports` (array:file, workbooks) | output `qc_tsv` (file, `<sample>_qc.tsv`) |
| config v2.2.0 (workbook cells) | config v3.0.0 (table rows) |

**Example**

One job per sample (eggd_conductor launches one for each sample after MultiQC):

```
PROJECT=project-xxxx
RUN=/output/<run_name>
SAMPLE=<sample ID>

per_base=$(dx find data --path "$PROJECT:$RUN/eggd_mosdepth-1.1.0/" --name "*${SAMPLE}*_markdup.per-base.bed.gz" --brief)

dx run eggd_qc_to_workbooks \
  $(dx find data --path "$PROJECT:$RUN/eggd_MultiQC/multiqc_data/" --name "*.txt" --brief | sed 's/^/-imultiqc_files=/') \
  -imosdepth_files="$per_base" \
  -ipath_to_bedfile="project-Fkb6Gkj433GVVvj73J7x8KbV:file-J9VZ1J04GYpqYJfj4QG2F9jB" \
  -iconfig_file="project-Fkb6Gkj433GVVvj73J7x8KbV:/dynamic_files/multiqc_to_workbooks_config/uranus_qc_workbook_config_v3.0.0.json" \
  --destination "$PROJECT:$RUN/eggd_qc_to_workbooks-1.1.1"
```

`-imosdepth_files` can be just the sample's per-base file, as here, or the sample's whole eggd_mosdepth output, as eggd_conductor passes it.

## When does the job fail? ##

The job stops with an error, rather than writing an incomplete table, if:

| Problem | Message |
|---|---|
| Two files in `multiqc_files` or `mosdepth_files` have the same name | `Duplicate file names found in multiqc_files input` (or `mosdepth_files`) |
| `mosdepth_files` has no per-base file, or more than one (e.g. two samples' files) | `Expected exactly one *_markdup.per-base.bed.gz file in mosdepth_files, found <n>` |
| The sample is missing from the MultiQC general stats, HsMetrics or sex check table | `Sample <sample> not found in MultiQC QC tables (general stats, HsMetrics and sex check)` |
| A required MultiQC file is missing (including both the sex check and somalier tables) | `Required MultiQC file missing: <file>` |
| The config has no `tsv_rows`, or is missing a `multiqc_file_names` entry (e.g. a config before v3.0.0) | `Missing required config values: <names>` |
| The config names a metric the app doesn't know | `Unknown metric in config tsv_rows: <metric>` |

The first two messages are the job's failure message. The others are in the job log, and the job's failure message is DNAnexus's general error.

A single missing value does not stop the job: it is written as `NA` (see above).
