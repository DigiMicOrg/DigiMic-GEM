# DigiMic-GEM

DigiMic-GEM builds genus-level genome-scale metabolic models (GEMs) from 16S amplicon data, estimates microbial consumer–resource model (MiCRM) parameters, and uses DigiMicPy to simulate the community. It compares the simulated genus-level relative abundances with the 16S observations. For the solver API and parameter definitions, see [DigiMicPy](https://github.com/DigiMicOrg/DigiMicPy).

## Install from source

Install Git and Conda before starting. The Conda environment provides Python 3.11 or later, R/DADA2, and the command-line tools used for reference genome selection and GEM reconstruction.

From a directory where you want to keep both source checkouts, run:

```bash
git clone https://github.com/DigiMicOrg/DigiMic-GEM.git
git clone https://github.com/DigiMicOrg/DigiMicPy.git
cd DigiMic-GEM
conda env create -f environment.yml
conda activate micrm16s
python -m pip install -e ../DigiMicPy -e ./amplicon_to_gem -e ./gem_traits -e .
python -m pip check
python main.py --help
```

If you already have a DigiMicPy checkout next to `DigiMic-GEM`, skip its clone command. Run the workflow commands below from the `DigiMic-GEM` directory with the environment active.

If you already have both ASV tables and a GEM catalog, you can use an existing Python 3.11+ environment and run the same three Python commands after cloning. This input mode skips DADA2, reference genome selection, and gapseq.

The workflow needs network access to retrieve reference data. Building the MicrobeAtlas prior for the first time requires approximately 3.6 GB of downloads and 16 GB of temporary disk space. Allow additional space for FASTQ files, reference genomes, and GEMs.

## Python API

The `DigiMic-GEM` distribution exposes the `digimic_gem` Python namespace.
Import the workflow stages from that namespace:

```python
from digimic_gem import build_gems, load_community, prepare_traits
```

- `build_gems` runs the 16S-to-GEM stage and returns ASV table locations and a GEM catalog.
- `load_community` reads a community's ASV and read-count tables.
- `prepare_traits` creates an estimator for communities that share a GEM catalog.

The [step-by-step recipe](https://digimic.org/DigiMic-Recipes/real-data.html)
uses these imports and then calls DigiMicPy's `solve_micrm` directly.

## Prepare 16S data

Create a `16data/` directory in the project and put your per-sample FASTQ files there. The workflow scans it recursively for `.fastq`, `.fq`, `.fastq.gz`, and `.fq.gz` files.

```text
DigiMic-GEM/
├── config.toml
├── main.py
└── 16data/
    ├── soil_A_R1.fastq.gz
    ├── soil_A_R2.fastq.gz
    └── soil_B.fastq.gz
```

- This example produces two communities, `soil_A` and `soil_B`.
- The workflow recognizes paired-read suffixes such as `_R1` / `_R2`, `_1` / `_2`, and `_R1_001` / `_R2_001`. DADA2 uses only the forward reads, so the R2 file is optional.
- Provide one forward FASTQ per community. If a sample spans several sequencing lanes, combine its forward-read files first. The filename determines the community name, even across different subdirectories.
- To use another input directory, set `[paths].raw_data` in [config.toml](config.toml), for example to `"/data/study/fastq"`. Relative paths in the `[paths]` section resolve against the configuration file's directory. Use an absolute path for a custom `gapseq_db`.

## Quick start

### Run from FASTQ

```bash
python main.py --config config.toml
```

Use `--community` repeatedly to select communities for downstream processing. When starting from FASTQ, the workflow scans and denoises the input before applying this filter.

```bash
python main.py --config config.toml --community soil_A --community soil_B
```

### Run from existing ASV tables

```bash
python main.py --config config.toml --asv-dir /data/study/asv_tables
```

Point `--asv-dir` to the parent of the community directories. Put `asvs.csv` and `counts.csv` directly in each community directory or in its `01_dada2/` subdirectory. To reuse ASV tables produced by a previous run with the default paths, pass `--asv-dir results`.

```text
asv_tables/
└── soil_A/
    ├── asvs.csv
    └── counts.csv
```

- `asvs.csv` requires the case-sensitive columns `ASV,Sequence,Genus,Eligible`. You can add `Kingdom,Phylum,Class,Order,Family` to support reference genome selection and environmental prior matching. Set `Eligible` to `TRUE` for ASVs with a genus assignment that you want to use in modeling.
- `counts.csv` requires `ASV,count`. Provide one nonnegative read count per ASV and use the same ASV IDs in both files.

### Reuse both ASV tables and GEMs

```bash
python main.py --config config.toml \
  --asv-dir /data/study/asv_tables \
  --catalog /data/study/results/gem_catalog.csv \
  --community soil_A
```

The catalog requires `genus,accession,xml_path,status` columns. Set `status` to `ok` for usable models. Each `xml_path` points to a final SBML XML file and may be absolute or relative to the catalog directory. Keep `genome-draft.xml` and `genome-Transporter.tbl` beside the final XML because trait estimation uses them to verify evidence for uptake. When moving models between machines, copy both companion files and check the XML paths in the catalog. Relative paths passed to `--asv-dir` and `--catalog` resolve against the shell's working directory.

## Configuration

| Setting | Purpose |
| --- | --- |
| `paths.raw_data` | Raw FASTQ directory. Defaults to `16data/`. |
| `paths.databases`, `paths.genomes`, `paths.gems` | Cache directories for reference data, reference genomes, and GEMs |
| `paths.results` | Output directory. Defaults to `results/`. |
| `compute.threads`, `compute.parallel_denoise`, `compute.parallel_gems` | Thread budget and parallel job counts for denoising and reconstruction |
| `denoise.trim_left`, `denoise.max_trunc_len` | Number of bases trimmed from the left and maximum truncation length |
| `denoise.silva_trainset`, `parameters.madin_traits` | Paths to an existing SILVA training set and Madin trait table |
| `genomes.max_candidates`, `genomes.family_fallback` | Number of candidate genomes and whether to allow a reference from another genus in the same family |
| `parameters.min_genera` | Minimum number of modelable genera per community. Defaults to 2. |
| `prior.environment` | MicrobeAtlas environment class. Defaults to `soil`. |
| `micrm.feed_total`, `micrm.turnover` | Total feed concentration used in calibration and resource turnover rate |
| `micrm.initial_total`, `micrm.biomass`, `micrm.t_end` | Initial total resources, initial biomass per genus, and integration end time |
| `micrm.resource_cap`, `micrm.detection_limit` | Calibration resource cap relative to K and simulated relative-abundance threshold for counting retained genera |

## Outputs and interpretation

| Default path | Contents |
| --- | --- |
| `results/<community>/01_dada2/` | ASV annotations, read counts, quality-control outputs, and DADA2 logs. When reusing ASV tables, the workflow reads them from the supplied directory. |
| `results/gem_catalog.csv` | Genus names, reference accessions, model paths, and build status. When reusing a catalog, the workflow reads the supplied file. |
| `results/model_errors.json` | Models that could not be used for parameterization and the associated errors |
| `results/<community>/digimic/inputs/` | Genus and resource indices, observed read counts, maintenance rates, K, and environmental priors |
| `results/<community>/digimic/parameter_audit.json` | Trait-estimation records for genus–resource pairs |
| `results/<community>/digimic/binary_leakage.csv` | Leakage products and whether they belong to the simulated resource panel |
| `results/<community>/digimic/parameters.npz` | GEM-derived uptake estimates, affinity parameters, and parameters passed to the solver |
| `results/<community>/digimic/abundance_comparison.csv` | Observed and simulated relative abundances for each modeled genus |
| `results/<community>/digimic/comparison.png` | Genus-level relative abundance comparison plot |
| `results/digimic_summary.json` | Community status, Jensen–Shannon divergence, Bray–Curtis distance, and other metrics |

The comparison renormalizes observed abundances over the modeled genera and computes simulated abundances from biomass at `t_end`. The environmental prior informs uptake capacity. Resource supply is fitted using the same sample's 16S abundances, so the plot and metrics describe **in-sample fit**.

DigiMicPy 0.2.0 or later uses the same saturating uptake as calibration. The archived `half_saturation` vector stores the smallest positive finite K for each resource across genera, with `np.inf` for missing estimates and the sink. Leakage outside the modeled resource panel flows into a sink resource with zero uptake. In the NPZ archive, the final `resources` entry is `out_of_panel_sink` and corresponds to the extra resource dimension used by the solver. The `genome_uptake` and `affinity` arrays cover the original resource panel.

## Troubleshooting

- **Rscript, datasets, barrnap, mash, or gapseq is missing.** Activate the environment with `conda activate micrm16s`, then use `command -v` to check the tools listed in the error.
- **No FASTQ files found, or duplicate community names.** Verify `raw_data` and check that forward-read filenames map to unique community names after removing the FASTQ extension and forward-read suffix.
- **DADA2 did not produce ASV tables.** Check `01_dada2/dada2.log` and `read_stats.json` for read lengths, trimming, and filtering. After changing the inputs or denoising settings, set a new `paths.results` directory to avoid reusing completed denoising outputs.
- **Too few modelable genera or no usable GEMs.** Check for genus assignments and positive counts, then review the GEM catalog and `model_errors.json`. Verify that the draft model and transporter evidence files are present. Parameterization requires at least two genera with positive abundance, usable GEMs, and supported resources.
- **The latest run did not produce a comparison plot.** Check the CLI output and the `status` and `reason` fields in `digimic_summary.json` when available. An existing plot may be from an earlier run.
