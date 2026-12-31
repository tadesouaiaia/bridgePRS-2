# BridgePRS-2

From the folder containing the program and `data/`, run either command.

```sh
./bridgePRS-2 tutorial    # Walk through an example
./bridgePRS-2 gui         # Choose your own data and run an analysis
```

In Windows PowerShell, use `.\bridgePRS-2.exe tutorial` or `.\bridgePRS-2.exe gui`.

BridgePRS-2 builds polygenic scores for one population or combines information
from several ancestries. For more information, see www.bridgePRS.net.

## Tutorial

Press Enter at each prompt to run the example with an African (AFR) target
and a European (EUR) base. The example uses simulated phenotypes and a small
1000 Genomes reference panel.

Open `tests/demo/BridgePRS-2_run.pdf` to see the results. Each new tutorial
gets its own folder, starting with `tests/demo-1/` for the second run.

## Your own data

Start the GUI from a graphical desktop terminal. BridgePRS-2 uses GTK 3 on
Linux, AppKit on macOS and Win32 on Windows. Linux loads the GTK 3 runtime
(`libgtk-3.so.0`) when you run `gui`. On Ubuntu 24.04 the package is
`libgtk-3-0t64`.

1. Choose a workflow and a run folder. For a full analysis, enter the target
   first, then add one to three bases for the same trait.
2. Choose the **LD reference folder**, then select **LD population** from
   the ID lists found there. The demo folder `data/1000G_sample/` offers
   **AFR**, **EAS** and **EUR**. Use **AFR** for the target and **EUR** for the base.
3. Select the GWAS summary statistics. For chromosome files, select one
   numbered file. The GUI finds the rest. Check the column names, effect allele
   and discovery sample size.
   Choose **Next** to check the files, headers and LD reference IDs.
4. Choose **Review Settings and Run** to see the command and edit the config paths.
   Select **Save Config Files and Exit** to save the command for later or
   **Run** to follow the analysis in the window and the terminal.

When the analysis finishes, the **Completed** window shows the results folder
and the PDF report. The first run saves the report in
`output-1/results/plots/BridgePRS_plots.pdf` and the configs and `command.txt`
in `output-1/`. On Windows and on Linux desktops without an embedded PDF
viewer, the report opens in the default PDF application.

## Command line

Use one config file per study. The **target** is the population you want to
predict. Each **base** contributes an additional GWAS. List the target first
and choose a new or empty output directory with `-o`.

```sh
./bridgePRS-2 pipeline go --config_files data/afr.config data/eur.config -o tests/fit
./bridgePRS-2 tools plot tests/fit
```

This runs the default tutorial analysis and creates `tests/fit/plots/BridgePRS_plots.pdf`.
In `tests/fit/prs-combined_AFR-EUR/`, read the `Weighted` column in
`AFR_weighted_combined_preds.dat` for individual scores and the `effect` column
in `AFR_weighted_combined_snp_weights.dat` for SNP weights.

For a single population, supply just the target config. To add a second base,
append `data/eas.config` after `data/eur.config`.

### Choose tuning data

`--tuneData` sets the choice for both stages of a full run or the current
stage of a separate run.

- `auto` (default) selects tuning data for each study separately.
- `indiv` uses genotypes and tuning phenotypes.
- `sumstats` uses GWAS summary statistics and a matched LD reference.

For ridge regression, `auto` selects individual tuning when both genotypes
and tuning phenotypes are available. Otherwise it selects summary statistics.
Optional validation phenotypes evaluate the final score. Use separate
participants for discovery, tuning and validation.

In `pipeline go`, `--baseTuneData` and `--targetTuneData` override the global
setting for their respective stages. This example tunes the EUR base with
summary statistics and the AFR target with individual records.

```sh
./bridgePRS-2 pipeline go --config_files data/afr.config data/eur.config \
    --baseTuneData sumstats --targetTuneData indiv -o tests/mixed
```

### Estimate SNP effects

- `--estimator rr` (default) uses Bayesian ridge regression. With bases,
  it updates the fitted base priors using the target GWAS.
- `--estimator cs` uses continuous shrinkage with GWAS summaries and LD.
  It shares SNP-specific shrinkage across studies.
- Add `--crossCorrs` to estimate effect correlations between studies.
  RR estimates each target–base pair separately. CS estimates correlations
  across studies on each chromosome.

Include GWAS standard errors for CS and for RR with `--crossCorrs`.
Use independent studies and ancestry-matched LD panels.

### Reuse a base

Build a base once and use it with different targets and tuning data.

```sh
./bridgePRS-2 pipeline base data/eur.config --tuneData sumstats -o tests/eur

./bridgePRS-2 pipeline target data/afr.config --model tests/eur/base-model.config \
    --tuneData indiv -o tests/afr

./bridgePRS-2 pipeline target data/eas.config --model tests/eur/base-model.config \
    --tuneData sumstats -o tests/eas
```

Keep the entire base directory together. By default a summary base saves
five fold-specific priors for RR summary tuning and a full-GWAS refit for
individual tuning. CS uses the saved discovery GWAS and refits effects for
each target. Keep the base LD panel available for CS and for RR with
`--crossCorrs`.

For direct portability, use `--port` in place of the target tuning and estimator
options. This applies the saved weights directly to target genotypes.

## Config files

Use `data/afr.config`, `data/eur.config` and `data/eas.config` as templates.
Paths are relative to the config file.

- **GWAS** — Set `POP`, `SUMSTATS_SIZE` and either `SUMSTATS_FILE` for one
  genome-wide file with a chromosome column or `SUMSTATS_PREFIX` and
  `SUMSTATS_SUFFIX` for numbered files.
- **Columns** — Supply variant ID, effect allele, other allele, effect size
  and P value. Use exact header names for overrides, such as `SSF-ALT=A1`
  for the effect allele and `SSF-REF=REF` for the other allele.
- **LD reference** — Set `LD_PATH` to the folder with `chr1.bed`, `chr1.bim`,
  `chr1.fam` and the other chromosomes. `LDPOP=AFR` selects `AFR_IDs.txt`.
  `SNP_FILE` lists variant IDs, one per line. The GUI can generate this list.
- **Individual data** — Set `GENOTYPE_PREFIX` and the relevant
  `TUNING_PHENOTYPES` or `VALIDATION_PHENOTYPES` paths. Match IDs to the
  genotype files. Select the trait with `--phenotype` (default `y`).
- **Binary traits** — Use `--binary 1` for 0/1 outcomes. For logistic GWAS,
  specify `EFFECT_TYPE=LOGOR` or `EFFECT_TYPE=OR`, standard errors and
  discovery counts `N_CASES` and `N_CONTROLS`. Use `SE_SCALE=OR` for
  standard errors on the odds-ratio scale.

To check every GWAS row before fitting, substitute your config paths here.

```sh
./bridgePRS-2 tools setup --config_files data/afr.config data/eur.config --full-check -o tests/check
```

The proposed command is in `tests/check/run-command.txt`. For more examples,
run `./bridgePRS-2 pipeline go --help` or `./bridgePRS-2 tools --help`.

## Build from source

Use GNU Make, a C compiler and a C++17 compiler. Run the build from the
folder containing this README. The Makefile uses the libraries in `src/third_party/`.

**Linux and macOS**

Use GCC or Clang on Linux. On macOS, use the Xcode Command Line Tools.
The Makefile compiles the macOS window with Apple Clang in Objective-C++
mode and links AppKit.

```sh
make -C src -j2
./bridgePRS-2 --version
```

**Windows** (MinGW-w64 shell with GCC and G++)

```sh
make -C src -j2 CC=gcc CXX=g++ PROGRAM=../bridgePRS-2.exe
./bridgePRS-2.exe --version
```

The executable included here is the Linux build. See `src/licenses/` for the
original BridgePRS license and runtime notices, and `src/third_party/` for
the Eigen, glmnetpp and zlib notices.
