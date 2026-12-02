# Software setup

The December figures were rendered on Apple silicon running macOS 26.7.3 with R 4.5.1, Python 3.12.13 and Pandoc 3.9. The R packages used were survival 3.8.6, nnet 7.3.20, rmarkdown 2.31, knitr 1.51 and jsonlite 2.0.0. The direct Python versions are in [requirements.txt](../requirements.txt). Matplotlib and PyMuPDF use the static Roboto Condensed fonts bundled in the project.

## Set up on macOS arm64

From the project folder, use an existing Conda installation or micromamba to create the environment. The commands below use micromamba and select the same interpreter for every figure command.

```sh
micromamba create -y -p "$PWD/.local/figure-env" -f environment/clean-macos.yml
export PATH="$PWD/.local/figure-env/bin:$PATH"
export PANGLIOMA_PYTHON="$PWD/.local/figure-env/bin/python"
export PANGLIOMA_RSCRIPT="$PWD/.local/figure-env/bin/Rscript"
"$PANGLIOMA_PYTHON" -m pip install -r requirements.txt
Rscript Rscripts/check_environment.R
Rscript Rscripts/reproduce.R --check-public-inputs
```

If the software is already installed, point `PANGLIOMA_PYTHON` and `PANGLIOMA_RSCRIPT` to those executables. Run the R entry point with the same R installation. The December release was exercised with existing local runtimes in a separate copy of the package. The environment recipe specifies direct dependencies. A new installation and other operating systems have not been tested for this revision.
