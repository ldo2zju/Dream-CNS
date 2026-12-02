# Software environments

Use Python 3.11 or newer for the command-line runners. They use the standard library. The bulk and reference modules run in separate R 4.4.3 environments. Run the commands below from the root of the code bundle. Conda activation must be available in the shell.

## Apple Silicon macOS

The explicit specifications pin the conda-forge and Bioconda artifacts in the dependency closure of the working environments. Use them on macOS arm64. Network access is needed to download the dependencies. For R packages that compile from source, install the Xcode Command Line Tools and make CMake available on the shell PATH. The single-cell build specification includes the conda C, C++ and Fortran compilers installed on the analysis machine.

```bash
conda create -y -n dream-bulk --file environment/bulk-osx-arm64.explicit.txt
conda create -y -n dream-scrna --file environment/scrna-osx-arm64.explicit.txt

conda activate dream-scrna
Rscript --vanilla environment/restore_scrna.R
Rscript --vanilla environment/check.R scrna
conda activate dream-bulk
Rscript --vanilla environment/check.R bulk
```

The single-cell R overlay restores 34 packages in dependency order. It covers CRAN and Bioconductor packages installed separately or updated after the conda installation, and two GitHub packages. The pinned revisions are Monocle3 1.4.27 at `536f1033d6de7c957f26a1f403f81efbd825e0db` and speedglm 0.3-4 at `ca34b4e53319424b60c442bb550adf3574b4bfec`. BPCells 0.3.1 and MuSiC 0.2.0 are included as conda builds. The exact source order and upstream locations are recorded in [scrna-R-sources.tsv](scrna-R-sources.tsv).

To obtain the two interpreter paths for the full run, use:

```bash
conda run -n dream-bulk Rscript --vanilla -e 'cat(file.path(R.home("bin"), "Rscript"), "\n")'
conda run -n dream-scrna Rscript --vanilla -e 'cat(file.path(R.home("bin"), "Rscript"), "\n")'
```

## Other platforms

The `*-portable.yml` files pin the conda R package versions without architecture-specific builds. They provide a starting point on Linux and other platforms with a compatible R 4.4.3 conda toolchain. The solver must have compatible builds from the indicated channels. Complete the same single-cell overlay and checks after creating both environments.

```bash
conda env create -f environment/bulk-portable.yml
conda env create -f environment/scrna-portable.yml
```

## Verification

The manuscript analyses were run on macOS arm64 with the existing R installations. In that configuration, `check.R` verified the versions of 118 packages in the bulk environment and 227 packages in the reference environment. It loaded the namespaces that the analyses request directly and checked the recorded GitHub commits. The single-cell restoration script was also exercised on this existing installation, where all pinned source packages were already present. A fresh installation from remote package archives and installation on other operating systems have not been tested. The two tab-separated version lists record direct and transitive R dependencies for comparison.
