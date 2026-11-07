# AGENT-P

**AGENT-P** (Association of Gene Expression to Neuroimaging Traits Pipeline) is a Python package for **transcriptome-wide association studies (TWAS)** of brain traits. Website: https://agentp.rubinovlab.net/

It predicts how much each gene is expressed in the brain from a person's genotypes (genetically regulated gene expression, or GREx), and tests whether this predicted expression is associated with a trait, such as the volume of a brain region. It includes ready-to-use expression models from four TWAS methods in eight brain regions, and runs TWAS in two ways:

| TWAS | Input | AGENT-P class |
|---|---|---|
| **Summary-level** | GWAS summary statistics of the trait | `SummaryTWAS` |
| **Genotype-level** | genotypes, covariates, and trait values of individual subjects | `IndividualTWAS` |

AGENT-P can also separately run a GWAS with REGENIE, combine the results of all models into one p-value per gene as meta-analysis TWAS (ACAT), and make Manhattan and Miami plots.

**Try it online:** [example in Google Colab](https://colab.research.google.com/github/nhunghoang/agentp/blob/agentp-update-20261105/example/colab_example.ipynb) &nbsp;·&nbsp; **PyPI:** [agentp](https://pypi.org/project/agentp/)

## Quick start

AGENT-P runs on Linux and macOS. Install it with conda, which also installs the programs it uses (PLINK 2, bgenix, REGENIE, and R for FUSION):

```bash
git clone -b agentp-update-20261105 https://github.com/nhunghoang/agentp.git
cd agentp
conda env create -f environment.yml      # on a Mac with an Apple chip: CONDA_SUBDIR=osx-64 conda env create -f environment.yml
conda activate agentp
pip install --no-deps -e .
R CMD INSTALL agentp/external/plink2R/plink2R
```

Download the expression models ([`models.tar.gz`](https://drive.google.com/file/d/1llysnSFOut3E_g1omlgQfi-N5fptuuLa/view?usp=sharing), about 2 GB) and extract them into the `agentp` folder inside the repository:

```bash
cd agentp && tar -xzf ~/Downloads/models.tar.gz && cd ..
```

Run the example (2,000 example subjects; uses small example models that come with AGENT-P):

```bash
cd example
python run_example.py
```

## Usage

```python
from agentp import Project, SummaryTWAS, IndividualTWAS

project = Project('my_project')

# summary-level TWAS, from a GWAS
stwas = SummaryTWAS(project, 'JTI', 'caudate')
stwas.add_gwas('putamen_volume', 'putamen_volume_gwas.txt')
stwas.run_twas('putamen_volume')

# genotype-level TWAS, from individual-level data
project.set_subjects('subjects.txt')
project.add_covariates('covariates.txt')
project.add_phenotypes('phenotypes.txt')
project.add_genotypes('genotypes', 'chr*.bgen')

itwas = IndividualTWAS(project, 'JTI', 'caudate')
itwas.predict_grex()
itwas.run_twas('putamen_volume')
```

The results are saved in `my_project/sTWAS/JTI_caudate/` and `my_project/iTWAS/JTI_caudate/`, one table per trait.

## Documentation

| | |
|---|---|
| [Getting started](https://agentp.rubinovlab.net/getting-started.html) | requirements, installation (also with pip), the models and their codes |
| [Example](https://agentp.rubinovlab.net/example.html) | the Google Colab notebook, step by step |
| [Full run](https://agentp.rubinovlab.net/full-run.html) | input data, summary-level and genotype-level TWAS, results and plots, meta-analysis TWAS with ACAT, troubleshooting |

## Contact

[Mikail Rubinov](mailto:mika.rubinov@vanderbilt.edu), [Keyi Tang](mailto:keyi.tang@vanderbilt.edu), [Nhung Hoang](mailto:nhung.t.hoang@outlook.com). For bug reports and usage questions, please [open an issue](https://github.com/nhunghoang/agentp/issues).

## License

MIT (see `LICENSE`).
