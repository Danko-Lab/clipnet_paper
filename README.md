# CLIPNET paper

[![Nature Genetics](https://img.shields.io/badge/Nature%20Genetics-10.1038%2Fs41588--026--02865--8-blue)](https://doi.org/10.1038/s41588-026-02865-8)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.10597357.svg)](https://doi.org/10.5281/zenodo.10597357)

Scripts and notebooks to reproduce figures in the CLIPNET paper in *Nature Genetics* ([10.1038/s41588-026-02865-8](https://doi.org/10.1038/s41588-026-02865-8)). Code for generating new predictions and feature interpretations with CLIPNET is available in the [clipnet repo](https://github.com/Danko-Lab/clipnet/) (TensorFlow) and [PersonalBPNet](https://github.com/adamyhe/PersonalBPNet/) (PyTorch port and reimplementation).

## Install dependencies

Dependencies used to produce plots are listed in `requirements.txt`. To install them, run:

```bash
# Either use conda/mamba or python venv to isolate installation
mamba create -n clipnet-paper -c conda-forge -c bioconda python=3.9
mamba activate clipnet-paper
pip install -r requirements.txt
```

## Code/Notebooks

Jupyter notebooks to reproduce figures used in the paper are organized by analysis type. While we provide some scripts/instructions to calculate predictions and feature interpretations (we haven't written many of these up, so please just raise an issue if you want clarification on something), many of these calculations will be very time/resource-intensive. As a result, for the purposes of reproducing the figures in the paper, we assume precalculated predictions and feature interpretations, which we have archived on Zenodo.

## Downloads

Training data and data to reproduce figures are available at [10.5281/zenodo.10597357](https://doi.org/10.5281/zenodo.10597357). To preserve directory structure, we packaged the data into tar files, divided roughly by figure/analysis. For a description of these files, see the `DOWNLOADS_README.md` file.

## Citing

If you use this repository or CLIPNET, please cite (see [CITATION.cff](CITATION.cff)):

- He, A. Y. & Danko, C. G. (2026). [Dissection of core promoter syntax through single-nucleotide-resolution modeling of transcription initiation](https://doi.org/10.1038/s41588-026-02865-8). *Nature Genetics*.

```bibtex
@article{he2026clipnet,
  title = {Dissection of core promoter syntax through single-nucleotide-resolution modeling of transcription initiation},
  author = {He, Adam Y. and Danko, Charles G.},
  journal = {Nature Genetics},
  year = {2026},
  doi = {10.1038/s41588-026-02865-8},
  url = {https://doi.org/10.1038/s41588-026-02865-8}
}
```
