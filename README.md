# PhyKIT — Phylogenomic analysis of alignments, trees, and traits

PhyKIT is a command-line toolkit for phylogenomics. It summarizes multiple sequence alignments, compares phylogenetic trees, and models trait evolution.

<p align="center">
  <a href="https://github.com/jlsteenwyk/phykit">
    <img src="https://raw.githubusercontent.com/JLSteenwyk/PhyKIT/main/docs/_static/img/phykit_logo.png" alt="PhyKIT logo" width="400">
  </a>
  <p align="center">
    <a href="https://jlsteenwyk.com/PhyKIT/">Docs</a>
    ·
    <a href="https://github.com/jlsteenwyk/phykit/issues">Report Bug</a>
    ·
    <a href="https://github.com/jlsteenwyk/phykit/issues">Request Feature</a>
  </p>
    <p align="center">
        <a href="https://github.com/JLSteenwyk/PhyKIT/actions" alt="Build">
            <img src="https://img.shields.io/github/actions/workflow/status/JLSteenwyk/PhyKIT/ci.yml?branch=main" alt="CI status on main">
        </a>
        <a href="https://codecov.io/gh/jlsteenwyk/phykit" alt="Coverage">
          <img src="https://codecov.io/gh/jlsteenwyk/phykit/branch/main/graph/badge.svg?token=0J49I6441V" alt="Code coverage on main">
        </a>
        <a href="https://github.com/JLSteenwyk/PhyKIT/graphs/contributors" alt="Contributors">
            <img src="https://img.shields.io/github/contributors/JLSteenwyk/PhyKIT">
        </a>
        <a href="https://bsky.app/profile/jlsteenwyk.bsky.social" target="_blank" rel="noopener noreferrer">
          <img src="https://img.shields.io/badge/Bluesky-0285FF?logo=bluesky&logoColor=fff">
        </a>
        <a href="https://x.com/jlsteenwyk" target="_blank" rel="noopener noreferrer">
          <img src="https://img.shields.io/badge/%40jlsteenwyk-000?logo=x&amp;logoColor=fff" alt="@jlsteenwyk on X">
        </a>
        <br />
        <a href="https://pepy.tech/badge/phykit">
          <img src="https://static.pepy.tech/personalized-badge/phykit?period=total&units=international_system&left_color=grey&right_color=blue&left_text=PyPi%20Downloads">
        </a>
        <a href="https://anaconda.org/bioconda/phykit">
          <img src="https://img.shields.io/conda/dn/bioconda/phykit?label=bioconda%20downloads" alt="Bioconda downloads">
        </a>
        <a href="https://usegalaxy.org/root?tool_id=toolshed.g2.bx.psu.edu%2Frepos%2Fpadge%2Fphykit%2Fphykit_alignment_based%2F0.1.0">
          <img src="https://img.shields.io/badge/usegalaxy-.org-brightgreen" alt="Run PhyKIT alignment tools on Galaxy Main">
        </a>
        <a href="https://lbesson.mit-license.org/" alt="License">
            <img src="https://img.shields.io/badge/License-MIT-blue.svg">
        </a>
        <br />
        <a href="https://github.com/JLSteenwyk/PhyKIT/actions/workflows/ci.yml">
            <img src="https://img.shields.io/badge/Python-3.12%20%7C%203.13%20%7C%203.14%20%7C%203.15-blue" alt="Supported Python versions: 3.12, 3.13, 3.14, and 3.15">
        </a>
        <a href="https://academic.oup.com/bioinformatics/article-abstract/37/16/2325/6131675?redirectedFrom=fulltext">
          <img src="https://zenodo.org/badge/DOI/10.1093/bioinformatics/btab096.svg">
        </a>
    </p>
</p>

[Installation](https://jlsteenwyk.com/PhyKIT/getting_started/) · [Command reference](https://jlsteenwyk.com/PhyKIT/reference/) · [Tutorials](https://jlsteenwyk.com/PhyKIT/tutorials/) · [File formats](https://jlsteenwyk.com/PhyKIT/formats/)

## Resources for agents

[Agent guide](https://github.com/JLSteenwyk/PhyKIT/blob/main/AGENTS.md) · [Documentation index](https://github.com/JLSteenwyk/PhyKIT/blob/main/docs/llms.txt) · [JSON command catalog](https://jlsteenwyk.com/PhyKIT/_static/commands.json)

## How to cite PhyKIT

Steenwyk et al. (2021). [PhyKIT: a broadly applicable UNIX shell toolkit for processing and analyzing phylogenomic data](https://doi.org/10.1093/bioinformatics/btab096). *Bioinformatics*.

[Download citation](https://jlsteenwyk.com/PhyKIT/CITATION.cff) · [Compare related tools and papers](https://jlsteenwyk.com/PhyKIT/other_software/)

## Quick Start

```shell
# install
pip install phykit
# run
phykit <function> <input file>
```

<br />

**Installation** <br />

**If you are having trouble installing PhyKIT, please contact the lead developer, Jacob L. Steenwyk, via [email](https://jlsteenwyk.com/contact.html) or [twitter](https://twitter.com/jlsteenwyk) to get help.**

To install using *pip*, we strongly recommend building a virtual environment to avoid software dependency issues. To do so, execute the following commands:
```shell
# create virtual environment
python -m venv .venv
# activate virtual environment
source .venv/bin/activate
# install phykit
pip install phykit
```

**Note, the virtual environment must be activated to use phykit.**

After using PhyKIT, you may wish to deactivate your virtual environment and can do so using the following command:
```shell
# deactivate virtual environment
deactivate
```

<br />

Similarly, to install from source, we strongly recommend using a virtual environment. To do so, use the following commands:
```shell
# download
git clone https://github.com/JLSteenwyk/PhyKIT.git
cd PhyKIT/
# create virtual environment
python -m venv .venv
# activate virtual environment
source .venv/bin/activate
# install
make install
```
To deactivate your virtual environment, use the following command:
```shell
# deactivate virtual environment
deactivate
```
**Note, the virtual environment must be activated to use phykit.**

<br />

To install via anaconda, execute the following command:
```shell
conda install bioconda::phykit
```
Visit here for more information:
https://anaconda.org/bioconda/phykit

<br />

To test phykit installation, launch the help message

```shell
phykit -h
```

## Release Maintenance

Publishing a stable GitHub release whose tag matches `phykit/version.py` starts
[Publish to PyPI](.github/workflows/publish-pypi.yml). It builds and checks the
wheel and source archive, uploads them to PyPI with trusted publishing (no stored
token), and attaches the same files to the release.

See the [Bioconda automation guide](scripts/bioconda/README.md) for release-triggered
recipe synchronization, credential setup, dry runs, and failure recovery.
