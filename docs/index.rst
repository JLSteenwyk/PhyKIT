.. _phykit:

.. rst-class:: docs-home

Analyze alignments, trees, and traits
=====================================

.. container:: docs-intro

   Use PhyKIT from the command line to summarize alignments, compare
   evolutionary trees, and model how traits evolve.

   .. container:: docs-home-actions

      :doc:`Browse commands <reference/index>`

First analysis
--------------

Install PhyKIT with Python 3.12–3.15. Download the
:download:`example alignment <data/Steenwyk_etal_mBio_2019_EOG091N44MS.aln.fa>`
and run these commands from the directory containing that file.

.. container:: docs-first-command

   .. code-block:: shell

      python -m pip install phykit
      phykit alignment_length Steenwyk_etal_mBio_2019_EOG091N44MS.aln.fa

Expected output is ``624`` aligned sites. See
:doc:`the installation guide <getting_started/index>` for virtual
environments and conda.

Start here
----------

.. container:: docs-paths

   :doc:`Find a command <reference/index>`
      Browse commands by analytical task and look up their arguments.

   :doc:`Follow a workflow <tutorials/index>`
      Start with :doc:`alignment information content <tutorials/pages/01-summarizing-information-content>`
      or browse the full set of tutorials.

   :doc:`Prepare input files <formats/index>`
      Check file formats, taxon names, and conventions for missing values.

   :doc:`Troubleshoot an error <troubleshooting/index>`
      Diagnose common problems with installation and input files.

Citation
--------

If you use PhyKIT, cite Steenwyk et al. (2021), *PhyKIT: a broadly applicable UNIX shell toolkit for
processing and analyzing phylogenomic data*, Bioinformatics,
`doi:10.1093/bioinformatics/btab096 <https://doi.org/10.1093/bioinformatics/btab096>`_.

The documentation covers PhyKIT |release|. Report the version you used.
`Download citation metadata (CFF) <https://jlsteenwyk.com/PhyKIT/CITATION.cff>`__
or :doc:`compare related tools and their papers <other_software/index>`.

.. toctree::
   :caption: Get started
   :hidden:

   getting_started/index
   tutorials/index

.. toctree::
   :caption: Reference
   :hidden:

   reference/index
   Input formats <formats/index>
   glossary/index
   All commands on one page <usage/index>

.. toctree::
   :caption: Help
   :hidden:

   troubleshooting/index
   frequently_asked_questions/index

.. toctree::
   :caption: Project
   :hidden:

   about/index
   Release notes <change_log/index>
   Compare tools <other_software/index>
