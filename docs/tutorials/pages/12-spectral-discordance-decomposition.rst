.. _tutorial-12:
.. _tutorial-spectral-discordance-decomposition:

.. _tutorial-12-spectral-discordance-decomposition:

Tutorial 5: Spectral discordance decomposition
==============================================

Objectives
----------

Summarize how gene trees vary across bipartitions, inspect clusters of gene
trees, and compare the result with a branch-length-weighted analysis.

Prerequisites and working directory
-----------------------------------

Install :doc:`PhyKIT </getting_started/index>` and create a working directory.
Save the tutorial files there under the listed names, then run the commands
from that directory.

.. code-block:: shell

   mkdir phykit-tutorial-05
   cd phykit-tutorial-05

Download these example files into that directory.

- :download:`Mammal phylogeny </data/tree_simple.tre>`
- :download:`Gene trees </data/gene_trees_simple.nwk>`

Related command references
--------------------------

- :doc:`Spectral Discordance </reference/commands/spectral_discordance>`

Workflow
--------

Gene tree discordance is commonly summarized per-branch (e.g., gCF/gDF),
but this loses the global structure of tree-space variation. Spectral
discordance decomposition uses PCA on a bipartition presence/absence
matrix to ordinate gene trees and spectral clustering to identify groups of
genes that share alternative topologies.

|

Step 1: Run basic analysis
**************************

Run the spectral discordance command with a set of gene trees and an
optional species tree:

.. code-block:: shell

   phykit spectral_discordance \
       -g gene_trees_simple.nwk \
       -t tree_simple.tre

This prints a summary including variance explained per PC, top bipartition
loadings, and cluster assignments. Species-tree bipartitions are marked
with ``*`` in the loadings output.

|

Step 2: Generate plots and JSON output
***************************************

Add ``--plot`` for scatter and eigengap plots, and ``--json`` for
machine-readable output:

.. code-block:: shell

   phykit spectral_discordance \
       -g gene_trees_simple.nwk \
       -t tree_simple.tre \
       --plot sd_output \
       --json > sd_results.json

This produces ``sd_output_scatter.png`` (PC1 vs PC2 colored by cluster) and
``sd_output_eigengap.png`` (eigengap bar chart showing the chosen K).

.. image:: /_static/img/spectral_discordance_example_scatter.png
   :alt: PhyKIT spectral discordance example scatter figure
   :align: center
   :width: 80%

|

.. image:: /_static/img/spectral_discordance_example_eigengap.png
   :alt: PhyKIT spectral discordance example eigengap figure
   :align: center
   :width: 80%

|

Step 3: Customize analysis
**************************

Use ``--metric wrf`` for branch-length weighted analysis, ``--clusters K`` to
override auto-detected cluster count, or ``--n-pcs`` and ``--top-loadings``
to control output detail:

.. code-block:: shell

   phykit spectral_discordance \
       -g gene_trees_simple.nwk \
       --metric wrf \
       --clusters 4 \
       --n-pcs 5 \
       --top-loadings 10

|

Expected artifacts
------------------

The plotting command writes ``sd_results.json``, ``sd_output_scatter.png``,
and ``sd_output_eigengap.png``. Check the JSON for cluster assignments and
bipartition loadings.

Troubleshooting
---------------

- Run ``phykit <command> --help`` to compare an invocation with the live interface.
- Confirm that downloaded files are in the current working directory and retain
  the filenames shown in the tutorial.
- For parsing errors, compare taxon names exactly across alignments, trees, and
  trait tables, including capitalization and underscores.
- See :doc:`Troubleshooting </troubleshooting/index>` for installation, format,
  and error-reporting guidance.
