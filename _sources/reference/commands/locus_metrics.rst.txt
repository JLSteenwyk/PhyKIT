.. _cmd-locus_metrics:
.. _command-locus_metrics:

Locus metrics
=============

Score every locus in a dataset with one command and filter loci by the results.

Command identity
----------------

:Canonical command: ``locus_metrics``
:Handler: ``locus_metrics``
:Aliases: score_loci
:Standalone executables: pk_locus_metrics, pk_score_loci
:Categories: Alignment & dataset utilities

Runtime interface
-----------------

.. include:: /_generated/commands/locus_metrics.inc

Guidance, interpretation, and examples
--------------------------------------

Phylogenomic datasets are often filtered by information content, composition,
clock-likeness, or taxon occupancy before inference. This command calculates
those metrics for all loci at once and writes one table with a row per locus.
Each value comes from the same calculation as the matching single-file command.

.. code-block:: shell

   # Print every available metric
   phykit locus_metrics -a alignments.txt -t trees.txt

   # Keep loci that pass every cutoff, then build a supermatrix from them
   phykit locus_metrics -a alignments.txt -t trees.txt \
       --min occupancy 0.7 --min pis 100 \
       --max rcv 0.35 --max dvmc p75 \
       -o loci
   phykit create_concatenation_matrix -a loci.kept_alignments.txt -p matrix

   # Collect the gene trees of the same loci for a summary method
   xargs cat < loci.kept_trees.txt > gene_trees.nwk

Inputs
^^^^^^

Provide a list of alignments, a list of gene trees, or both, with one path per
line. Blank lines and lines starting with ``#`` are skipped. Paths are relative
to the working directory, as in :doc:`create_concatenation_matrix`.

Each alignment is paired with the tree on the same line of the other list. The
command stops if the lists differ in length, if file names show that the lists
are in different orders, or if a tree has tips that its alignment lacks. File
names that share nothing cannot be checked, so confirm the pairs in the
``alignment`` and ``tree`` columns. If any file cannot be read, the command
reports all such files and writes no results.

Metrics
^^^^^^^

.. list-table::
   :header-rows: 1
   :widths: 34 18 48

   * - Column (alias)
     - Input
     - Meaning
   * - ``number_of_taxa`` (``taxa``)
     - either
     - Taxa with data. In alignments, sequences made only of gaps or ambiguous
       characters are not counted.
   * - ``occupancy`` (``occ``)
     - either
     - ``number_of_taxa`` divided by the number of taxa with data in at least
       one listed locus
   * - ``alignment_length`` (``al``)
     - alignment
     - :doc:`alignment_length`
   * - ``alignment_length_no_gaps`` (``alng``)
     - alignment
     - :doc:`alignment_length_no_gaps`
   * - ``parsimony_informative_sites`` (``pis``),
       ``percent_parsimony_informative_sites`` (``percent_pis``)
     - alignment
     - :doc:`parsimony_informative_sites`
   * - ``variable_sites`` (``vs``), ``percent_variable_sites`` (``percent_vs``)
     - alignment
     - :doc:`variable_sites`
   * - ``gc_content`` (``gc``)
     - alignment
     - :doc:`gc_content`; NA for protein alignments
   * - ``rcv``
     - alignment
     - :doc:`relative_composition_variability`
   * - ``pairwise_identity`` (``pi``)
     - alignment
     - Mean from :doc:`pairwise_identity`
   * - ``evolutionary_rate`` (``evo_rate``)
     - tree
     - :doc:`evolutionary_rate`
   * - ``treeness`` (``tness``)
     - tree
     - :doc:`treeness`
   * - ``dvmc``
     - tree
     - :doc:`degree_of_violation_of_a_molecular_clock`
   * - ``lb_score_sd``
     - tree
     - Standard deviation from :doc:`long_branch_score`
   * - ``mean_support`` (``support``)
     - tree
     - Mean from :doc:`bipartition_support_stats`
   * - ``treeness_over_rcv`` (``toverr``)
     - both
     - :doc:`treeness_over_rcv`
   * - ``saturation_slope`` (``sat``)
     - both
     - Slope from :doc:`saturation`; values near 1 indicate less saturation
   * - ``saturation_distance_from_one``
     - both
     - Absolute difference between the slope and 1; lower values indicate less
       saturation

Values are rounded to four decimal places. A metric that is undefined for a
locus is ``NA``. This applies to branch-length metrics of a tree without branch
lengths, and to ``pairwise_identity``, ``dvmc``, ``lb_score_sd``, and saturation
for loci with fewer than three taxa. ``mean_support`` needs one number per node,
so it is also ``NA`` for combined labels such as ``95.2/100``.

Taxon names must match across files for occupancy to be meaningful. DVMC depends
on where a tree is rooted, and many programs write unrooted trees. The command
warns when a tree has three or more branches at the root. Consider rooting gene
trees with :doc:`root_tree` and pruning outgroups with :doc:`prune_tree` first.

Filtering
^^^^^^^^^

``--min`` and ``--max`` each take a metric and a value, can be repeated, and
include the cutoff itself. A locus is kept when it passes every cutoff, and an
undefined value never passes. Cutoffs are compared with the rounded values in
the table.

Write a cutoff as ``pN`` to use the Nth percentile, so ``--max dvmc p75`` keeps
the three quarters of loci with the lowest DVMC. Percentiles are calculated from
all loci with a value, before any filter is applied. No single cutoff suits
every dataset. Repeating an analysis with several cutoffs shows how much the
result depends on that choice.

``--min occupancy`` removes loci with too few taxa. To remove taxa found in too
few loci, use :doc:`occupancy_filter`.

Outputs
^^^^^^^

Without ``--output-prefix``, the table is printed. With it, the command prints a
summary and writes these files:

* ``<prefix>.tsv``: one row per locus. With ``--min`` or ``--max``, the last two
  columns are ``kept`` and ``failed_filters``.
* ``<prefix>.kept_alignments.txt`` and ``<prefix>.kept_trees.txt``: paths of the
  loci that passed, as written in the input lists. These are written only when
  ``--min`` or ``--max`` is used.

``--json`` returns the same rows with the value used for each cutoff and the
number of loci that failed it.
