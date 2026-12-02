.. _tutorial-16:
.. _tutorial-multi-regime-ou-models-ouwie:

.. _tutorial-16-multi-regime-ou-models-ouwie:

Tutorial 17: Multi-regime OU models (OUwie)
===========================================

Objectives
----------

Assign taxa to two regimes and compare models that allow different
evolutionary rates, optima, or strengths of attraction across regimes.

Prerequisites and working directory
-----------------------------------

Install :doc:`PhyKIT </getting_started/index>` and create a working directory.
Save the tutorial files there under the listed names, then run the commands
from that directory.

.. code-block:: shell

   mkdir phykit-tutorial-17
   cd phykit-tutorial-17

Download these example files into that directory.

- :download:`Mammal phylogeny </data/tree_simple.tre>`
- :download:`Continuous trait data </data/tree_simple_traits.tsv>`
- :download:`Regime assignments </data/tree_simple_regimes.tsv>`

Related command references
--------------------------

- :doc:`Ouwie </reference/commands/ouwie>`

Workflow
--------

PhyKIT's ``ouwie`` command (aliases: ``fit_ouwie``, ``multi_regime_ou``)
fits multi-regime Ornstein-Uhlenbeck models, analogous to R's OUwie
package (Beaulieu et al. 2012). These models allow different clades to
evolve toward different trait optima with potentially different rates.

|

Step 1: Prepare input files
*****************************

You need three files:

1. **Newick tree file** -- a phylogenetic tree in Newick format. The tree
   should include all taxa present in the trait and regime files.

2. **Trait data file** -- a tab-delimited file with two columns: taxon name
   and continuous trait value (no header row). Lines starting with ``#``
   are treated as comments.

   .. code-block:: none

      dog	1.1
      bear	1.9
      raccoon	1.5
      seal	1.8
      sea_lion	1.8
      cat	0.5
      weasel	1.7
      monkey	0.3

3. **Regime data file** -- a tab-delimited file with two columns: taxon
   name and discrete regime label (no header row). Regime labels can be
   any string (e.g., ``aquatic`` / ``terrestrial``, ``herbivore`` /
   ``carnivore``). Internal branch regimes are inferred via Fitch
   parsimony.

   .. code-block:: none

      dog	terrestrial
      bear	terrestrial
      raccoon	terrestrial
      seal	aquatic
      sea_lion	aquatic
      cat	terrestrial
      weasel	terrestrial
      monkey	terrestrial

|

Step 2: Run OUwie with all models
************************************

.. code-block:: shell

   phykit ouwie -t tree_simple.tre -d tree_simple_traits.tsv -r tree_simple_regimes.tsv

The example has 8 tips and two regimes. BM1 has the lowest AICc
(29.54) and an AICc weight of about 0.76 in this run. OUMA and OUMV
both have BIC about 24.37 at the displayed precision, so an optimizer
can change which appears first. These are relative rankings within
the candidate set. With so few tips, interpret regime-specific
parameters and apparent BIC ties cautiously.

|

Step 3: Run with a subset of models
**************************************

To compare only specific models, use ``--models``:

.. code-block:: shell

   phykit ouwie -t tree_simple.tre -d tree_simple_traits.tsv -r tree_simple_regimes.tsv --models BM1,OUM,OUMVA

|

Step 4: Interpret the output
******************************

The output table includes:

- **logLik** -- log-likelihood (higher = better fit)
- **AICc** -- small-sample corrected AIC (lower = better)
- **BIC** -- Bayesian Information Criterion (lower = better)
- **k** -- number of free parameters
- **AICc_w** -- AICc weight (relative support, sums to 1 across models)
- **Params** -- estimated parameter values

Key parameters:

- **sigma2** -- diffusion rate (BM rate of evolution)
- **alpha** -- rate of attraction toward the optimum under the OU model
- **theta** -- trait optimum for each regime (the value the trait is
  "pulled" toward)
- **z0** -- root ancestral state (BM models only)

|

Step 5: Model selection guidance
**********************************

- If **BM1** is best, a single Brownian motion rate explains the data.
- If **BMS** is best, different regimes evolve at different rates but
  without directional selection.
- If **OUM** is best, different regimes have different trait optima --
  the most common finding in comparative studies.
- If **OUMV** or **OUMA** is best, regimes differ in both optima and
  either rates (OUMV) or selection strength (OUMA).
- If **OUMVA** is best, all parameters are regime-specific. Be cautious
  with this model on small datasets as it has the most parameters (3R).

Use AICc for small datasets (n < 40 * k) and BIC when you prefer a
more conservative penalty on model complexity.

|

Step 6: JSON output for downstream analysis
**********************************************

.. code-block:: shell

   phykit ouwie -t tree_simple.tre -d tree_simple_traits.tsv -r tree_simple_regimes.tsv --json

The JSON output includes all model results, the best model by AICc and
BIC, regime labels, and parameter estimates. This is useful for
programmatic downstream analysis or integration into pipelines.

|

Comparison with R's OUwie
***************************

PhyKIT's OUwie implementation has been validated against R's OUwie
package (v2.10). BM1 matches R exactly. OUMA and OUMVA agree within
0.003-0.02 log-likelihood units. For OU1, OUM, and OUMV, PhyKIT's
multi-interval optimizer finds better OU optima than R's default
optimizer, which can get stuck at the BM boundary (alpha=0) on some
datasets.

|

Expected artifacts
------------------

The output reports eight tips and two regimes. Compare the AICc and BIC
rankings, and inspect parameter and fit diagnostics before interpreting the
more complex models.

Troubleshooting
---------------

- Run ``phykit <command> --help`` to compare an invocation with the live interface.
- Confirm that downloaded files are in the current working directory and retain
  the filenames shown in the tutorial.
- For parsing errors, compare taxon names exactly across alignments, trees, and
  trait tables, including capitalization and underscores.
- See :doc:`Troubleshooting </troubleshooting/index>` for installation, format,
  and error-reporting guidance.
