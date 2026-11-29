Synopsis
^^^^^^^^

.. code-block:: text

   phykit topology_robustness --scores <scores> [--score-type <score_type>] --baseline <baseline> [--coordinates <coordinates>] [--min-margin <min_margin>] --output-prefix <output_prefix> [--json]

Arguments
^^^^^^^^^

This table is generated from the live command parser. It is the authoritative
source for accepted spellings, required arguments, types, defaults, and choices.

.. list-table::
   :header-rows: 1
   :widths: 28 10 12 18 20

   * - Argument
     - Required
     - Type
     - Default
     - Choices
   * - ``--scores``
     - true
     - string
     - required
     - any
   * - ``--score-type``
     - false
     - string
     - log-likelihood
     - log-likelihood, quartet-support
   * - ``--baseline``
     - true
     - string
     - required
     - any
   * - ``--coordinates``
     - false
     - string
     - none
     - any
   * - ``--min-margin``
     - false
     - float
     - 0.0
     - any
   * - ``--output-prefix, -o``
     - true
     - string
     - required
     - any
   * - ``--json``
     - false
     - boolean
     - false
     - any

Output and errors
^^^^^^^^^^^^^^^^^

``--json`` provides the command's structured JSON representation. Output-file options: ``--output-prefix``. Invalid command syntax exits with status 2. Input
validation and scientific limitations are described in the guidance below.
