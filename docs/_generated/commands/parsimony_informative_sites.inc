Synopsis
^^^^^^^^

.. code-block:: text

   phykit parsimony_informative_sites <alignment> [--verbose] [--sequence-type <sequence_type>] [--json]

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
   * - ``alignment``
     - true
     - str
     - required
     - any
   * - ``-v, --verbose``
     - false
     - boolean
     - false
     - any
   * - ``--sequence-type``
     - false
     - string
     - auto
     - auto, dna, protein
   * - ``--json``
     - false
     - boolean
     - false
     - any

Output and errors
^^^^^^^^^^^^^^^^^

``--json`` provides the command's structured JSON representation. Unless the guidance below states otherwise, results are emitted as command output. Invalid command syntax exits with status 2. Input
validation and scientific limitations are described in the guidance below.
