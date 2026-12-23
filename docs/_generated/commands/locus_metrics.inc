Synopsis
^^^^^^^^

.. code-block:: text

   phykit locus_metrics [--alignment-list <alignment_list>] [--tree-list <tree_list>] [--metrics <metrics>] [--min <min>] [--max <max>] [--exclude-gaps] [--output-prefix <output_prefix>] [--json]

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
   * - ``-a, --alignment-list``
     - false
     - str
     - none
     - any
   * - ``-t, --tree-list``
     - false
     - str
     - none
     - any
   * - ``-m, --metrics``
     - false
     - str
     - none
     - any
   * - ``--min``
     - false
     - string
     - none
     - any
   * - ``--max``
     - false
     - string
     - none
     - any
   * - ``-e, --exclude-gaps``
     - false
     - boolean
     - false
     - any
   * - ``-o, --output-prefix``
     - false
     - str
     - none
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
