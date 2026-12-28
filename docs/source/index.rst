DeepRetro: Hybrid LLM Retrosynthesis Framework
==============================================

The Python package searches for routes and screens candidate reactions.
The DeepRetro2 figure also illustrates a proposed way to split large targets
into fragments that can be joined again.

.. image:: _static/deep_retro_fig1.png
   :alt: Maitotoxin divided into five fragments, with steps for checking reassembly and searching for precursor routes.
   :align: center
   :width: 820px

.. admonition:: How to read the four panels
   :class: dropdown

   **(a) Planning modes.** DeepRetro starts with chemist guidance. AutoSolve automates route search, while Centaur pairs a chemist with the planner for larger targets.

   **(b) Maitotoxin.** The five colored regions mark fragments that can be planned separately.

   **(c) Reassembly.** For each proposed cut, identify how the fragments could be joined again. If no reaction supports that step, reconsider the cut.

   **(d) AutoSolve.** When template search stalls, an agent proposes reactions. An ensemble of checks screens the proposals before search continues on the remaining fragments.

Route review
------------

A route can pass the automated checks and still fail in the lab. In the web
application, a chemist can inspect each step, choose another route, or rerun
the search with a different protecting group or disconnection.

.. image:: _static/human_procedure.png
   :alt: A chemist reviews a route and sends edits back to DeepRetro.
   :align: center
   :width: 820px

**Get Started**
---------------

.. list-table::
   :widths: 20 80
   :header-rows: 1

   * - Section
     - Description
   * - :doc:`quickstart`
     - Step-by-step guide to install, configure, and run DeepRetro.
   * - :doc:`installation`
     - Detailed installation instructions and system requirements.
   * - :doc:`user_guide`
     - Usage instructions, tips, and troubleshooting.
   * - :doc:`knowledge_graph`
     - Graph view of repo dependencies, file ownership, and cross-tree coupling.
   * - :doc:`editing_context`
     - Fast context matrix for knowing what to read before changing hotspot files.
   * - :doc:`api_reference`
     - HTTP API endpoints, models, and error codes.
   * - :doc:`logging`
     - Logging conventions, configuration, and context propagation.
   * - :doc:`prompts`
     - Prompt templates, runtime selection, and modifier strategy.
   * - :doc:`development`
     - Developer setup, contribution guidelines, and code structure.
   * - :doc:`contributing`
     - How to contribute to the project.
   * - :doc:`tutorial`
     - Step-by-step tutorial for using the DeepRetro GUI.

.. toctree::
   :maxdepth: 2
   :hidden:

   quickstart
   installation
   user_guide
   heuristic_checker
   knowledge_graph
   editing_context
   api_reference
   logging
   prompts
   development
   contributing
   tutorial
   modules
