DeepRetro: Hybrid LLM Retrosynthesis Framework
==============================================

DeepRetro uses AiZynthFinder to plan a route from a target molecule given as SMILES.
If the search stalls, DeepRetro screens precursors proposed by a language
model and checks their availability from vendors.

.. image:: _static/deepretro_pipeline.png
   :alt: For unavailable precursors, AutoSolve continues the search or a chemist guides the next step.
   :align: center
   :width: 900px

Human in the loop
-----------------

A chemist checks the first step before reviewing the full route. If the
step looks infeasible, they choose another route. Otherwise, they can
accept the route, regenerate a branch, or edit a step and rerun the search.

.. image:: _static/human_procedure.png
   :alt: A chemist reviews a route and sends edits back to DeepRetro.
   :align: center
   :width: 820px

Planning modes
--------------

**AutoSolve** repeats the search for unavailable precursors and screens
proposals for validity, stability, and hallucinations. Routes still need experimental validation.

**Centaur** pairs a chemist with AutoSolve. The chemist chooses where to
split the target and how to rejoin the fragments. AutoSolve searches for
a route to each fragment.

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
