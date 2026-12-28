DeepRetro: Hybrid LLM Retrosynthesis Framework
==============================================

DeepRetro works backward from a target molecule supplied as SMILES.
It first searches for a route with AiZynthFinder. If the search stalls,
a language model proposes precursors. DeepRetro screens these proposals
and checks whether the precursors are available from vendors.

.. image:: _static/deepretro_pipeline.png
   :alt: When a precursor is unavailable, AutoSolve can continue the search or a chemist can guide the next step. The chemist checks the first step before reviewing the full route.
   :align: center
   :width: 900px

Human in the loop
-----------------

If a precursor is unavailable, AutoSolve can continue the search or a
chemist can guide the next step in the web application.

The chemist selects a candidate route and checks the first step. If it
looks infeasible, they try another route. Otherwise, they review the full
pathway. They can accept it, regenerate just one branch, edit a step
directly, or change a protecting group and rerun the search.

.. image:: _static/human_procedure.png
   :alt: A chemist reviews a route and sends edits back to DeepRetro.
   :align: center
   :width: 820px

Planning modes
--------------

**AutoSolve** repeats the search for each unresolved precursor. It checks
proposals for molecular validity, stability, and potential hallucinations.
A complete route still needs experimental validation.

**Centaur** is a research workflow for larger targets. A chemist chooses
where to split the target and checks how the fragments could be rejoined.
If no suitable reaction is known, the chemist revises the cut. AutoSolve
then searches for a route to each fragment.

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
