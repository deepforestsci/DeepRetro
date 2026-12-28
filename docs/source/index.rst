DeepRetro: Hybrid LLM Retrosynthesis Framework
==============================================

DeepRetro plans synthesis routes by working backward from a target molecule
supplied as SMILES. It checks proposed reactions and looks up starting
materials in vendor databases.

.. image:: _static/deepretro_pipeline.png
   :alt: DeepRetro searches for routes with AutoSolve or chemist-guided Centaur planning. A chemist can accept a route or edit a step and rerun the search.
   :align: center
   :width: 900px

`DeepRetro architecture and worker nodes <_static/deep_retro_fig1.png>`_

Planning modes
--------------

**AutoSolve** first tries AiZynthFinder. If the search stalls, a language
model proposes precursors. DeepRetro screens the proposals and repeats the
search for each remaining precursor.

**Centaur** is a research workflow for larger targets. A chemist proposes
where to split the target and how to rejoin the fragments. AutoSolve then
searches for a route to each fragment.

Human in the loop
-----------------

In the web application, a chemist can accept a route, choose another, or
edit a step and rerun the search. For example, the chemist can change a
protecting group or suggest a different disconnection. Automated checks
cannot establish whether a reaction will work in the lab.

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
