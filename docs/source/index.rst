DeepRetro: Hybrid LLM Retrosynthesis Framework
==============================================

DeepRetro plans a synthesis by working backward from a target molecule.
Given a SMILES string, it first searches for a route using reaction
templates in AiZynthFinder. If that search stalls, a language model
proposes precursors. DeepRetro screens the proposals and checks which
precursors are available from vendors.

For each unavailable precursor, AutoSolve can continue the search
automatically, or a chemist can guide the next step.

.. image:: _static/deepretro_pipeline.png
   :alt: For unavailable precursors, AutoSolve continues the search or a chemist guides the next step.
   :align: center
   :width: 900px

Human in the loop
-----------------

In the web application, a chemist selects a candidate route and checks
the first step. If it looks infeasible, they can try another route.
Otherwise, they review the full pathway and decide which steps to keep.

For example, if a protecting group is incompatible with a later step,
the chemist can change it and rerun the search. They can also edit a
step directly or regenerate just the affected branch while keeping
the rest of the route.

.. image:: _static/human_procedure.png
   :alt: A chemist reviews a route and sends edits back to DeepRetro.
   :align: center
   :width: 820px

Planning modes
--------------

**AutoSolve** treats each unresolved precursor as a new target. It tries
template search first, then screens model proposals for molecular
validity, stability, and possible hallucinations. A route is complete
when all starting materials are available. The proposed reactions still
need experimental validation.

**Centaur** combines chemist guidance with AutoSolve for larger targets.
The chemist proposes where to split the target and identifies a reaction
that could join the fragments again. If no suitable reaction is known,
they revise the cut before AutoSolve searches for a route to each
fragment.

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
