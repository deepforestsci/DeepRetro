DeepRetro: Hybrid LLM Retrosynthesis Framework
==============================================

The DeepRetro2 research workflow combines automated route search with
chemist-guided planning for large targets. The Python package provides route
search and candidate screening. The figure also shows a proposed strategy
for splitting and reassembling complex molecules.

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

From target to route
--------------------

1. **Search for precursors.** AiZynthFinder applies reaction templates to the target molecule.
2. **Explore alternatives.** If the search stalls, a language model can propose a disconnection.
3. **Screen candidates.** The configured checks can flag invalid structures or implausible steps. Passing these checks does not establish experimental feasibility.
4. **Continue the search.** DeepRetro repeats the process for precursors that still need a route.

In the separate web application, chemists can inspect candidate routes and
request changes before running the search again.

.. image:: _static/human_procedure.png
   :alt: A chemist reviews a route and sends edits back to DeepRetro.
   :align: center
   :width: 820px

.. admonition:: How chemists review a route
   :class: dropdown

   A chemist reviews the first step of a candidate route. If it looks infeasible, the chemist tries another route. Otherwise, they inspect the full pathway and either accept it or request edits. They can regenerate part of the route, guide a change directly, or add a protecting group before running the search again.

Why DeepRetro?
--------------

- Identifies viable and potentially novel retrosynthetic routes
- Enables more automated, reliable, and efficient synthesis planning
- Facilitates human-AI collaboration for complex molecule synthesis
- Open source for broad community use and extension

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
