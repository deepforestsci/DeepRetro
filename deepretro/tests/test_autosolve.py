"""Tests for the AutoSolver retrosynthesis pipeline."""

from __future__ import annotations

import importlib.util
import json
from copy import deepcopy
from typing import Any

import pytest

from deepretro.algorithms.autosolve import (
    AutoSolver,
    _mark_az_generated,
    reaction_tree,
    summarize_az,
    unsolved_leaf,
)
from deepretro.utils import llm_trace
from deepretro.utils.utils_molecule import canonicalize

ASPIRIN = "CC(=O)Oc1ccccc1C(=O)O"
SALICYLIC_ACID = "OC(=O)c1ccccc1O"
ACETIC_ANHYDRIDE = "CC(=O)OC(C)=O"
PARACETAMOL = "CC(=O)Nc1ccc(O)cc1"
PARA_AMINOPHENOL = "Nc1ccc(O)cc1"
IBUPROFEN = "CC(C)Cc1ccc(cc1)C(C)C(=O)O"
CAFFEINE = "Cn1c(=O)c2c(ncn2C)n(C)c1=O"
ACETIC_ACID = "CC(=O)O"


def solved_route(smiles: str) -> dict[str, Any]:
    """Minimal in-stock route node for a solved molecule."""
    return {
        "type": "mol",
        "smiles": smiles,
        "is_chemical": True,
        "in_stock": True,
    }


def az_always_fails(smiles: str, az_model: str) -> tuple[bool, list[Any]]:
    """AZ runner that never solves any molecule."""
    return False, []


def az_solves_all(smiles: str, az_model: str) -> tuple[bool, list[Any]]:
    """AZ runner that solves every molecule."""
    return True, [solved_route(smiles)]


class SelectiveAzRunner:
    """AZ runner that solves only configured canonical molecules."""

    def __init__(self, solvable: set[str]) -> None:
        self.solvable = {canonicalize(smiles) for smiles in solvable}

    def __call__(self, smiles: str, az_model: str) -> tuple[bool, list[Any]]:
        if canonicalize(smiles) in self.solvable:
            return True, [solved_route(smiles)]
        return False, []


class RecordingAzRunner:
    """AZ runner that records calls and never solves."""

    def __init__(self) -> None:
        self.calls: list[str] = []

    def __call__(self, smiles: str, az_model: str) -> tuple[bool, list[Any]]:
        self.calls.append(smiles)
        return False, []


class RecordingLlmRunner:
    """LLM runner that records calls and returns no pathways."""

    def __init__(self) -> None:
        self.calls: list[str] = []

    def __call__(
        self, molecule: str, **kwargs: Any
    ) -> tuple[list[list[str]], list[str], list[float]]:
        self.calls.append(molecule)
        return [], [], []


class CapturingLlmRunner:
    """LLM runner that records call arguments and returns a solvable pathway."""

    def __init__(self) -> None:
        self.captured: dict[str, Any] = {}

    def __call__(
        self, molecule: str, **kwargs: Any
    ) -> tuple[list[list[str]], list[str], list[float]]:
        self.captured["molecule"] = molecule
        self.captured.update(kwargs)
        return [[SALICYLIC_ACID]], ["hydrolysis"], [0.7]


def llm_returns_nothing(
    molecule: str, **kwargs: Any
) -> tuple[list[list[str]], list[str], list[float]]:
    """LLM runner that returns no pathways."""
    return [], [], []


def llm_proposes_hydrolysis(
    molecule: str, **kwargs: Any
) -> tuple[list[list[str]], list[str], list[float]]:
    """LLM runner proposing aspirin hydrolysis."""
    return [[SALICYLIC_ACID, ACETIC_ACID]], ["hydrolysis"], [0.9]


def llm_returns_aspirin_self_reference(
    molecule: str, **kwargs: Any
) -> tuple[list[list[str]], list[str], list[float]]:
    """LLM runner returning aspirin in a non-canonical equivalent form."""
    return [["OC(=O)c1ccccc1OC(=O)C"]], ["self-reference"], [0.5]


def llm_two_pathways(
    molecule: str, **kwargs: Any
) -> tuple[list[list[str]], list[str], list[float]]:
    """LLM runner where only the second pathway can fully solve."""
    if canonicalize(molecule) == canonicalize(ASPIRIN):
        return [[IBUPROFEN], [ACETIC_ACID]], ["wrong", "right"], [0.3, 0.8]
    return [], [], []


def llm_unsolvable_ibuprofen(
    molecule: str, **kwargs: Any
) -> tuple[list[list[str]], list[str], list[float]]:
    """LLM runner proposing an unsolved ibuprofen branch for aspirin."""
    if canonicalize(molecule) == canonicalize(ASPIRIN):
        return [[IBUPROFEN]], ["try ibuprofen"], [0.4]
    return [], [], []


def llm_proposes_paracetamol_acetylation(
    molecule: str, **kwargs: Any
) -> tuple[list[list[str]], list[str], list[float]]:
    """LLM runner proposing paracetamol acetylation."""
    return [[PARA_AMINOPHENOL, ACETIC_ANHYDRIDE]], ["acetylation"], [0.8]


def llm_empty_then_acetic_acid(
    molecule: str, **kwargs: Any
) -> tuple[list[list[str]], list[str], list[float]]:
    """LLM runner returning an empty pathway before a valid pathway."""
    return [[], [ACETIC_ACID]], ["empty", "real"], [0.1, 0.9]


def llm_empty_then_hydrolysis(
    molecule: str, **kwargs: Any
) -> tuple[list[list[str]], list[str], list[float]]:
    """LLM runner returning an empty pathway before aspirin hydrolysis."""
    return [[], [SALICYLIC_ACID, ACETIC_ACID]], ["empty", "hydrolysis"], [0.1, 0.9]


def llm_stub_reduction(
    molecule: str, **kwargs: Any
) -> tuple[list[list[str]], list[str], list[float]]:
    """LLM runner returning one reduction pathway."""
    return [["CCO"]], ["reduce"], [0.8]


def aspirin_hydrolysis_tree() -> dict[str, Any]:
    """One-step route: aspirin -> salicylic acid + acetic anhydride."""
    return reaction_tree(
        ASPIRIN,
        [unsolved_leaf(SALICYLIC_ACID), unsolved_leaf(ACETIC_ANHYDRIDE)],
        [0.9],
    )


class TestUnsolvedLeaf:
    def test_aspirin(self) -> None:
        """Unsolved leaf for aspirin has the expected mol-node fields."""
        node = unsolved_leaf(ASPIRIN)
        assert node["smiles"] == ASPIRIN
        assert node["type"] == "mol"
        assert node["is_chemical"] is True
        assert node["in_stock"] is False
        assert node["children"] == []

    def test_caffeine(self) -> None:
        """Unsolved leaf for caffeine is marked not in stock."""
        node = unsolved_leaf(CAFFEINE)
        assert node["smiles"] == CAFFEINE
        assert node["in_stock"] is False


class TestReactionTree:
    def test_aspirin_hydrolysis(self) -> None:
        """Reaction tree nests children and stores confidence as policy_probability."""
        children = [unsolved_leaf(SALICYLIC_ACID), unsolved_leaf(ACETIC_ANHYDRIDE)]
        tree = reaction_tree(ASPIRIN, children, [0.85])
        assert tree["smiles"] == ASPIRIN
        rxn = tree["children"][0]
        assert rxn["type"] == "reaction"
        assert rxn["solved_by"] == "llm"
        assert rxn["metadata"]["policy_probability"] == pytest.approx(0.85)
        assert rxn["children"] == children

    def test_empty_confidence(self) -> None:
        """Empty confidence defaults policy_probability to 0.0."""
        tree = reaction_tree(ASPIRIN, [], [])
        assert tree["children"][0]["metadata"]["policy_probability"] == 0.0


class TestConstructor:
    def test_preserves_options(self) -> None:
        """Constructor stores all explicitly provided options."""
        solver = AutoSolver(
            llm="anthropic/claude-sonnet-4-6",
            az_model="USPTO",
            stability_check=False,
            hallucination_mode="none",
            max_depth=3,
            enable_thinking=False,
            max_output_tokens=128,
            metadata_model="anthropic/claude-sonnet-4-6",
        )
        assert solver.llm == "anthropic/claude-sonnet-4-6"
        assert solver.az_model == "USPTO"
        assert solver.stability_check is False
        assert solver.hallucination_mode == "none"
        assert solver.hallucination_checker is None
        assert solver.max_depth == 3
        assert solver.enable_thinking is False
        assert solver.max_output_tokens == 128
        assert solver.metadata_model == "anthropic/claude-sonnet-4-6"

    def test_defaults(self) -> None:
        """Constructor applies the documented default options."""
        solver = AutoSolver(hallucination_mode="none")
        assert solver.llm == "anthropic/claude-sonnet-4-6"
        assert solver.az_model == "Pistachio_100+"
        assert solver.stability_check is True
        assert solver.max_depth == 50
        assert solver.enable_thinking is True
        assert solver.max_output_tokens is None
        assert solver.metadata_model == "anthropic/claude-sonnet-4-6"

    def test_normalizes_hallucination_mode(self) -> None:
        """hallucination_mode is lower-cased on construction."""
        solver = AutoSolver(hallucination_mode="NONE")
        assert solver.hallucination_mode == "none"

    def test_rejects_negative_max_depth(self) -> None:
        """A negative max_depth raises ValueError."""
        with pytest.raises(ValueError, match="max_depth"):
            AutoSolver(hallucination_mode="none", max_depth=-1)

    def test_stop_depth_defaults_to_none(self) -> None:
        """stop_depth is disabled by default."""
        solver = AutoSolver(hallucination_mode="none")
        assert solver.stop_depth is None

    def test_preserves_stop_depth(self) -> None:
        """Constructor stores an explicit stop_depth."""
        solver = AutoSolver(hallucination_mode="none", stop_depth=2)
        assert solver.stop_depth == 2

    def test_rejects_negative_stop_depth(self) -> None:
        """A negative stop_depth raises ValueError."""
        with pytest.raises(ValueError, match="stop_depth"):
            AutoSolver(hallucination_mode="none", stop_depth=-1)


class TestStopDepth:
    def test_stop_depth_truncates_branch_cleanly(self) -> None:
        """A molecule at stop_depth becomes a leaf without AZ or LLM calls."""
        az_runner = RecordingAzRunner()
        llm_calls: list[str] = []

        def recording_hydrolysis(
            molecule: str, **kwargs: Any
        ) -> tuple[list[list[str]], list[str], list[float]]:
            llm_calls.append(molecule)
            return llm_proposes_hydrolysis(molecule, **kwargs)

        solver = AutoSolver(
            az_runner=az_runner,
            llm_runner=recording_hydrolysis,
            hallucination_mode="none",
            stop_depth=1,
        )
        # Depth 0 (aspirin) expands; its depth-1 precursors are truncated leaves.
        route, solved = solver.solve(ASPIRIN)

        assert solved is False
        precursors = route["children"][0]["children"]
        assert precursors == [
            unsolved_leaf(canonicalize(SALICYLIC_ACID)),
            unsolved_leaf(ACETIC_ACID),
        ]
        # AZ/LLM were only ever consulted for the depth-0 target, never the
        # truncated depth-1 precursors.
        assert az_runner.calls == [ASPIRIN]
        assert llm_calls == [ASPIRIN]

    def test_stop_depth_zero_truncates_root(self) -> None:
        """stop_depth=0 returns the target as a leaf without any AZ/LLM call."""
        az_runner = RecordingAzRunner()
        llm_runner = RecordingLlmRunner()
        solver = AutoSolver(
            az_runner=az_runner,
            llm_runner=llm_runner,
            hallucination_mode="none",
            stop_depth=0,
        )
        route, solved = solver.solve(ASPIRIN)

        assert (route, solved) == (unsolved_leaf(ASPIRIN), False)
        assert az_runner.calls == []
        assert llm_runner.calls == []

    def test_no_stop_depth_recurses_normally(self) -> None:
        """With stop_depth=None recursion proceeds past depth 1."""
        solver = AutoSolver(
            az_runner=SelectiveAzRunner({SALICYLIC_ACID, ACETIC_ACID}),
            llm_runner=llm_proposes_hydrolysis,
            hallucination_mode="none",
            stop_depth=None,
        )
        _route, solved = solver.solve(ASPIRIN)
        assert solved is True


class TestSolve:
    def test_az_success_returns_route(self) -> None:
        """AZ success returns the AZ route marked solved."""
        solver = AutoSolver(az_runner=az_solves_all, hallucination_mode="none")
        route, solved = solver.solve(ASPIRIN)

        assert solved is True
        assert route["smiles"] == ASPIRIN
        assert route["in_stock"] is True

    def test_az_success_skips_llm(self) -> None:
        """LLM fallback is skipped when AZ already solves the target."""
        llm_runner = RecordingLlmRunner()
        solver = AutoSolver(
            az_runner=az_solves_all,
            llm_runner=llm_runner,
            hallucination_mode="none",
        )
        solver.solve(ASPIRIN)
        assert llm_runner.calls == []

    def test_llm_fallback_with_solvable_precursors(self) -> None:
        """LLM fallback solves when its precursors are AZ-solvable."""
        solver = AutoSolver(
            az_runner=SelectiveAzRunner({SALICYLIC_ACID, ACETIC_ACID}),
            llm_runner=llm_proposes_hydrolysis,
            hallucination_mode="none",
        )
        route, solved = solver.solve(ASPIRIN)

        assert solved is True
        assert len(route["children"][0]["children"]) == 2

    def test_cycle_detection_with_non_canonical_form(self) -> None:
        """A precursor equal to the target (non-canonical) is detected as a cycle."""
        solver = AutoSolver(
            az_runner=az_always_fails,
            llm_runner=llm_returns_aspirin_self_reference,
            hallucination_mode="none",
        )
        route, solved = solver.solve(ASPIRIN)

        assert solved is False
        child = route["children"][0]["children"][0]
        assert canonicalize(child["smiles"]) == canonicalize(ASPIRIN)

    def test_max_depth_zero_skips_az(self) -> None:
        """max_depth=0 returns an unsolved leaf without calling AZ."""
        az_runner = RecordingAzRunner()
        solver = AutoSolver(az_runner=az_runner, hallucination_mode="none", max_depth=0)
        route, solved = solver.solve(ASPIRIN)

        assert (route, solved) == (unsolved_leaf(ASPIRIN), False)
        assert az_runner.calls == []

    def test_empty_input_skips_az_and_llm(self) -> None:
        """Blank input short-circuits before AZ and LLM are called."""
        az_runner = RecordingAzRunner()
        llm_runner = RecordingLlmRunner()
        solver = AutoSolver(
            az_runner=az_runner,
            llm_runner=llm_runner,
            hallucination_mode="none",
        )
        route, solved = solver.solve("   ")

        assert (route, solved) == (unsolved_leaf(""), False)
        assert az_runner.calls == []
        assert llm_runner.calls == []

    def test_no_pathways_returns_unsolved(self) -> None:
        """No LLM pathways yields an unsolved leaf."""
        solver = AutoSolver(
            az_runner=az_always_fails,
            llm_runner=llm_returns_nothing,
            hallucination_mode="none",
        )
        route, solved = solver.solve(CAFFEINE)

        assert solved is False
        assert route == unsolved_leaf(CAFFEINE)

    def test_selects_first_fully_solved_pathway_with_correct_confidence(self) -> None:
        """The first fully solved pathway is chosen with its own confidence."""
        solver = AutoSolver(
            az_runner=SelectiveAzRunner({ACETIC_ACID}),
            llm_runner=llm_two_pathways,
            hallucination_mode="none",
        )
        route, solved = solver.solve(ASPIRIN)

        assert solved is True
        assert route["children"][0]["children"][0]["smiles"] == ACETIC_ACID
        assert route["children"][0]["metadata"]["policy_probability"] == pytest.approx(
            0.8
        )

    def test_partial_result_when_nothing_fully_solves(self) -> None:
        """When nothing fully solves, the first attempted pathway is returned unsolved."""
        solver = AutoSolver(
            az_runner=az_always_fails,
            llm_runner=llm_unsolvable_ibuprofen,
            hallucination_mode="none",
        )
        route, solved = solver.solve(ASPIRIN)

        assert solved is False
        assert route["children"][0]["children"] == [
            unsolved_leaf(canonicalize(IBUPROFEN))
        ]

    def test_multi_reactant_pathway(self) -> None:
        """A multi-reactant pathway solves when all reactants are AZ-solvable."""
        solver = AutoSolver(
            az_runner=SelectiveAzRunner({PARA_AMINOPHENOL, ACETIC_ANHYDRIDE}),
            llm_runner=llm_proposes_paracetamol_acetylation,
            hallucination_mode="none",
        )
        route, solved = solver.solve(PARACETAMOL)

        assert solved is True
        assert len(route["children"][0]["children"]) == 2

    def test_empty_pathway_is_not_treated_as_solved(self) -> None:
        """An empty pathway is skipped in favour of the next candidate."""
        solver = AutoSolver(
            az_runner=SelectiveAzRunner({ACETIC_ACID}),
            llm_runner=llm_empty_then_acetic_acid,
            hallucination_mode="none",
        )
        route, solved = solver.solve(ASPIRIN)

        assert solved is True
        assert route["children"][0]["children"][0]["smiles"] == ACETIC_ACID
        assert route["children"][0]["metadata"]["policy_probability"] == pytest.approx(
            0.9
        )

    def test_llm_runner_receives_correct_kwargs(self) -> None:
        """Solver forwards its configured options to the LLM runner."""
        llm_runner = CapturingLlmRunner()
        solver = AutoSolver(
            llm="anthropic/claude-sonnet-4-6",
            az_runner=SelectiveAzRunner({SALICYLIC_ACID}),
            llm_runner=llm_runner,
            stability_check=False,
            hallucination_mode="heuristic",
            enable_thinking=False,
            max_output_tokens=64,
        )
        solver.solve(ASPIRIN)

        captured = llm_runner.captured
        assert captured["molecule"] == ASPIRIN
        assert captured["model"] == "anthropic/claude-sonnet-4-6"
        assert captured["stability_check"] is False
        # run_llm owns hallucination filtering (via filter_with_checker), so it
        # always disables llm_pipeline's internal pass to avoid a double filter.
        assert captured["hallucination_check"] is False
        assert captured["enable_thinking"] is False
        assert captured["max_output_tokens"] == 64


class TestRunLlm:
    def test_returns_pathways_from_injected_runner(self) -> None:
        """run_llm returns the injected runner's pathways, explanations, and confidence."""
        solver = AutoSolver(llm_runner=llm_stub_reduction, hallucination_mode="none")
        pathways, explanations, confidence = solver.run_llm(ASPIRIN)

        assert pathways == [["CCO"]]
        assert explanations == ["reduce"]
        assert confidence == [0.8]

    def test_empty_runner(self) -> None:
        """run_llm returns empty results when the runner yields nothing."""
        solver = AutoSolver(llm_runner=llm_returns_nothing, hallucination_mode="none")
        pathways, explanations, confidence = solver.run_llm(ASPIRIN)

        assert pathways == []
        assert explanations == []
        assert confidence == []


class TestSingleStep:
    def test_az_success(self) -> None:
        """A single AZ call can return more than one reaction."""
        child = reaction_tree("CCO", [solved_route("CC=O")], [0.9])
        tree = reaction_tree("CCOC", [child, solved_route("C")], [0.8])
        solver = AutoSolver(
            az_runner=lambda *_: (True, [tree]), hallucination_mode="none"
        )

        route, solved = solver.single_step("CCOC")
        assert solved
        intermediate = route["children"][0]["children"][0]
        assert intermediate["smiles"] == "CCO"
        assert intermediate["children"][0]["children"][0]["smiles"] == "CC=O"

    def test_llm_builds_one_level_tree(self) -> None:
        """single_step builds a one-level tree of unsolved precursors."""
        solver = AutoSolver(
            az_runner=az_always_fails,
            llm_runner=llm_proposes_hydrolysis,
            hallucination_mode="none",
        )
        route, solved = solver.single_step(ASPIRIN)

        assert solved is False
        children = route["children"][0]["children"]
        assert children[0] == unsolved_leaf(canonicalize(SALICYLIC_ACID))
        assert children[1] == unsolved_leaf(ACETIC_ACID)

    def test_empty_first_pathway_uses_first_non_empty_candidate(self) -> None:
        """single_step skips an empty pathway and uses the next candidate."""
        solver = AutoSolver(
            az_runner=az_always_fails,
            llm_runner=llm_empty_then_hydrolysis,
            hallucination_mode="none",
        )
        route, solved = solver.single_step(ASPIRIN)

        assert solved is False
        assert route["children"][0]["metadata"]["policy_probability"] == pytest.approx(
            0.9
        )
        assert route["children"][0]["children"] == [
            unsolved_leaf(canonicalize(SALICYLIC_ACID)),
            unsolved_leaf(ACETIC_ACID),
        ]

    def test_no_pathways(self) -> None:
        """single_step returns an unsolved leaf when no pathways are produced."""
        solver = AutoSolver(
            az_runner=az_always_fails,
            llm_runner=llm_returns_nothing,
            hallucination_mode="none",
        )
        route, solved = solver.single_step(CAFFEINE)

        assert solved is False
        assert route == unsolved_leaf(CAFFEINE)


class TestParse:
    def test_aspirin_hydrolysis_product(self) -> None:
        """parse exposes the product SMILES and the solved flag."""
        solver = AutoSolver(hallucination_mode="none")
        result = solver.parse(aspirin_hydrolysis_tree(), solved=True)

        assert result["solved"] is True
        assert len(result["steps"]) >= 1
        assert result["steps"][0]["products"][0]["smiles"] == ASPIRIN

    def test_solved_false_propagates(self) -> None:
        """parse propagates solved=False into the output."""
        solver = AutoSolver(hallucination_mode="none")
        tree = reaction_tree(ASPIRIN, [unsolved_leaf(SALICYLIC_ACID)], [0.5])
        result = solver.parse(tree, solved=False)

        assert result["solved"] is False

    def test_two_step_route_dependencies(self) -> None:
        """parse emits multiple steps with dependency links for nested routes."""
        inner = reaction_tree(
            PARA_AMINOPHENOL,
            [unsolved_leaf("Nc1ccccc1"), unsolved_leaf("O")],
            [0.6],
        )
        outer = reaction_tree(
            PARACETAMOL,
            [inner, unsolved_leaf(ACETIC_ANHYDRIDE)],
            [0.8],
        )
        solver = AutoSolver(hallucination_mode="none")
        result = solver.parse(outer, solved=False)

        assert len(result["steps"]) >= 2
        assert any(len(v) > 0 for v in result["dependencies"].values())


def _llm_aspirin_hydrolysis_only(
    molecule: str, **kwargs: Any
) -> tuple[list[list[str]], list[str], list[float]]:
    """Propose aspirin hydrolysis only for aspirin; nothing for other molecules."""
    if canonicalize(molecule) == canonicalize(ASPIRIN):
        return [[SALICYLIC_ACID, ACETIC_ACID]], ["hydrolysis"], [0.9]
    return [], [], []


class TestAzSummary:
    def test_marks_whole_subtree(self) -> None:
        node = reaction_tree("T", [unsolved_leaf("A"), unsolved_leaf("B")], [0.5])
        _mark_az_generated(node)
        assert node["az_generated"] is True
        assert node["children"][0]["az_generated"] is True
        assert node["children"][0]["solved_by"] == "az"
        assert node["children"][0]["children"][0]["az_generated"] is True

    def test_summary_all_az_generated(self) -> None:
        leaf = {
            "type": "mol",
            "smiles": "CCO",
            "in_stock": True,
            "az_generated": True,
            "children": [],
        }
        summary = summarize_az(leaf)
        assert summary["az_solved"] is True
        assert summary["az_solved_all"] is True
        assert summary["leaves_total"] == 1
        assert summary["leaves_az_generated"] == 1

    def test_summary_mixed_is_not_all(self) -> None:
        az_leaf = {
            "type": "mol",
            "smiles": "A",
            "in_stock": True,
            "az_generated": True,
            "children": [],
        }
        llm_leaf = unsolved_leaf("B")  # not AZ-generated, not in stock
        tree = reaction_tree("T", [az_leaf, llm_leaf], [0.7])
        summary = summarize_az(tree)
        assert summary["az_solved"] is False
        assert summary["az_solved_all"] is False
        assert summary["leaves_total"] == 2
        assert summary["leaves_az_generated"] == 1
        assert summary["leaves_unsolved"] == 1

    def test_summary_no_az(self) -> None:
        tree = reaction_tree("T", [unsolved_leaf("A")], [0.4])
        summary = summarize_az(tree)
        assert summary["az_solved"] is False
        assert summary["az_solved_all"] is False

    def test_parse_adds_az_fields(self) -> None:
        solver = AutoSolver(hallucination_mode="none")
        result = solver.parse(
            reaction_tree(ASPIRIN, [unsolved_leaf(SALICYLIC_ACID)], [0.5]),
            solved=False,
        )
        assert result["az_solved"] is False
        assert "az_summary" in result
        assert result["az_summary"]["leaves_az_generated"] == 0

    def test_solve_marks_az_solved_target(self) -> None:
        solver = AutoSolver(az_runner=az_solves_all, hallucination_mode="none")
        route, solved = solver.solve(ASPIRIN)
        assert route.get("az_generated") is True
        result = solver.parse(route, solved=solved)
        assert result["az_solved"] is True
        assert result["az_summary"]["az_solved_all"] is True

    def test_solve_mixed_az_and_llm_not_all(self) -> None:
        solver = AutoSolver(
            az_runner=SelectiveAzRunner({SALICYLIC_ACID}),
            llm_runner=_llm_aspirin_hydrolysis_only,
            hallucination_mode="none",
        )
        route, solved = solver.solve(ASPIRIN)
        result = solver.parse(route, solved=solved)
        assert result["solved"] is False
        assert result["az_solved"] is False  # one closed branch is not an AZ route
        assert result["az_summary"]["az_solved_all"] is False  # acetic acid unsolved
        assert result["az_summary"]["leaves_az_generated"] >= 1
        assert result["az_summary"]["leaves_unsolved"] >= 1


class TestSolverProvenance:
    @pytest.mark.parametrize("method", ["solve", "single_step", "solve_multiple"])
    def test_multistep_az_success_is_annotated_without_mutating_runner_data(
        self, method: str
    ) -> None:
        """All entry points preserve AZ success and mark each actual reaction."""
        source = reaction_tree(
            ASPIRIN,
            [reaction_tree(SALICYLIC_ACID, [solved_route("c1ccccc1")], [0.7])],
            [0.8],
        )
        # Model the raw AZ schema, which carries no LLM provenance.
        source["children"][0].pop("solved_by", None)
        source["children"][0]["children"][0]["children"][0].pop("solved_by", None)
        original = deepcopy(source)

        def az_runner(smiles: str, az_model: str) -> tuple[bool, list[Any]]:
            return True, [source]

        solver = AutoSolver(az_runner=az_runner, hallucination_mode="none")
        returned = getattr(solver, method)(ASPIRIN)
        route, solved = returned[0] if method == "solve_multiple" else returned
        result = solver.parse(route, solved=solved)

        assert solved is True
        assert result["solved"] is True
        assert result["az_solved"] is True
        assert result["az_summary"]["az_solved_all"] is True
        assert [step["solved_by"] for step in result["steps"]] == ["az", "az"]
        assert result["dependencies"] == {"1": ["2"], "2": []}
        assert route["children"][0]["solved_by"] == "az"
        inner_reaction = route["children"][0]["children"][0]["children"][0]
        assert inner_reaction["solved_by"] == "az"
        assert source == original
        inner_reaction["metadata"]["policy_probability"] = 0.1
        assert source == original

    @pytest.mark.parametrize("method", ["solve", "single_step", "solve_multiple"])
    def test_az_stock_success_has_no_phantom_step(self, method: str) -> None:
        """An AZ stock hit is solved even when its leaf explicitly has children."""
        source = {**solved_route(ASPIRIN), "children": []}

        def az_runner(smiles: str, az_model: str) -> tuple[bool, list[Any]]:
            return True, [source]

        solver = AutoSolver(az_runner=az_runner, hallucination_mode="none")
        returned = getattr(solver, method)(ASPIRIN)
        route, solved = returned[0] if method == "solve_multiple" else returned
        result = solver.parse(route, solved=solved)
        assert result["solved"] is True
        assert result["az_solved"] is True
        assert result["steps"] == []
        assert result["dependencies"] == {}
        assert "az_generated" not in source

    def test_completed_mixed_multistep_route_preserves_step_sources(self) -> None:
        """Closing every LLM branch with AZ does not make an AZ-only route."""
        az_source = reaction_tree(SALICYLIC_ACID, [solved_route("c1ccccc1")], [0.7])
        az_source["children"][0].pop("solved_by", None)
        original = deepcopy(az_source)

        def az_runner(smiles: str, az_model: str) -> tuple[bool, list[Any]]:
            if canonicalize(smiles) == canonicalize(SALICYLIC_ACID):
                return True, [az_source]
            if canonicalize(smiles) == canonicalize(ACETIC_ACID):
                return True, [{**solved_route(smiles), "children": []}]
            return False, []

        solver = AutoSolver(
            az_runner=az_runner,
            llm_runner=_llm_aspirin_hydrolysis_only,
            hallucination_mode="none",
        )
        route, solved = solver.solve(ASPIRIN)
        result = solver.parse(route, solved=solved)
        assert result["solved"] is True
        assert result["az_solved"] is False
        assert result["az_summary"]["az_solved_all"] is True
        assert result["az_summary"]["leaves_unsolved"] == 0
        assert [step["solved_by"] for step in result["steps"]] == ["llm", "az"]
        assert result["dependencies"] == {"1": ["2"], "2": []}
        assert route["children"][0]["solved_by"] == "llm"
        assert az_source == original

    def test_incomplete_az_marked_tree_is_not_az_solved(self) -> None:
        """Provenance alone cannot turn an unresolved AZ leaf into a solution."""
        route = reaction_tree(ASPIRIN, [unsolved_leaf(SALICYLIC_ACID)], [0.7])
        _mark_az_generated(route)
        solver = AutoSolver(hallucination_mode="none")
        result = solver.parse(route, solved=False)
        assert result["solved"] is False
        assert result["az_solved"] is False
        assert result["az_summary"]["leaves_unsolved"] == 1


class TestAgentEventCapture:
    def test_run_agent_forwards_event_sink(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """The default agent runner receives the solver's event sink."""
        import deepretro.agents.loop as loopmod

        def spy(molecule: str, **kwargs: Any):
            sink = kwargs.get("event_sink")
            assert sink is not None
            sink.append(
                {"molecule": molecule, "kind": "refusal", "content_excerpt": "no"}
            )
            return [], [], []

        monkeypatch.setattr(loopmod, "agentic_single_step", spy)
        solver = AutoSolver(
            solve_mode="single_step_agent",
            az_runner=az_always_fails,
            hallucination_mode="none",
        )
        solver._agent_events = []
        solver.run_llm(ASPIRIN)
        assert any(e["kind"] == "refusal" for e in solver._agent_events)


HAS_LITELLM = importlib.util.find_spec("litellm") is not None


@pytest.mark.skipif(
    not HAS_LITELLM, reason="litellm required for metadata recommendation"
)
class TestAddMetadata:
    def test_enriches_step(
        self,
        spy_reagent_recommender,
        spy_conditions_recommender,
        spy_literature_recommender,
        recommender_calls,
    ) -> None:
        """add_metadata fills reagents and conditions from the recommenders."""
        solver = AutoSolver(
            hallucination_mode="none", metadata_model="anthropic/claude-sonnet-4-6"
        )
        parsed = solver.parse(aspirin_hydrolysis_tree(), solved=True)
        result = solver.add_metadata(
            parsed,
            reagent_recommender=spy_reagent_recommender,
            conditions_recommender=spy_conditions_recommender,
            literature_recommender=spy_literature_recommender,
        )

        assert any("reagent" in c for c in recommender_calls)
        step = result["steps"][0]
        assert len(step["reagents"]) > 0
        assert step["conditions"]["temperature"] == "25 C"

    def test_skips_step_when_reagent_fails(
        self,
        failing_reagent_recommender,
    ) -> None:
        """A failing reagent recommender leaves the step unchanged."""
        solver = AutoSolver(hallucination_mode="none")
        parsed = solver.parse(aspirin_hydrolysis_tree(), solved=True)
        original_reagents = list(parsed["steps"][0]["reagents"])

        result = solver.add_metadata(
            parsed,
            reagent_recommender=failing_reagent_recommender,
        )

        assert result["steps"][0]["reagents"] == original_reagents

    def test_forwards_metadata_model(
        self,
        spy_reagent_recommender,
        spy_conditions_recommender,
        spy_literature_recommender,
        recommender_calls,
    ) -> None:
        """The configured metadata_model is forwarded to the recommenders."""
        solver = AutoSolver(
            hallucination_mode="none",
            metadata_model="anthropic/claude-sonnet-4-6",
        )
        parsed = solver.parse(aspirin_hydrolysis_tree(), solved=True)
        solver.add_metadata(
            parsed,
            reagent_recommender=spy_reagent_recommender,
            conditions_recommender=spy_conditions_recommender,
            literature_recommender=spy_literature_recommender,
        )

        assert all("anthropic/claude-sonnet-4-6" in c for c in recommender_calls)

    def test_skips_step_with_no_reactants(
        self,
        spy_reagent_recommender,
        recommender_calls,
    ) -> None:
        """Steps without reactants are skipped (no recommender calls)."""
        parsed: dict[str, Any] = {
            "steps": [
                {
                    "step": "1",
                    "reactants": [],
                    "reagents": [],
                    "products": [{"smiles": ASPIRIN, "product_metadata": {}}],
                    "conditions": [],
                    "reactionmetrics": [
                        {"scalabilityindex": 0, "closestliterature": ""}
                    ],
                }
            ],
            "dependencies": {"1": []},
            "solved": True,
        }
        solver = AutoSolver(hallucination_mode="none")
        solver.add_metadata(parsed, reagent_recommender=spy_reagent_recommender)

        assert recommender_calls == []

    def test_adds_missing_reactionmetrics_for_enriched_step(
        self,
        spy_reagent_recommender,
        spy_conditions_recommender,
        spy_literature_recommender,
    ) -> None:
        """Missing reactionmetrics are created and closestliterature holds the DOI string."""
        parsed = {
            "steps": [
                {
                    "step": "1",
                    "reactants": [{"smiles": SALICYLIC_ACID}],
                    "reagents": [],
                    "products": [{"smiles": ASPIRIN, "product_metadata": {}}],
                    "conditions": {},
                    "reactionmetrics": [],
                }
            ],
            "dependencies": {"1": []},
            "solved": True,
        }
        solver = AutoSolver(hallucination_mode="none")

        result = solver.add_metadata(
            parsed,
            reagent_recommender=spy_reagent_recommender,
            conditions_recommender=spy_conditions_recommender,
            literature_recommender=spy_literature_recommender,
        )

        metrics = result["steps"][0]["reactionmetrics"]
        assert metrics[0]["closestliterature"] == "10.1000/example"


class TestAutosolve:
    def test_returns_parsed_result_for_az_solved_target(self) -> None:
        """autosolve returns a parsed, solved result for an AZ-solved target."""
        solver = AutoSolver(az_runner=az_solves_all, hallucination_mode="none")
        result = solver.autosolve(ASPIRIN)

        assert result["solved"] is True
        assert result["steps"] == []
        assert result["dependencies"] == {}


# ---------------------------------------------------------------------------
# New behaviour: solve_mode / tool_backend flags, orchestrator guard,
# AZ-exception handling, solve_multiple, and the agent-mode safety net.
# ---------------------------------------------------------------------------

INVALID_SMILES = "not_a_smiles!!!"
# Alkanes that are not substructures of aspirin, so they survive validity_check
# (salicylic/acetic acid do not — aspirin is acetylsalicylic acid).
OCTANE = "CCCCCCCC"
DECANE = "CCCCCCCCCC"


def az_raises_missing_models(smiles: str, az_model: str) -> tuple[bool, list[Any]]:
    """AZ runner that raises as if its model files were missing."""
    raise FileNotFoundError("config.yml not found")


def llm_three_single_reactant_pathways(
    molecule: str, **kwargs: Any
) -> tuple[list[list[str]], list[str], list[float]]:
    """Three ranked single-reactant pathways for aspirin only (empty otherwise)."""
    if canonicalize(molecule) == canonicalize(ASPIRIN):
        return (
            [[SALICYLIC_ACID], [ACETIC_ACID], [IBUPROFEN]],
            ["a", "b", "c"],
            [0.9, 0.8, 0.7],
        )
    return [], [], []


def llm_two_pathways_sharing_reactant(
    molecule: str, **kwargs: Any
) -> tuple[list[list[str]], list[str], list[float]]:
    """Two aspirin pathways sharing an AZ-solvable reactant (visited-independence)."""
    if canonicalize(molecule) == canonicalize(ASPIRIN):
        return (
            [[SALICYLIC_ACID], [SALICYLIC_ACID, ACETIC_ACID]],
            ["one", "two"],
            [0.9, 0.8],
        )
    return [], [], []


def agent_returns_invalid_and_valid(
    molecule: str, **kwargs: Any
) -> tuple[list[list[str]], list[str], list[float]]:
    """Agent runner whose first pathway contains an invalid SMILES."""
    return (
        [[INVALID_SMILES], [OCTANE]],
        ["bogus", "valid"],
        [0.9, 0.8],
    )


def agent_proposes_two_alkanes(
    molecule: str, **kwargs: Any
) -> tuple[list[list[str]], list[str], list[float]]:
    """Agent runner proposing two AZ-solvable, non-substructure reactants."""
    if canonicalize(molecule) == canonicalize(ASPIRIN):
        return [[OCTANE, DECANE]], ["split"], [0.8]
    return [], [], []


class TestSolveModeFlags:
    def test_defaults(self) -> None:
        """solve_mode and tool_backend default to pipeline/structured."""
        solver = AutoSolver(hallucination_mode="none")
        assert solver.solve_mode == "pipeline"
        assert solver.tool_backend == "structured"

    def test_rejects_unknown_solve_mode(self) -> None:
        with pytest.raises(ValueError, match="solve_mode"):
            AutoSolver(hallucination_mode="none", solve_mode="bogus")

    def test_rejects_unknown_tool_backend(self) -> None:
        with pytest.raises(ValueError, match="tool_backend"):
            AutoSolver(hallucination_mode="none", tool_backend="bogus")


class TestOrchestratorGuard:
    def test_solve_raises_not_implemented(self) -> None:
        solver = AutoSolver(hallucination_mode="none", solve_mode="orchestrator")
        with pytest.raises(NotImplementedError, match="orchestrator"):
            solver.solve(ASPIRIN)

    def test_solve_multiple_raises_not_implemented(self) -> None:
        solver = AutoSolver(hallucination_mode="none", solve_mode="orchestrator")
        with pytest.raises(NotImplementedError, match="orchestrator"):
            solver.solve_multiple(ASPIRIN)

    def test_single_step_raises_not_implemented(self) -> None:
        solver = AutoSolver(hallucination_mode="none", solve_mode="orchestrator")
        with pytest.raises(NotImplementedError, match="orchestrator"):
            solver.single_step(ASPIRIN)


class TestAzExceptions:
    def test_az_exception_degrades_to_unsolved_leaf(self) -> None:
        """A raising AZ runner is caught and the node becomes an unsolved leaf."""
        solver = AutoSolver(
            az_runner=az_raises_missing_models, hallucination_mode="none"
        )
        route, solved = solver.solve(CAFFEINE)

        assert solved is False
        assert route == unsolved_leaf(CAFFEINE)


class TestSolveMultiple:
    def test_az_solved_returns_single_route(self) -> None:
        """When AZ solves the target, solve_multiple returns one solved route."""
        solver = AutoSolver(az_runner=az_solves_all, hallucination_mode="none")
        results = solver.solve_multiple(ASPIRIN, k=3)

        assert len(results) == 1
        route, solved = results[0]
        assert solved is True
        assert route["smiles"] == ASPIRIN

    def test_top_k_candidate_routes(self) -> None:
        """solve_multiple returns up to k routes, one per candidate pathway."""
        solver = AutoSolver(
            az_runner=SelectiveAzRunner({SALICYLIC_ACID, ACETIC_ACID}),
            llm_runner=llm_three_single_reactant_pathways,
            hallucination_mode="none",
        )
        results = solver.solve_multiple(ASPIRIN, k=3)

        assert len(results) == 3
        assert [solved for _, solved in results] == [True, True, False]
        assert results[0][0]["children"][0]["children"][0]["smiles"] == canonicalize(
            SALICYLIC_ACID
        )
        assert results[2][0]["children"][0]["children"][0]["smiles"] == canonicalize(
            IBUPROFEN
        )

    def test_respects_k_limit(self) -> None:
        solver = AutoSolver(
            az_runner=SelectiveAzRunner({SALICYLIC_ACID, ACETIC_ACID}),
            llm_runner=llm_three_single_reactant_pathways,
            hallucination_mode="none",
        )
        assert len(solver.solve_multiple(ASPIRIN, k=2)) == 2

    def test_routes_use_independent_visited_sets(self) -> None:
        """A reactant shared across candidate routes solves in every route."""
        solver = AutoSolver(
            az_runner=SelectiveAzRunner({SALICYLIC_ACID, ACETIC_ACID}),
            llm_runner=llm_two_pathways_sharing_reactant,
            hallucination_mode="none",
        )
        results = solver.solve_multiple(ASPIRIN, k=2)

        assert [solved for _, solved in results] == [True, True]


class TestAgentModeSafetyNet:
    def test_agent_pathways_pass_through_validity_filter(self) -> None:
        """single_step_agent applies the validity filter the agent could bypass."""
        solver = AutoSolver(
            solve_mode="single_step_agent",
            agent_runner=agent_returns_invalid_and_valid,
            hallucination_mode="none",
            stability_check=False,
        )
        pathways, explanations, confidence = solver.run_llm(ASPIRIN)

        assert pathways == [[OCTANE]]
        assert explanations == ["valid"]
        assert confidence == [0.8]

    def test_agent_runner_used_for_solve(self) -> None:
        """In agent mode, solve drives recursion off the agent runner output."""
        solver = AutoSolver(
            solve_mode="single_step_agent",
            az_runner=SelectiveAzRunner({OCTANE, DECANE}),
            agent_runner=agent_proposes_two_alkanes,
            hallucination_mode="none",
            stability_check=False,
        )
        route, solved = solver.solve(ASPIRIN)

        assert solved is True
        assert len(route["children"][0]["children"]) == 2


class TestDynamicIterationBudget:
    """The solver sizes the agent's iteration budget per node."""

    def test_agent_runner_receives_budget_for_root_and_children(self) -> None:
        seen: list[tuple[str, int]] = []

        def runner(
            molecule: str, **kwargs: Any
        ) -> tuple[list[list[str]], list[str], list[float]]:
            seen.append((canonicalize(molecule), kwargs["max_iterations"]))
            if canonicalize(molecule) == canonicalize(ASPIRIN):
                return [[OCTANE, DECANE]], ["split"], [0.8]
            return [], [], []

        solver = AutoSolver(
            solve_mode="single_step_agent",
            az_runner=lambda s, m: (False, []),
            agent_runner=runner,
            hallucination_mode="none",
            stability_check=False,
        )
        solver.solve(ASPIRIN)

        # aspirin has 9 carbons at depth 0 -> 9; octane 8 * 0.75 = 6;
        # decane 10 * 0.75 = 7.5 -> 8.
        assert seen == [
            (canonicalize(ASPIRIN), 9),
            (canonicalize(OCTANE), 6),
            (canonicalize(DECANE), 8),
        ]

    def test_custom_bounds_flow_to_agent(self) -> None:
        seen: list[int] = []

        def runner(
            molecule: str, **kwargs: Any
        ) -> tuple[list[list[str]], list[str], list[float]]:
            seen.append(kwargs["max_iterations"])
            return [], [], []

        solver = AutoSolver(
            solve_mode="single_step_agent",
            az_runner=lambda s, m: (False, []),
            agent_runner=runner,
            hallucination_mode="none",
            stability_check=False,
            agent_min_iterations=3,
            agent_max_iterations=4,
        )
        solver.solve(ASPIRIN)
        assert seen == [4]

    def test_run_llm_defaults_to_root_depth(self) -> None:
        seen: list[int] = []

        def runner(
            molecule: str, **kwargs: Any
        ) -> tuple[list[list[str]], list[str], list[float]]:
            seen.append(kwargs["max_iterations"])
            return [], [], []

        solver = AutoSolver(
            solve_mode="single_step_agent",
            agent_runner=runner,
            hallucination_mode="none",
            stability_check=False,
        )
        solver.run_llm(DECANE)
        solver.run_llm(DECANE, depth=2)
        assert seen == [10, 6]  # 10 * 0.75**2 = 5.625 -> 6

    @pytest.mark.parametrize(
        "kwargs",
        [
            {"agent_min_iterations": 0},
            {"agent_min_iterations": 6, "agent_max_iterations": 5},
            {"agent_iteration_decay": 0.0},
            {"agent_iteration_decay": 1.5},
        ],
    )
    def test_constructor_rejects_bad_budget_parameters(
        self, kwargs: dict[str, Any]
    ) -> None:
        with pytest.raises(ValueError):
            AutoSolver(hallucination_mode="none", **kwargs)


# ---------------------------------------------------------------------------
# Per-molecule LLM trace context
# ---------------------------------------------------------------------------


def test_autosolve_activates_a_molecule_trace(tmp_path: Any) -> None:
    """The LLM runner sees an active trace naming the target molecule."""
    seen: dict[str, Any] = {}

    def llm_runner(molecule: str, **kwargs: Any) -> tuple[list, list, list]:
        trace = llm_trace.current_trace()
        seen["session_id"] = None if trace is None else trace.session_id
        seen["target"] = None if trace is None else trace.molecule
        seen["log_path"] = None if trace is None else trace.log_path
        seen["depth"] = llm_trace.current_depth()
        seen["node"] = llm_trace.current_node_molecule()
        return [], [], []

    solver = AutoSolver(
        az_runner=az_always_fails,
        llm_runner=llm_runner,
        hallucination_mode="none",
        llm_log_dir=tmp_path,
    )
    solver.autosolve(ACETIC_ACID)

    assert seen["target"] == ACETIC_ACID
    assert seen["session_id"]
    assert seen["depth"] == 0
    assert seen["node"] == ACETIC_ACID
    assert seen["log_path"] == (
        tmp_path / llm_trace.molecule_slug(ACETIC_ACID) / llm_trace.LOG_FILENAME
    )


def test_autosolve_without_log_dir_still_groups_calls() -> None:
    """Without ``llm_log_dir`` the trace is active but writes nothing locally."""
    seen: dict[str, Any] = {}

    def llm_runner(molecule: str, **kwargs: Any) -> tuple[list, list, list]:
        trace = llm_trace.current_trace()
        seen["log_path"] = None if trace is None else trace.log_path
        seen["active"] = trace is not None
        return [], [], []

    AutoSolver(
        az_runner=az_always_fails,
        llm_runner=llm_runner,
        hallucination_mode="none",
    ).autosolve(ACETIC_ACID)

    assert seen["active"] is True
    assert seen["log_path"] is None


def test_autosolve_reuses_an_outer_trace(tmp_path: Any) -> None:
    """An outer (batch) trace wins over the solver's own ``llm_log_dir``."""
    seen: dict[str, Any] = {}

    def llm_runner(molecule: str, **kwargs: Any) -> tuple[list, list, list]:
        trace = llm_trace.current_trace()
        seen["session_id"] = None if trace is None else trace.session_id
        seen["log_path"] = None if trace is None else trace.log_path
        return [], [], []

    solver = AutoSolver(
        az_runner=az_always_fails,
        llm_runner=llm_runner,
        hallucination_mode="none",
        llm_log_dir=tmp_path / "ignored",
    )
    outer_dir = tmp_path / "outer"
    with llm_trace.molecule_trace(ACETIC_ACID, log_dir=outer_dir, session_id="outer"):
        solver.autosolve(ACETIC_ACID)

    assert seen["session_id"] == "outer"
    assert seen["log_path"] == outer_dir / llm_trace.LOG_FILENAME


def test_solve_records_the_depth_of_each_node() -> None:
    """Recursive LLM calls carry the depth of the node being expanded."""
    seen: list[tuple[str, int]] = []

    def llm_runner(molecule: str, **kwargs: Any) -> tuple[list, list, list]:
        seen.append((molecule, llm_trace.current_depth()))
        if molecule == ACETIC_ACID:
            return [["CCC"]], ["alkylation"], [0.9]
        return [], [], []

    solver = AutoSolver(
        az_runner=az_always_fails,
        llm_runner=llm_runner,
        hallucination_mode="none",
    )
    # ``solve`` (not ``autosolve``) keeps the test off the metadata LLM path.
    with llm_trace.molecule_trace(ACETIC_ACID):
        solver.solve(ACETIC_ACID)

    assert seen == [(ACETIC_ACID, 0), ("CCC", 1)]


def test_autosolve_writes_llm_calls_log(tmp_path: Any) -> None:
    """LLM calls made during a solve are mirrored to the molecule's log file."""

    def llm_runner(molecule: str, **kwargs: Any) -> tuple[list, list, list]:
        llm_trace.record_llm_call(
            stage="retrosynthesis",
            model="openai/gpt-4o-mini",
            messages=[{"role": "user", "content": molecule}],
            response="no route",
            latency_ms=1.0,
        )
        return [], [], []

    AutoSolver(
        az_runner=az_always_fails,
        llm_runner=llm_runner,
        hallucination_mode="none",
        llm_log_dir=tmp_path,
    ).autosolve(ACETIC_ACID)

    log_path = tmp_path / llm_trace.molecule_slug(ACETIC_ACID) / llm_trace.LOG_FILENAME
    records = [json.loads(line) for line in log_path.read_text().splitlines()]
    assert len(records) == 1
    assert records[0]["target"] == ACETIC_ACID
    assert records[0]["node_molecule"] == ACETIC_ACID


@pytest.mark.parametrize(
    ("method", "solvable"),
    [
        ("solve", {"CC"}),
        ("solve", set()),
        ("single_step", {"CC"}),
        ("solve_multiple", {"CC"}),
    ],
    ids=["solve", "solve-unsolved-fallback", "single_step", "solve_multiple"],
)
def test_every_search_mode_keeps_the_flagged_verdict(
    method: str, solvable: set[str]
) -> None:
    """Benzene from ethane scores 0, so the returned step stays flagged."""
    solver = AutoSolver(
        az_runner=SelectiveAzRunner(solvable),
        llm_runner=lambda molecule, **kwargs: ([["CC"]], ["proposal"], [0.8]),
        hallucination_mode="heuristic",
        stability_check=False,
    )
    returned = getattr(solver, method)("c1ccccc1")
    tree, solved = returned[0] if method == "solve_multiple" else returned
    assert tree["children"][0]["metadata"]["hallucination"] == {
        "source": "heuristic",
        "score": 0,
        "severity": "critical",
        "flagged": True,
    }
    assert solver.parse(tree, solved=solved)["hallucination_summary"]["n_flagged"] == 1
