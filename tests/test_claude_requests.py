"""Check Claude request construction without calling the provider."""

from unittest.mock import patch

import pytest
import rootutils

rootutils.setup_root(".", indicator=".project-root", pythonpath=True)


@pytest.mark.parametrize("advanced", [False, True], ids=["default", "advanced"])
@patch("src.utils.llm.ENABLE_LOGGING", False)
def test_claude_request(advanced: bool) -> None:
    """Both prompt modes must send a supported request to Anthropic."""
    from src.utils.llm import call_LLM
    from src.variables import SYS_PROMPT, SYS_PROMPT_V4
    from tests.variables_test import CLAUDE_ADV_MODEL

    options = {"LLM": CLAUDE_ADV_MODEL} if advanced else {}
    expected_prompt = SYS_PROMPT_V4 if advanced else SYS_PROMPT
    with patch("src.utils.llm.completion") as complete:
        call_LLM.__wrapped__("CCO", **options)

    complete.assert_called_once()
    request = complete.call_args.kwargs
    assert request["model"] == "anthropic/claude-opus-4-8"
    assert request["messages"][0]["content"] == expected_prompt
    assert {"temperature", "top_p", "seed"}.isdisjoint(request)
