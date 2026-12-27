"""Generation helpers and code extraction for MolViBench."""

if __package__ == "kdd.evaluate":
    from ..generation_prompts import SYSTEM_PROMPT_CN, SYSTEM_PROMPT_EN, initial_request
else:
    from generation_prompts import SYSTEM_PROMPT_CN, SYSTEM_PROMPT_EN, initial_request


def make_prompt_basic(question: str, lang: str = "en") -> str:
    return initial_request(question, lang)


def extract_code_from_response(response: str) -> str:
    """
    Extract Python code from LLM response.
    Handles markdown code blocks and plain code.
    """
    # Try to extract from ```python ... ``` blocks
    import re

    patterns = [
        r'```python\s*\n(.*?)```',
        r'```py\s*\n(.*?)```',
        r'```\s*\n(.*?)```',
    ]

    for pattern in patterns:
        matches = re.findall(pattern, response, re.DOTALL)
        if matches:
            # Return the longest match (most likely the full code)
            return max(matches, key=len).strip()

    # If no code blocks, check if the entire response looks like code
    lines = response.strip().split('\n')
    code_lines = [l for l in lines if not l.startswith('#') or l.strip().startswith('import') or l.strip().startswith('from') or l.strip().startswith('def ')]

    if any('def ' in l for l in lines) and any('import' in l or 'from ' in l for l in lines):
        return response.strip()

    return response.strip()
