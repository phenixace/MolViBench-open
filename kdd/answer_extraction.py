"""Extract Python from one visible answer."""
import re


def extract_code(response: str) -> str:
    """Extract Python code from LLM response (handles markdown blocks)."""
    patterns = [
        r"```python\s*\n(.*?)```",
        r"```py\s*\n(.*?)```",
        r"```\s*\n(.*?)```",
    ]
    for pattern in patterns:
        matches = re.findall(pattern, response, re.DOTALL)
        if matches:
            return max(matches, key=len).strip()

    # A response truncated at max_tokens never emits its closing fence, so none
    # of the patterns above match. Strip the opening fence anyway; leaving it in
    # turns the saved file into a guaranteed line-1 syntax error.
    unclosed = re.search(r"```(?:python|py)?[ \t]*\n(.*)\Z", response, re.DOTALL)
    if unclosed:
        return unclosed.group(1).strip()

    return response.strip()
