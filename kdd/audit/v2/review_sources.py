"""Check code extraction against supplied model replies."""

import ast, re, warnings
from answer_extraction import extract_code


def possible_entry(text):
    """Conservatively retain any visible Python block with a usable-looking function."""
    if "level_function" not in text:
        return False
    if re.search(r"(?m)^\s*level_function\s*=", text):
        return True
    lines = text.splitlines()
    starts = [
        i for i, l in enumerate(lines) if re.match(r"^(?:async\s+)?def\s+level_function\s*\(", l.lstrip())
    ]
    if not starts:
        return False
    import textwrap

    for start in starts[:12]:
        part = lines[start:]
        ends = [n for n, l in enumerate(part) if n and l and not l[0].isspace() and not l.startswith("#")][:8]
        for end in [len(part)] + ends[:2]:
            try:
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    tree = ast.parse(textwrap.dedent("\n".join(part[:end])))
                    compile(tree, "<submission>", "exec")
                if any(isinstance(f, ast.FunctionDef) and f.name == "level_function" for f in tree.body):
                    return True
            except (ValueError, SyntaxError, OverflowError, RecursionError):
                pass
    return False


def confirmed_syntax(answer, sources):
    """Only a syntax error inside one complete, faithfully extracted Python block.

    A parseable entry fragment does not repair an invalid import or helper.
    Exclude markdown tails, continuation replies and uncertain extractions.
    """
    if not sources or not possible_entry(answer):
        return False
    fence = chr(96) * 3
    for kind, text in sources:
        if kind != "receipt" or text.count(fence) != 2 or extract_code(text) != answer:
            return False
        before, block, after = text.split(fence)
        lang, _, body = block.partition("\n")
        if lang.strip().lower() not in {"python", "py", "python3"} or after.strip():
            return False
        if possible_entry(before) or body.strip() != answer.strip():
            return False
    try:
        compile(answer, "<submission>", "exec")
    except SyntaxError as err:
        line = (err.text or "").strip()
        return bool(
            err.msg.startswith("invalid syntax")
            and err.lineno
            and err.lineno < len(answer.splitlines())
            and re.match(r"^(?:from\s+\w|import\s+\w|[a-zA-Z_]\w*\s*=\s*\w+\()", line)
        )
    return False


def unusable(answer, sources):
    if not sources or any(kind != "receipt" for kind, _ in sources):
        return False
    for kind, text in sources:
        if extract_code(text) != answer or possible_entry(text) or possible_entry(answer):
            return False
        if not answer.strip() and "level_function" in text:
            return False
    return True
