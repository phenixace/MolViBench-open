"""System and task instructions for MolViBench."""

IMPORT_RULE_EN = (
    "You may use any Python standard library module. "
    "Third-party packages are limited to rdkit, numpy, pandas, scikit-learn, matplotlib, and selfies."
)

SYSTEM_PROMPT_EN = f"""You are an expert cheminformatics programmer.
Write Python code using RDKit to solve molecular computing tasks.
Your code must define a function called `level_function` that takes the specified input and returns the result.
{IMPORT_RULE_EN}
Include error handling with try/except blocks.
Return only the Python code, no explanations."""

SYSTEM_PROMPT_CN = """你是一名化学信息学编程专家。
请使用 RDKit 编写 Python 代码解决分子计算任务。
你的代码必须定义一个名为 `level_function` 的函数，接受指定输入并返回结果。
允许使用 Python 标准库中的所有模块。
第三方库仅限 rdkit、numpy、pandas、scikit-learn、matplotlib 和 selfies。
包含 try/except 错误处理。
只返回 Python 代码，不要解释。"""


def get_system_prompt(lang: str) -> str:
    return SYSTEM_PROMPT_CN if lang == "cn" else SYSTEM_PROMPT_EN


def initial_request(question: str, lang: str) -> str:
    """Build the initial user message for a programming request."""
    if lang == "cn":
        return (
            f"请编写一个 Python 函数 `level_function` 来完成以下任务：\n\n"
            f"任务：{question}\n\n"
            f"要求：\n"
            f"1. 函数名必须为 `level_function`\n"
            f"2. 使用 RDKit 库\n"
            f"3. 包含 try/except 错误处理\n"
            f"4. 输入无效时返回 None\n\n"
            f"请直接给出完整的 Python 代码。"
        )
    else:
        return (
            f"Write a Python function `level_function` to accomplish the following task:\n\n"
            f"Task: {question}\n\n"
            f"Requirements:\n"
            f"1. Function must be named `level_function`\n"
            f"2. Use the RDKit library\n"
            f"3. Include try/except error handling\n"
            f"4. Return None for invalid input\n\n"
            f"Provide the complete Python code."
        )
