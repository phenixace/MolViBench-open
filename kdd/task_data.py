"""Read the benchmark's single-column UTF-8 CSV without losing prompt text."""
import csv
import json
from pathlib import Path

RETIRED = json.loads((Path(__file__).parent / "data" / "retired.json").read_text(encoding="utf-8"))


def load_questions(csv_path):
    questions = []
    with open(csv_path, encoding="utf-8-sig", newline="") as stream:
        rows = csv.reader(stream, strict=True)
        if next(rows, None) != ["question"]:
            raise ValueError(f"{csv_path}: expected the header 'question'")
        for row in rows:
            if len(row) != 1 or not row[0].strip():
                raise ValueError(f"{csv_path}:{rows.line_num}: expected one nonempty question")
            questions.append(row[0].strip())
    return questions


def is_active(level, idx):
    return f"L{level}Q{idx}" not in RETIRED


def active_indices(level, questions, selection=None):
    """Filter after assigning the original 1-based row IDs. Never renumber."""
    available = range(1, len(questions) + 1)
    if selection is None:
        return [i for i in available if is_active(level, i)]
    indices = selection.get(str(level), [])
    if not isinstance(indices, list) or any(
        type(i) is not int or i not in available or not is_active(level, i) for i in indices
    ):
        raise ValueError(f"Unknown or retired question in level {level}")
    return sorted(set(indices))


def read_selection(path, lang):
    if not path:
        return None
    selection = json.loads(Path(path).read_text(encoding="utf-8"))[lang]
    if not isinstance(selection, dict) or not set(selection) <= set("12345"):
        raise ValueError("Invalid levels in task manifest")
    return selection
