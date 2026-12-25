"""Grade every recorded result against the research-grade standard and write the tables.

    python docs/paper/analysis/research_grade.py            # rewrite the two tables
    python docs/paper/analysis/research_grade.py --check    # exit 1 if they are out of date

Input:  docs/paper/data/research-grade-audit.json. One entry per result: what was run and the
        facts the standard asks for (replicas, lengths, relaxation time and where it comes from,
        which checks were made), each taken from docs/PROJECT_STATUS.md or a collected report.
Output: docs/paper/data/research-grade-table.md   (included in Section 10 of the paper)
        docs/paper/data/research-grade-reruns.md  (included in docs/RESEARCH_GRADE.md by link)

The label is never typed by hand: it is computed by chromatin_studio.sampling.grade from the
facts, so the paper, the status pages and the component studies use one rule. To change a
label, change the facts (after a rerun), never the label. Runs nothing else.
"""

import argparse
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "data"
sys.path.insert(0, str(HERE.parents[2]))

from chromatin_studio import sampling  # noqa: E402

AUDIT = DATA / "research-grade-audit.json"
TABLE = DATA / "research-grade-table.md"
RERUNS = DATA / "research-grade-reruns.md"

LABEL_TEXT = {"research_grade": "Research grade", "preliminary": "**Preliminary**", "smoke": "Pipeline test only"}


def _number(value):
    if isinstance(value, float):
        return f"{value:.2g}" if abs(value) < 10 else f"{value:,.0f}"
    return str(value)


def shortfall(criterion):
    """One plain phrase for a criterion that is not met or was not assessed."""
    identifier, status, found = criterion["id"], criterion["status"], criterion["found"]
    missing = status == "not_assessed"
    if identifier == "relaxation_time":
        return "relaxation time not measured" if missing or found == "assumed" else \
            "run too short to measure its own relaxation time"
    if identifier == "burn_in":
        return "burn-in not stated in relaxation times" if missing else \
            f"burn-in is {_number(found)} relaxation times (5 needed)"
    if identifier == "production":
        needed = criterion["required"].split()[1]
        return "run length not stated in relaxation times" if missing else \
            f"run is {_number(found)} relaxation times ({needed} needed)"
    if identifier == "replicas":
        if missing and found is None:
            return "number of replicas not recorded"
        if isinstance(found, int) and found < criterion["required"]:
            return f"{found} replica{'s' if found != 1 else ''} ({criterion['required']} needed)"
        return "replicas share a starting state" if status == "not_met" else "independence of the starts not recorded"
    if identifier == "stationarity":
        return "no test for drift" if missing else "drifts between its two halves"
    if identifier == "starts":
        return "no second starting state" if missing else "two starting states disagree"
    if identifier == "time_step":
        return "no run at half the time step" if missing else "changes at half the time step"
    if identifier == "system_size":
        if missing:
            return "no size check"
        return "changes with system size" if "z" in str(criterion["required"]) else \
            f"uses separations up to {_number(found)} kb, beyond where the wall acts ({criterion['required'][3:]})"
    if identifier == "precision":
        return "precision of its checks not assessed" if missing else \
            f"error bar is {_number(found)} of the allowed deviation (0.5 needed)"
    if identifier == "control":
        return "no control arm" if missing else "control arm not clean"
    if identifier == "provenance":
        return "provenance not recorded" if missing else "source changed during the run"
    return identifier


# The table names the gaps that matter most first and counts the rest.
ORDER = ("production", "burn_in", "relaxation_time", "replicas", "precision", "stationarity", "starts",
         "time_step", "system_size", "control", "provenance")
SHOWN = 4


def graded(audit):
    rows = []
    for entry in audit["results"]:
        block = sampling.grade(**entry["facts"])
        unmet = {c["id"]: c for c in block["criteria"] if c["id"] in block["unmet"]}
        if block["tau"] is None:        # without a relaxation time the two lengths cannot be stated; say it once
            unmet.pop("burn_in", None)
            unmet.pop("production", None)
        gaps = [shortfall(unmet[identifier]) for identifier in ORDER if identifier in unmet]
        rows.append({**entry, "sampling": block, "gaps": gaps})
    return rows


def gaps_text(row):
    if row.get("missing"):
        return row["missing"]
    gaps = row["gaps"]
    if not gaps:
        return "Nothing"
    text = "; ".join(gaps[:SHOWN])
    if len(gaps) > SHOWN:
        text += f"; and {len(gaps) - SHOWN} more"
    return text[0].upper() + text[1:]


def results_table(rows):
    lines = ["| Result | Section | Run behind it | Grade | What is missing |", "|---|---|---|---|---|"]
    for row in rows:
        lines.append(f"| {row['result']} | {row['section']} | {row['run']} | {LABEL_TEXT[row['sampling']['label']]} "
                     f"| {gaps_text(row)} |")
    counts = {label: sum(r["sampling"]["label"] == label for r in rows) for label in sampling.LABELS}
    lines += ["", f"{counts['research_grade']} of {len(rows)} results are research grade and "
              f"{counts['preliminary']} are preliminary (standard version {sampling.STANDARD_VERSION}, "
              f"graded {rows and rows[0]['as_of']})."]
    return "\n".join(lines) + "\n"


def reruns_table(audit):
    lines = ["| Rerun | What it settles | Size | Machine | Cost |", "|---|---|---|---|---|"]
    for item in audit["reruns"]:
        lines.append(f"| {item['name']} | {item['settles']} | {item['size']} | {item['machine']} | {item['cost']} |")
    return "\n".join(lines) + "\n"


def build():
    audit = json.loads(AUDIT.read_text(encoding="utf-8"))
    for entry in audit["results"]:
        entry.setdefault("as_of", audit["as_of"])
    rows = graded(audit)
    return rows, results_table(rows), reruns_table(audit)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--check", action="store_true", help="do not write; exit 1 if the tables are out of date")
    parser.add_argument("--json", action="store_true", help="print every result's sampling block")
    args = parser.parse_args()
    rows, table, reruns = build()
    if args.json:
        print(json.dumps([{"id": r["id"], "sampling": r["sampling"]} for r in rows], indent=1))
        return 0
    if args.check:
        stale = [p.name for p, text in ((TABLE, table), (RERUNS, reruns))
                 if not p.exists() or p.read_text(encoding="utf-8") != text]
        if stale:
            print("out of date: " + ", ".join(stale))
            return 1
        return 0
    TABLE.write_text(table, encoding="utf-8")
    RERUNS.write_text(reruns, encoding="utf-8")
    for row in rows:
        print(f"{row['sampling']['label']:15s} {row['id']:20s} {gaps_text(row)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
