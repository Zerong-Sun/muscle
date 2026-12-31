"""Keep the follow-up separate. Attribute only the measured cost for this domain."""

import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "v40"))
import score40 as s  # noqa: E402

NAME = "1kwgA03"


def evaluate(root):
    rows, clock = s.evaluate(NAME, root / NAME)
    data = [r for r in s.summarize(rows) if r["domain"] == NAME]
    prep = s.a.read(s.ROOT / "v31/results/costs.json")["stages"][NAME]["deep"]["charged_full_s"]
    both = clock["total_s"] + clock["score_s"]
    direct = both - clock["fit_s"] - clock["proposal_s"] - clock["swap_md_s"]
    swap = both - clock["direct_md_s"]
    return (
        rows,
        data,
        dict(
            **clock,
            template_s=prep,
            joint_s=both,
            direct_s=direct,
            swap_s=swap,
            charged_direct_s=direct + prep,
            charged_swap_s=swap + prep,
        ),
    )


if __name__ == "__main__":
    out = Path(sys.argv[1])
    details, summary, cost = evaluate(out)
    s.a.save(out / "review.csv", details)
    s.a.save(out / "summary.csv", summary)
    (out / "costs.json").write_text(json.dumps(cost, indent=2) + "\n")
