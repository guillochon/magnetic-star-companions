"""Writes paper/tab_population.tex from the fit_*.json files of ../late."""
import json
from pathlib import Path

H = Path(__file__).resolve().parent
N = "../late/"  # the joint fit of all 166 stars, with sectors 100-111
ROWS = [("All stars", 166, "fit_all"), (r"Without two stars$^{\rm a}$", 164, "fit_without_HD_63204_HD_210071"), (r"Without four stars$^{\rm b}$", 162, "fit_without_four_stars"), ("Stars outside the first test", 148, "fit_outside_first_test"),
        ("Stars of the fourth test", 57, "fit_new_stars"), ("Stars of the first test", 18, "fit_first_test"), None] + [(f"Exchanged orbits, set {i}", r"\ldots", f"fit_swapped_orbits_{i}") for i in (1, 2, 3)]
out = []
for r in ROWS:
    if r is None:
        out.append(r"\midrule"); continue
    q = json.loads((H / f"{N}{r[2]}.json").read_text())
    c = [f"{q[k][0]:.2f} ({q[k][1]:.2f}--{q[k][4]:.2f})" for k in ("mu", "tau", "f_near")]
    out.append(f"{r[0]} & {r[1]} & " + " & ".join(c) + r" \\")
(H.parents[1] / "paper" / "tab_population.tex").write_text("\\begin{tabular}{lcccc}\n\\toprule\nSample & Stars & Mean $|k|$ & Scatter of $|k|$ & $f_{\\rm near}$ \\\\\n\\midrule\n" + "\n".join(out) + "\n\\bottomrule\n\\end{tabular}\n", newline="\n")
