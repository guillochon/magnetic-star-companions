"""Write paper/tab_stars.tex and paper/tab_robust.tex from the analysis products."""
import csv, math
from pathlib import Path
A = Path(__file__).resolve().parent
P = A.parent / "paper"
V = {r["Name"]: r for r in csv.DictReader(open(A / "krv4.csv"))}
def num(x, d): return f"${float(x):.{d}f}$"
def sci(p):
    p = float(p)
    if p >= 0.00095: return f"{p:.3f}" if p < 0.1 else f"{p:.2f}"
    e = math.floor(math.log10(p) + 1e-9); e += round(p/10**e, 1) >= 10; return f"${p/10**e:.1f}\\times10^{{{e}}}$"
rows = []
for r in csv.DictReader(open(A / "final_table.csv")):
    v = V[r["Name"]]; s = "" if r["seen"] == "True" else r"$^{\rm h}$"
    n = r["Name"].replace("J192135.14+440302.4", "J192135.14+440302.4")
    rows.append(f"{n}{s} & {float(r['G']):.1f} & {float(r['Prot']):.4f} & {float(r['Porb']):.0f} & {float(r['pred']):.0f} & {r['n']} & ${float(r['k']):.2f}\\pm{float(r['ek']):.2f}$ & {float(r['chi1']):.2f} & {sci(r['p'])} & ${float(v['k4']):.2f}\\pm{float(v['e4']):.2f}$ \\\\")
(P / "tab_stars.tex").write_text(r"""\begin{tabular}{lccccccccc}
\toprule
Star & $G$ & $P_{\rm rot}$ & $P_{\rm orb}$ & Predicted & Sectors & $k$ & $\chi^2_\nu$ & $p$ & $k_{\rm RV}$ \\
 & (mag) & (d) & (d) & delay (s) & & (timing) & & & (velocity) \\
\midrule
""" + "\n".join(rows) + "\n" + r"""\bottomrule
\end{tabular}""" + "\n")
rows = []
for r in csv.DictReader(open(A / "robust.csv")):
    rows.append(f"{r['variant'][0].upper()+r['variant'][1:]} & {r['n']} & {sci(r['p_all'])} & {sci(r['p_no63728'])} & {r['n_hold']} & {sci(r['p_hold'])} & {float(r['med_abs_k']):.2f} \\\\".replace("87-99", "87--99"))
(P / "tab_robust.tex").write_text(r"""\begin{tabular}{lcccccc}
\toprule
Variant & $n$ & $p$ & $p^{\rm a}$ & $n_{\rm h}$ & $p_{\rm h}$ & $|k|^{\rm b}$ \\
\midrule
""" + "\n".join(rows) + "\n" + r"""\bottomrule
\end{tabular}""" + "\n")
