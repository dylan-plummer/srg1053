"""Generate the TikZ files of Figure 1 from the construction data (verify/common1053.py).
  fig_line.tikz : (a) one ordered line as a signed K4 with the sign identity, (b) one thread through its four fibers
                  with the actual direction words and the 4x4 matrix K_L
  fig_forms.tikz: (c) the ten signed forms R_0..R_3 as a 4 x 10 array; columns are M-orbits
Run from this directory: python -B make_fig.py"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'verify'))
from common1053 import LINES, DSIGN, lam, default_index, forms_A

LI, H = 8, 2                       # the line shown, and the form index of the thread
L = LINES[LI]; tidx = default_index(); R, s = forms_A()
ts = [tidx[(i, LI)] for i in L]
word = lambda r: ''.join(str(int(c)) for c in r)
sg = lambda x: '+' if x > 0 else '-'
POS = {'+': 'blue!70!black', '-': 'orange!85!black'}

# ---------------- (a) and (b) ----------------
out = []
A = out.append
A(r'\begin{tikzpicture}[x=1cm,y=1cm,font=\small]')
# (a) signed K4
A(r'\node[anchor=west,font=\bfseries] at (-0.6,2.55) {(a)};')
P = {0: (0, 1.8), 1: (2.2, 1.8), 2: (2.2, 0), 3: (0, 0)}
A(r'\fill[yellow!25] (%.2f,%.2f) -- (%.2f,%.2f) -- (%.2f,%.2f) -- cycle;' % (*P[1], *P[2], *P[3]))
for a in range(4):
    for b in range(a + 1, 4):
        l = lam(L[a], L[b])
        style = 'thick,black' if l > 0 else 'thick,red!75!black,dashed'
        A(r'\draw[%s,-{Stealth[length=2.2mm]},shorten >=8pt,shorten <=8pt] (%.2f,%.2f) -- (%.2f,%.2f);' % (style, *P[a], *P[b]))
for a in range(4):
    d = sg(DSIGN[a])
    A(r'\node[draw=%s,text=%s,circle,very thick,fill=white,minimum size=8mm,inner sep=0pt,font=\normalsize] at (%.2f,%.2f) {$%d$};' % (POS[d], POS[d], *P[a], L[a]))
    off = {0: (-0.85, 0.0), 1: (0.85, 0.0), 2: (0.85, 0.0), 3: (-0.85, 0.0)}[a]
    A(r'\node[%s] at (%.2f,%.2f) {$d=%s$};' % (POS[d], P[a][0] + off[0], P[a][1] + off[1], d))
tri = [lam(L[1], L[2]), lam(L[1], L[3]), lam(L[2], L[3])]
A(r'\node[align=center] at (1.1,-0.95) {$\lambda_{%d,%d}\lambda_{%d,%d}\lambda_{%d,%d}=(%s)(%s)(%s)=-d_{%d}$};'
  % (L[1], L[2], L[1], L[3], L[2], L[3], *[sg(x) + '1' for x in tri], L[0]))


# (b) the thread
x0, y0 = 4.6, 1.75; cw, ch = 0.26, 0.26; gap = 3.35
A(r'\node[anchor=west,font=\bfseries] at (%.2f,2.55) {(b)};' % (x0 - 0.5))
for a, i in enumerate(L):
    bx = x0 + a * gap
    d = sg(DSIGN[a])
    A(r'\node[%s,anchor=south,align=center] at (%.2f,%.2f) {fiber $%d$\\[-1pt]$d=%s$, row $R_{%d}$};' % (POS[d], bx + 5 * cw, y0 + 0.06, i, d, ts[a]))
    for t in range(4):
        y = y0 - (t + 1) * ch
        for h in range(10):
            used = (t == ts[a]); hit = used and h == H
            fill = 'green!55!black' if hit else ('green!18' if used else 'white')
            A(r'\draw[gray!60,fill=%s] (%.3f,%.3f) rectangle ++(%.3f,%.3f);' % (fill, bx + h * cw, y, cw, ch))
        if a == 0:
            A(r'\node[anchor=east,font=\scriptsize,gray!70!black] at (%.3f,%.3f) {$R_%d$};' % (bx - 0.04, y + ch / 2, t))
    A(r'\node[font=\ttfamily\small,green!40!black] (w%d) at (%.3f,%.3f) {%s};' % (a, bx + (H + 0.5) * cw, y0 - 4 * ch - 0.42, word(R[ts[a]][H])))
    A(r'\coordinate (c%d) at (%.3f,%.3f);' % (a, bx + (H + 0.5) * cw, y0 - (ts[a] + 0.5) * ch))
for a in range(3):
    A(r'\draw[green!45!black,very thick,densely dotted] (c%d) .. controls +(0.9,-1.1) and +(-0.9,-1.1) .. (c%d);' % (a, a + 1))
# K_L as a matrix
ent = []
for a in range(4):
    row = []
    for b in range(4):
        if a == b: row.append('%s1' % ('' if DSIGN[a] > 0 else '-'))
        elif a < b: row.append(('' if lam(L[a], L[b]) > 0 else '-') + r'2\omega')
        else: row.append(('' if lam(L[a], L[b]) > 0 else '-') + r'2\bar\omega')
    ent.append(' & '.join(row))
A(r'\node[anchor=north] at (%.2f,%.2f) {$-9s_hK_L,\quad s_h=%s1,\quad K_L=\begin{pmatrix}%s\end{pmatrix},\quad K_L^2=13I$};' % (x0 + 1.5 * gap + 5 * cw, y0 - 4 * ch - 0.75, sg(s[H]), r'\\'.join(ent)))
A(r'\end{tikzpicture}')
open('fig_line.tikz', 'w').write('\n'.join(out) + '\n')

# ---------------- (c) the forms ----------------
out = []
A = out.append
A(r'\begin{tikzpicture}[x=1cm,y=1cm,font=\small]')
A(r'\node[anchor=west,font=\bfseries] at (-1.4,0.95) {(c)};')
A(r'\node[anchor=east,font=\footnotesize] at (-0.12,0.55) {$h$};')
A(r'\node[anchor=east,font=\footnotesize] at (-0.12,0.2) {$s_h$};')
cw, ch = 1.25, 0.5
for h in range(10):
    col = 'blue!12' if s[h] > 0 else 'orange!22'
    A(r'\node at (%.2f,0.55) {$%d$};' % ((h + 0.5) * cw, h + 1))
    A(r'\node[%s,font=\large] at (%.2f,0.2) {$%s$};' % (POS[sg(s[h])], (h + 0.5) * cw, sg(s[h])))
    for t in range(4):
        y = -(t + 1) * ch
        thick = 'very thick,green!45!black' if h == H else 'gray!50'
        A(r'\draw[%s,fill=%s] (%.2f,%.2f) rectangle ++(%.2f,%.2f);' % (thick, col, h * cw, y, cw, ch))
        A(r'\node[font=\ttfamily\footnotesize] at (%.2f,%.2f) {%s};' % ((h + 0.5) * cw, y + ch / 2, word(R[t][h])))
for t in range(4):
    A(r'\node[anchor=east] at (-0.12,%.2f) {$R_%d$};' % (-(t + 0.5) * ch, t))
    if t < 3:
        A(r'\draw[-{Stealth[length=1.8mm]},gray!70!black] (-0.95,%.2f) to[bend right=60] node[left,font=\scriptsize] {$\cdot M$} (-0.95,%.2f);' % (-(t + 0.5) * ch, -(t + 1.5) * ch))
A(r'\end{tikzpicture}')
open('fig_forms.tikz', 'w').write('\n'.join(out) + '\n')
print('wrote fig_line.tikz and fig_forms.tikz for line', LI, L, 't =', ts, 'thread h =', H)
