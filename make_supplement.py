import csv,decimal,pathlib
from decimal import Decimal, ROUND_FLOOR, ROUND_CEILING
p=pathlib.Path(__file__).parent
rows=list(csv.DictReader((p/'branches_48_certified.csv').open()))
q=Decimal('0.00000001')
fmt=lambda x:format(Decimal(x).quantize(q,rounding=ROUND_FLOOR),'f')
fmt2=lambda x:format(Decimal(x).quantize(q,rounding=ROUND_CEILING),'f')
def sign(r):return r['outer_signs']+'|'+r['inner_signs']
def rowcell(r):
 return str(r['rank'])+' & \\texttt{'+sign(r)+'} & '+fmt(r['lower_gap'])+'--'+fmt2(r['upper_gap'])
tex=r'''\documentclass[10pt]{amsart}
\usepackage[T1]{fontenc}
\usepackage{lmodern,microtype,amssymb,amsmath,graphicx,booktabs,longtable,array}
\usepackage[margin=.73in,top=.70in,bottom=.68in]{geometry}
\usepackage[colorlinks=true,urlcolor=blue!60!black]{hyperref}
\newtheorem{theorem}{Theorem}
\begin{document}
\title{Technical Supplement to \\ \emph{Forty-Five Unit Edges and One Near Miss}}
\author{Ilya Hoffman}
\date{9 November 2026}
\maketitle
\section{Graph specification and colouring certificates}
The graph is defined on the $24$ labels $\{0,1,\ldots,21,24,25\}$. Each edge appears once below, on the row of its smaller endpoint. Vertices not listed have no larger-labelled neighbour.
\begin{center}\small
\begin{tabular}{@{}rl@{\qquad}rl@{\qquad}rl@{}}
\toprule
$v$ & neighbours $w>v$ & $v$ & neighbours $w>v$ & $v$ & neighbours $w>v$\\\midrule
0 & 4, 8, 13, 15, 16, 20 & 5 & 10, 12, 13 & 13 & 25\\
1 & 5, 8, 9, 14 & 6 & 11, 13, 14 & 14 & 18, 20\\
2 & 6, 9, 10, 15, 24 & 7 & 12, 14, 15 & 16 & 17\\
3 & 7, 8, 10, 11, 25 & 10 & 16, 21 & 17 & 18, 19\\
4 & 9, 11, 12, 18, 21 & 12 & 24 & 19 & 20, 21\\
 & & & & 24 & 25\\\bottomrule
\end{tabular}
\end{center}
\texttt{C24\_verify\_graph.py} independently reconstructs the edge list and checks $24$ vertices, $46$ edges, no triangles or squares, an explicit pentagon, exactly $20$ core $3$-colourings modulo permutation, and explicit witnesses for all $46$ edge deletions. Each colourability decision is exact. The same file evaluates $46$ reduced $45\times45$ rigidity determinants modulo the prime $10^9+7$; the product of the ordered residues is $611393832\not\equiv0\pmod{10^9+7}$. The \texttt{--full-sparsity-scan} option independently checks $|E(S)|\le2|S|-3$ for all proper $S\subset V(G)$ with $|S|\ge2$.

\section{The rational core and its analytic enclosure}
The pinned $18$-vertex core has $32$ unknown coordinates and $32$ quadratic equations $F(x)=0$ after fixing $p_0=(0,0)$ and $p_4=(1,0)$. The bundled file \texttt{K18\_root45\_rational\_certificate.json} contains exact rationals $c\in\mathbb Q^{32}$ and $B\in\mathbb Q^{32\times32}$, with denominator and cube radius information. The verifier checks in rational arithmetic
\[
q=\|I-BF'(c)\|_\infty<3.05\cdot10^{-11},\quad
\eta=\|BF(c)\|_\infty<4.96\cdot10^{-13},\quad
\|B\|_\infty<12.
\]
For $r=10^{-10}$, $\sup_{\|x-c\|_\infty\le r}\|I-BF'(x)\|_\infty\le q+16r\|B\|_\infty<1.93\cdot10^{-8}$ and $\eta+(q+16r\|B\|_\infty)r<r$. The contraction mapping establishes one exact root in this rational cube. The unit-circle formula in the main note defines twelve more exact unit edges without using the decimal plotting coordinates.

\texttt{verify\_certified\_near\_miss.py} and \texttt{verify\_degenerate\_limit.py} perform integer-scaled outward rounding of square roots and divisions, and certify both the exclusion of tangencies and the following strict bounds:
\[
1.00015240<|p_{17}-p_{19}|<1.00015242,\quad
\min_{u\ne v}|p_u-p_v|>0.0055,\quad
\min_{uv\notin E(G)}\bigl||p_u-p_v|-1\bigr|>0.0003.
\]
The nearest non-edge to unit length is $8$--$19$, with length in $(0.99968,0.99970)$.

\section{All $48$ completions of the chosen core}
There are $16$ initial sign patterns for the four outer circle intersections. Four are ruled out by pairwise centre separation $>2$, leaving $12\times4=48$ injective completions of the same exact core. The table gives outward-rounded \emph{enlargements} of the rigorous residual intervals $\varepsilon=||p_{17}-p_{19}|-1|$ contained in the machine-readable \texttt{branches\_48\_certified.csv}. The six signs are ordered $(16,18,20,21\mid17,19)$. Intervals are rounded outwards to eight decimal places. They are not floating-point confidence intervals.
\begin{center}\scriptsize\setlength{\tabcolsep}{4pt}
\begin{tabular}{@{}rll@{\qquad}rll@{}}
\toprule
rank & signs & $\varepsilon$ interval & rank & signs & $\varepsilon$ interval\\\midrule
'''
for i in range(24):
 tex+=rowcell(rows[i])+' & '+rowcell(rows[i+24])+r'\\'+'\n'
tex+=r'''\bottomrule
\end{tabular}
\end{center}
Every lower bound is positive, hence no completion closes at length one. The runner-up is ranked second. Notice that the table concerns \emph{a single isolated certified core}, not every possible real realisation of the $18$-vertex core. The exact thresholds and eight-branch two-family classification are independently checked by \texttt{verify\_degenerate\_limit.py}.

\section{Weak closures and numerical deformation}
The two apexes $T_{\pm}=(\tfrac12,\pm\tfrac{\sqrt3}2)$ satisfy $|T_\pm-p_0|=|T_\pm-p_4|=1$. If $|p_{10}-T|=1$ and the two other outer-circle intersections exist, then the assignments $p_{16}=p_{21}=T$, $p_{17}=p_4$, $p_{19}=p_0$ satisfy all thirteen attachment edges. If instead $|p_{14}-T|=1$, the dual assignments $p_{18}=p_{20}=T$, $p_{17}=p_0$, $p_{19}=p_4$ do likewise. These are weak, non-injective gadget solutions, not unit-distance realisations of the full graph.

In the model deformation $p_{10}(t)=T_++[1+t\delta_{10}]u$, with $\delta_{10}=|p_{10}-T_+|-1<0$ and $u$ the original radial unit vector, the remaining core points are held fixed. The numerical table in the main note is therefore illustrative only: other core edges change, including edge $2$--$10$ with endpoint length about $0.9978217$. Its reported first-order residual slope is a one-sided numerical estimate, not a two-sided derivative theorem.

\subsection{Illustrative approach to the collision locus}
The deformation is parameterised by $p_{10}(t)=T_++[1+t\delta_{10}]u$, $0\le t\le1$. The following numbers were computed at high floating-point precision; they do \emph{not} constitute a family of unit-distance realisations of the full core. In particular, $|p_2-p_{10}|\approx0.9978217$ at $t=0$.
\begin{center}\small
\begin{tabular}{@{}ccccc@{}}
\toprule
$t$ & $\varepsilon(t)$ & $|16-21|$ & $|17-4|$ & $|19-0|$\\\midrule
1 & $1.524\cdot10^{-4}$ & $8.38\cdot10^{-3}$ & $5.50\cdot10^{-3}$ & $8.27\cdot10^{-3}$\\
0.5 & $7.97\cdot10^{-5}$ & $4.18\cdot10^{-3}$ & $2.75\cdot10^{-3}$ & $4.13\cdot10^{-3}$\\
0.1 & $1.65\cdot10^{-5}$ & $8.36\cdot10^{-4}$ & $5.50\cdot10^{-4}$ & $8.24\cdot10^{-4}$\\
0.01 & $1.66\cdot10^{-6}$ & $8.36\cdot10^{-5}$ & $5.50\cdot10^{-5}$ & $8.24\cdot10^{-5}$\\
0.001 & $1.66\cdot10^{-7}$ & $8.36\cdot10^{-6}$ & $5.50\cdot10^{-6}$ & $8.24\cdot10^{-6}$\\
0 & 0 & 0 & 0 & 0\\\bottomrule
\end{tabular}
\end{center}

\section{Numerical survey of other certified core centres}
The separately archived S129 atlas contains $50$ individually certified centres of the core system. An exploratory floating-point calculation found $1{,}832$ feasible sign completions originating from $41$ of these centres, tabulated in \texttt{S129\_50\_root\_near\_miss\_survey.csv}. The smallest two observed residuals arose from root $45$, namely $1.524\cdot10^{-4}$ and $6.099\cdot10^{-4}$. The next observed residual, about $1.540\cdot10^{-3}$, arose from root $37$. \emph{This is only a numerical scan over a finite atlas, not a complete certified classification of all core realisations, all candidates, or an optimality theorem.} The rigorous $48$-branch theorem in the main note applies only to root $45$.

\begin{figure}[!htbp]
\centering\includegraphics[width=.91\linewidth]{C24_S129_survey.pdf}
\caption{Numerical residual versus minimum point separation among the $1{,}832$ floating-point completions of the $50$ archived centres. The highlighted small residual from root $45$ has a very close pair, but small residuals from other roots need not have the same coincidence pattern. \emph{This plot provides no certification beyond the fixed-core results of the main note.}}
\end{figure}

\section{Reproduction protocol, integrity and scope}
From the extracted source directory, run:
\begin{verbatim}
python3 verify_certified_near_miss.py
python3 verify_degenerate_limit.py
python3 C24_verify_graph.py --export
python3 C24_verify_graph.py --full-sparsity-scan
sha256sum -c SHA256SUMS.txt
latexmk -pdf C24_optimized_note.tex
latexmk -pdf C24_technical_supplement.tex
\end{verbatim}
The three proof-checking scripts use only the Python standard library. The numerical deformation and illustration scripts use optional scientific libraries. The original project archive is retained separately for provenance. No claim is made about all other core embeddings, all abstract graph candidates, a global record, or a fully unit-distance $24$-point $4$-chromatic graph.
\end{document}
'''
(p/'C24_technical_supplement.tex').write_text(tex)
print(len(tex),'bytes')
